"""Fay hafızası + Marmara yıllık modeli: canlı (ileriye dönük) aylık tahmin kaydı.

Ön kayıt: docs/onkayit/2026-12-01_fay_hafizasi_canli.md

    python scripts/fay_canli.py dondur                 # bir kez (GEM, katalog, Diri Fay Haritası, cutde gerekir)
    python scripts/fay_canli.py tahmin                 # sıradaki ayın tahmini (yalnız numpy/pandas/scipy/requests)
    python scripts/fay_canli.py degerlendir [--yaz]    # çapraz kontrollü (AFAD, USGS, EMSC) puanlama

Deprem tahmini veya uyarısı değildir.
"""

from __future__ import annotations

import argparse
import gzip
import json
import logging
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from deprem import fay_canli as fc

ROOT = Path(__file__).resolve().parents[1]
GEM = ROOT / "data" / "raw" / "gem" / "gem_active_faults_harmonized.geojson"
TDFH = Path("/mnt/project-files/TDFH_2026.geojson")
log = logging.getLogger("fay_canli")


# ------------------------------------------------------------------ dondur
def dondur(args):
    from deprem import fault_memory as fm
    from deprem import marmara_yillik as my
    from deprem.forecast.etas import ETAS

    freeze = pd.Timestamp(args.kesim, tz="UTC")
    fc.FROZEN.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    sec = fm.build_sections(GEM)
    S = len(sec.df)
    df = sec.df
    frac = np.minimum(1.0, df["len_km"].to_numpy() / df["L_kar"].to_numpy())
    mar = fc.box_mask(df["mid_lat"], df["mid_lon"], fc.MARMARA)
    parca = pd.DataFrame({"parca": np.arange(S), "fay": df["name"].fillna(""), "orta_enlem": df["mid_lat"].round(4),
                          "orta_boylam": df["mid_lon"].round(4), "uzunluk_km": df["len_km"].round(2),
                          "kayma_hizi": df["v"].round(2), "kirilma_payi": frac.round(4),
                          "marmara": mar, "marmara_ana_fay": mar & (df["v"].to_numpy() >= 10)})
    parca.to_csv(fc.FROZEN / "parcalar.csv", index=False)
    with gzip.open(fc.FROZEN / "parca_koordinat.json.gz", "wt") as f:
        json.dump([np.round(np.asarray(c, float), 5).tolist() for c in sec.coords], f)

    # ---- 1) düzeltilmiş fay hafızası (haritasız), PR #26 ile aynı ayar ve tohumlar
    ev = fm.load_events(ROOT)
    ev = ev[ev["year"] < fc.decimal_year(freeze)].reset_index(drop=True)
    rupt = fm.sample_ruptures(sec, ev, {}, fm.K_DRAWS, np.random.default_rng(2026))
    rng = np.random.default_rng(2027)
    st = fm.init_state(sec, fm.K_DRAWS, rng)
    for i in np.argsort(ev["year"].to_numpy(), kind="stable"):
        fm.apply_event_fixed(st, float(ev.at[i, "year"]), rupt[i], rng, joint=True, norm="ref")
    log.info("süzgeç: %d olay işlendi (%.0f sn)", len(ev), time.time() - t0)
    rows = []
    for d0, _ in fc.month_windows():
        r = fm.forecast_year(st, fc.decimal_year(d0))
        qR = ((1 - fm.FLOOR) * r["pR"] + fm.FLOOR * r["pP"]) * frac
        qP = r["pP"] * frac
        rows.append(pd.DataFrame({"ay": fc.window_key(d0), "parca": np.arange(S),
                                  "q_hafizali": qR.astype(np.float32), "q_hafizasiz": qP.astype(np.float32)}))
    tab = pd.concat(rows, ignore_index=True)
    tab["carpan"] = (tab["q_hafizali"] / tab["q_hafizasiz"]).astype(np.float32)
    tab.to_csv(fc.FROZEN / "hafiza_carpani.csv.gz", index=False, float_format="%.6g")
    p30, p30P, _ = fm.multi_year_prob(st, fc.decimal_year(freeze), 30.0)
    am = parca["marmara_ana_fay"].to_numpy()
    ist = am & parca["orta_boylam"].between(27.9, 29.3).to_numpy()
    ozet = {"kesim": freeze.isoformat(), "olay_sayisi": int(len(ev)), "K": fm.K_DRAWS,
            "izgara_agirlik_en_agir": [float(x) for x in st.grid[int(np.argmax(r["wg"]))]],
            "marmara_ana_fay_30y_hafizali": float(1 - np.exp(-(p30 * frac)[am].sum())),
            "marmara_ana_fay_30y_hafizasiz": float(1 - np.exp(-(p30P * frac)[am].sum())),
            "istanbul_aciklari_30y_hafizali": float(1 - np.exp(-(p30 * frac)[ist].sum())),
            "istanbul_aciklari_30y_hafizasiz": float(1 - np.exp(-(p30P * frac)[ist].sum()))}
    log.info("hafıza: %s", ozet)

    # ---- 2) ETAS, parça düzeyi (scripts/fault_memory_etas.py ile aynı: M≥5,5, 1900'den, derinlik ≤ 70)
    cat = pd.read_csv(ROOT / "data" / "processed" / "turkey_catalog.csv.gz")
    cat["time"] = pd.to_datetime(cat["time"], utc=True, format="ISO8601")
    cat["mag"] = cat["mw_best"].fillna(cat["mag"])
    cat = cat[(cat["time"] < freeze) & (cat["time"].dt.year >= 1900)]
    c55 = cat[(cat["depth_km"].fillna(10) <= 70) & (cat["mag"] >= 5.5)].sort_values("time").reset_index(drop=True)
    t1900 = pd.Timestamp("1900-01-01", tz="UTC")
    es = ETAS(m0=5.5, aux_years=0).fit(c55, t1900, freeze)
    coords = fc.load_coords()
    pts, owner, _, _ = fc.zone_points(coords)
    u = es._u(pts[:, 0], pts[:, 1])
    sc = 10 ** (-es.b * (fc.M_SEG - es.m0))
    bg_seg = np.bincount(owner, weights=es.params["mu"] * u * fc.STEP ** 2, minlength=S) * sc   # olay/gün
    etas_seg = {"m0": es.m0, "b": float(es.b), "dt_max_days": es.dt_max_days,
                "params": {k: float(v) for k, v in es.params.items()},
                "dallanma": float(es.fit_info["branching_ratio_truncated"]), "uyum_bitis": freeze.isoformat()}
    json.dump(etas_seg, open(fc.FROZEN / "etas_parca.json", "w"), indent=1)
    pd.DataFrame({"parca": np.arange(S), "arka_plan_m65_gun": bg_seg}).to_csv(
        fc.FROZEN / "etas_parca_arka_plan.csv", index=False, float_format="%.6g")
    log.info("ETAS parça: b=%.2f n=%.2f, Türkiye arka plan M≥6,5 %.3f/yıl", es.b, etas_seg["dallanma"],
             bg_seg.sum() * 365.25)

    # ---- 3) ETAS, Marmara yıllık modeli (PR #25: M≥4,5, 1964'ten, uyum bölgesi 38,5-42,5 K / 24-32,5 D)
    mc = my.load_catalog(ROOT)
    mc = mc[mc["time"] < freeze]
    fitcat = mc[my.box_mask(mc["latitude"], mc["longitude"], my.BOX_FIT) & (mc["mag"] >= my.ETAS_M0)]
    em = ETAS(m0=my.ETAS_M0).fit(fitcat.reset_index(drop=True), pd.Timestamp(my.ETAS_START, tz="UTC"), freeze)
    cells = fc.make_cells()
    lat, lon, own, area = fc.sub_points(cells)
    px, py = fc._xy_km(lat, lon)
    bg_cell = np.bincount(own, em.params["mu"] * em._u(px, py) * area, len(cells))         # M≥4,5 olay/gün
    etas_box = {"m0": em.m0, "b": float(em.b), "dt_max_days": em.dt_max_days,
                "params": {k: float(v) for k, v in em.params.items()},
                "dallanma": float(em.fit_info["branching_ratio_truncated"]), "uyum_bitis": freeze.isoformat()}
    json.dump(etas_box, open(fc.FROZEN / "etas_marmara.json", "w"), indent=1)
    log.info("ETAS Marmara: b=%.2f n=%.2f", em.b, etas_box["dallanma"])

    # ---- 4) Coulomb hız-durum kazancı (PR #25 H1 ile aynı; kırık izli kaynaklar)
    mech = my.section_mechanisms(sec, GEM)
    src = my.build_sources(ROOT, sec, mech, GEM, TDFH if TDFH.exists() else None)
    keep = src.meta["year"].to_numpy() < fc.decimal_year(freeze)
    rx = my.cell_receivers(cells, mech)
    d = my.event_dcff(src, rx)[keep]
    years = np.array([fc.decimal_year(d0) for d0, _ in fc.month_windows()])
    G = my.rs_gain(d, src.meta["year"].to_numpy()[keep], years)
    gtab = pd.DataFrame(G.T.astype(np.float32), columns=[fc.window_key(d0) for d0, _ in fc.month_windows()])
    gtab.insert(0, "lon", cells["lon"])
    gtab.insert(0, "lat", cells["lat"])
    gtab.insert(0, "hucre", np.arange(len(cells)))
    gtab["arka_plan_m45_gun"] = bg_cell
    gtab.to_csv(fc.FROZEN / "marmara_hucreler.csv.gz", index=False, float_format="%.6g")
    ozet["coulomb_kaynak"] = int(keep.sum())
    ozet["coulomb_kazanc_2026_12"] = {"ortalama": float(G[0].mean()), "q05": float(np.quantile(G[0], 0.05)),
                                      "q95": float(np.quantile(G[0], 0.95))}

    # ---- 5) canlı katalog durumu: M≥4,5, dondurma kesimine kadar
    st_cat = cat[cat["mag"] >= 4.5][["time", "latitude", "longitude", "depth_km", "mag"]].copy()
    st_cat["kurumlar"] = "proje_katalogu"
    st_cat.sort_values("time").to_csv(fc.STATE, index=False)
    ozet["sure_sn"] = time.time() - t0
    json.dump(ozet, open(fc.FROZEN / "dondurma_ozeti.json", "w"), indent=1, ensure_ascii=False)
    log.info("dondurma bitti (%.0f sn)", time.time() - t0)


# ------------------------------------------------------------------ tahmin
def load_state():
    c = pd.read_csv(fc.STATE)
    c["time"] = pd.to_datetime(c["time"], utc=True, format="ISO8601")
    return c


def update_state(now: pd.Timestamp, freeze: pd.Timestamp):
    """Dondurma kesiminden bu yana AFAD, EMSC ve USGS'de en az ikisinde görünen M≥4,5 depremleri ekle."""
    old = load_state()
    old = old[old["time"] < freeze]
    frames, used = fc.fetch_agencies(freeze, now, 4.5)
    new = fc.cross_check(frames, 4.5)
    new = new[new["kurum_sayisi"] >= 2]
    cat = pd.concat([old, new[["time", "latitude", "longitude", "depth_km", "mag", "kurumlar"]]], ignore_index=True)
    cat["time"] = pd.to_datetime(cat["time"], utc=True, format="ISO8601")
    cat[["latitude", "longitude", "depth_km", "mag"]] = cat[["latitude", "longitude", "depth_km", "mag"]].astype(float)
    return cat.sort_values("time").reset_index(drop=True), used, new


def tahmin(args):
    now = pd.Timestamp.now(tz="UTC") if args.simdi is None else pd.Timestamp(args.simdi, tz="UTC")
    d0, d1 = fc.window_for(now)
    key = fc.window_key(d0)
    out_seg = fc.MONTHLY / f"{key}_parca.csv.gz"
    if out_seg.exists():
        log.info("%s zaten var; geçmiş tahmin değiştirilmez", key)
        return
    if (d0 - now) > pd.Timedelta(days=12) and not args.zorla:
        log.info("%s penceresine %s var; tahmin pencereden en çok 12 gün önce verilir", key, d0 - now)
        return
    ozet = json.load(open(fc.FROZEN / "dondurma_ozeti.json"))
    freeze = pd.Timestamp(ozet["kesim"])
    if args.katalog_guncelleme:
        cat, used, new = update_state(now, freeze)
        cat.to_csv(fc.STATE, index=False)
    else:
        cat, used, new = load_state(), ["güncelleme yok"], pd.DataFrame()
    cat = cat[cat["time"] < now]
    flag = ""
    if not new.empty and ((new["mag"] >= 6.5).any()):
        flag = "YENİDEN DONDURMA GEREKLİ: dondurmadan sonra M≥6,5 deprem var (ön kayıt bölüm 5)"
        (fc.LIVE / "YENIDEN_DONDUR.txt").write_text(flag + "\n" + new[new["mag"] >= 6.5].to_string() + "\n")
        log.warning(flag)

    parca = pd.read_csv(fc.FROZEN / "parcalar.csv")
    coords = fc.load_coords()
    etas_seg = json.load(open(fc.FROZEN / "etas_parca.json"))
    bg_seg = pd.read_csv(fc.FROZEN / "etas_parca_arka_plan.csv")["arka_plan_m65_gun"].to_numpy()
    cs = cat[cat["depth_km"].fillna(10) <= 70]
    lam_e, _ = fc.segment_forecast(cs, d0, d1, now, coords, etas_seg, bg_seg)
    hm = pd.read_csv(fc.FROZEN / "hafiza_carpani.csv.gz")
    # tablonun son ayından sonra (yeniden dondurma yapılmadıysa) son satır kullanılır
    mk = key if key in set(hm["ay"]) else hm["ay"].max()
    hm = hm[hm["ay"] == mk].sort_values("parca")
    g = hm["carpan"].to_numpy(float)
    T_y = (d1 - d0).total_seconds() / 86400 / 365.25
    lam_R = -np.log1p(-hm["q_hafizali"].to_numpy(float)) * T_y
    lam_P = -np.log1p(-hm["q_hafizasiz"].to_numpy(float)) * T_y
    seg = pd.DataFrame({"parca": parca["parca"], "etas_m65": lam_e, "model_m65": lam_e * g,
                        "hafizali_m65": lam_R, "hafizasiz_m65": lam_P})

    mh = pd.read_csv(fc.FROZEN / "marmara_hucreler.csv.gz")
    gk = key if key in mh.columns else [c for c in mh.columns if c[:2] == "20"][-1]
    etas_box = json.load(open(fc.FROZEN / "etas_marmara.json"))
    cb = cat[cat["depth_km"].fillna(10) <= 40]
    cells, bx = fc.box_forecast(cb, d0, d1, now, etas_box, mh["arka_plan_m45_gun"].to_numpy(),
                                mh[gk].to_numpy(float))
    box = pd.DataFrame({"hucre": np.arange(len(cells)), "lat": cells["lat"], "lon": cells["lon"]})
    for m in fc.BOX_MAGS:
        box[f"etas_m{m:g}"] = bx[m]["etas"]
        box[f"coulomb_m{m:g}"] = bx[m]["coulomb"]

    fc.MONTHLY.mkdir(parents=True, exist_ok=True)
    head = (f"# Pencere: {d0.isoformat()} - {d1.isoformat()} (UTC). Verildiği an: {now.isoformat()}. "
            f"Son bilinen deprem (M≥4,5): {cat['time'].max().isoformat()}. Kaynaklar: {' '.join(used)}. "
            f"Hafıza tablosu ayı: {mk}; Coulomb tablosu ayı: {gk}. Beklenen sayılar (olay/pencere). {fc.NOTE}\n")
    with gzip.open(out_seg, "wt") as fh:
        fh.write(head)
        seg.to_csv(fh, index=False, float_format="%.6g")
    with open(fc.MONTHLY / f"{key}_marmara.csv", "w") as fh:
        fh.write(head)
        box.to_csv(fh, index=False, float_format="%.6g")

    # okunur özet (Çekirdek Marmara, İstanbul açıkları): en az bir deprem olasılığı
    row = {"pencere": key, "baslangic": d0.isoformat(), "bitis": d1.isoformat(), "verildi": now.isoformat(),
           "son_deprem": cat["time"].max().isoformat(), "kaynaklar": " ".join(used), "uyari": flag}
    p1 = lambda lam: float(1 - np.exp(-lam))  # noqa: E731
    am = parca["marmara_ana_fay"].to_numpy()
    istf = am & parca["orta_boylam"].between(27.9, 29.3).to_numpy()
    row["turkiye_m65_etas"] = p1(seg["etas_m65"].sum())
    row["turkiye_m65_model"] = p1(seg["model_m65"].sum())
    row["marmara_ana_fay_m65_etas"] = p1(seg["etas_m65"][am].sum())
    row["marmara_ana_fay_m65_model"] = p1(seg["model_m65"][am].sum())
    row["istanbul_aciklari_m65_etas"] = p1(seg["etas_m65"][istf].sum())
    row["istanbul_aciklari_m65_model"] = p1(seg["model_m65"][istf].sum())
    for bxr, nm in ((fc.BOX_CORE, "cekirdek"), (fc.BOX_IST, "istanbul")):
        cm = fc.box_mask(cells["lat"], cells["lon"], bxr)
        for m in fc.BOX_MAGS:
            row[f"{nm}_m{m:g}_etas"] = p1(bx[m]["etas"][cm].sum())
            row[f"{nm}_m{m:g}_coulomb"] = p1(bx[m]["coulomb"][cm].sum())
    summ = fc.LIVE / "aylik_ozet.csv"
    pd.DataFrame([row]).to_csv(summ, mode="a", header=not summ.exists(), index=False, float_format="%.5g")
    log.info("yazıldı %s: Türkiye M≥6,5 ETAS %.3f model %.3f; çekirdek Marmara M≥5 ETAS %.3f",
             key, row["turkiye_m65_etas"], row["turkiye_m65_model"], row["cekirdek_m5_etas"])


# ------------------------------------------------------------------ değerlendir
def read_month(path: Path) -> pd.DataFrame:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as fh:
        head = fh.readline()
        d = pd.read_csv(fh)
    a, b = head.split("Pencere: ")[1].split(" (UTC)")[0].split(" - ")
    d["d0"], d["d1"] = pd.Timestamp(a), pd.Timestamp(b)
    return d


def degerlendir(args):
    now = pd.Timestamp.now(tz="UTC") if args.simdi is None else pd.Timestamp(args.simdi, tz="UTC")
    seg_files = sorted(fc.MONTHLY.glob("*_parca.csv.gz"))
    segs = [read_month(p) for p in seg_files]
    segs = [d for d in segs if d["d1"].iat[0] <= now]
    if not segs:
        raise SystemExit("henüz süresi dolmuş pencere yok")
    keys = [f"{d['d0'].iat[0]:%Y-%m}" for d in segs]
    boxes = [read_month(fc.MONTHLY / f"{k}_marmara.csv") for k in keys]
    t0, t1 = segs[0]["d0"].iat[0], segs[-1]["d1"].iat[0]
    if args.katalog:
        ev = pd.read_csv(args.katalog)
        ev["time"] = pd.to_datetime(ev["time"], utc=True, format="ISO8601")
        used = [f"dosya:{args.katalog}"]
    else:
        frames, used = fc.fetch_agencies(t0, t1, 5.0)
        ev = fc.cross_check(frames, 5.0)
    ev = ev[(ev["time"] >= t0) & (ev["time"] < t1) & (ev["depth_km"].fillna(10) <= fc.MAX_DEPTH)]
    if "kurum_sayisi" in ev:
        tek = ev[ev["kurum_sayisi"] < 2]
        ev = ev[ev["kurum_sayisi"] >= 2]
    else:
        tek = ev.iloc[:0]
    coords = fc.load_coords()
    parca = pd.read_csv(fc.FROZEN / "parcalar.csv")
    S = len(parca)
    W = len(segs)
    wi = np.searchsorted(np.array([d["d0"].iat[0].value for d in segs]), ev["time"].astype("int64").to_numpy(),
                         side="right") - 1

    def mat(col, frames, n_units):
        return np.stack([d.sort_values(d.columns[0])[col].to_numpy(float) for d in frames])

    E, M = mat("etas_m65", segs, S), mat("model_m65", segs, S)
    R, P = mat("hafizali_m65", segs, S), mat("hafizasiz_m65", segs, S)
    etas_seg = json.load(open(fc.FROZEN / "etas_parca.json"))
    etas_box = json.load(open(fc.FROZEN / "etas_marmara.json"))

    def seg_counts(mmin):
        n = np.zeros((W, S))
        e = ev[ev["mag"] >= mmin]
        if len(e):
            s, dist = fc.nearest_section(coords, e["latitude"].to_numpy(), e["longitude"].to_numpy())
            ok = dist <= fc.SEED_KM
            np.add.at(n, (wi[(ev["mag"] >= mmin).to_numpy()][ok], s[ok]), 1)
        return n, e

    n65, e65 = seg_counts(fc.M_SEG)
    BE = mat("etas_m5", boxes, None)
    BC = mat("coulomb_m5", boxes, None)
    nb = np.zeros_like(BE)
    eb = ev[ev["mag"] >= fc.M_BOX]
    cidx = fc.cell_of(eb["latitude"].to_numpy(), eb["longitude"].to_numpy())
    okb = cidx >= 0
    np.add.at(nb, (wi[(ev["mag"] >= fc.M_BOX).to_numpy()][okb], cidx[okb]), 1)

    def test(name, n, lm, le, min_ev=5, mask=None):
        if mask is not None:
            n, lm, le = n[:, mask], lm[:, mask], le[:, mask]
        N = int(n.sum())
        llr = fc.pois_llr(n, lm, le)
        p = fc.sim_p_value(lm, le, n)
        return {"sinama": name, "olay": N, "LLR": llr, "olay_basina_kazanc": (llr / N) if N else None,
                "p_benzetim": p, "beklenen_model": float(lm.sum()), "beklenen_referans": float(le.sum()),
                "karar_esigi": decide_str(llr / N if N else 0.0, p, N, min_ev)}

    def decide_str(ig, p, N, min_ev):
        return fc.decide(ig, p, N, min_ev)

    h1 = test("H1: ETAS × fay hafızası çarpanı − ETAS, M≥6,5, Türkiye fay parçaları", n65, M, E)
    h2 = test("H2: ETAS + Coulomb hız-durum − ETAS, M≥5,0, Geniş Marmara", nb, BC, BE)
    adj = fc.holm([1.0 if np.isnan(h["p_benzetim"]) else h["p_benzetim"] for h in (h1, h2)])
    for h, a in zip((h1, h2), adj):
        h["p_holm"] = float(a)
        h["karar"] = fc.decide(h["olay_basina_kazanc"] or 0.0, a, h["olay"])
    mm = parca["marmara"].to_numpy()
    n60, _ = seg_counts(6.0)
    up = 10 ** (etas_seg["b"] * 0.5)
    ikincil = [
        test("H1, yalnız Marmara parçaları", n65, M, E, mask=mm),
        test("Hafızalı yenilenme − hafızasız yenilenme (ETAS'sız), M≥6,5, Türkiye", n65, R, P),
        test("ETAS × çarpan − ETAS, M≥6,0 (GR ile ölçekli), Türkiye", n60, M * up, E * up),
        test("ETAS (Marmara) − uzun dönem sabit hız, M≥5,0, Geniş Marmara", nb, BE, long_run(boxes, etas_box)),
    ]
    for t in ikincil:
        t.pop("karar_esigi")
    ntest = []
    for nm, n, lam in (("ETAS, M≥6,5 Türkiye", n65, E), ("Model, M≥6,5 Türkiye", n65, M),
                       ("ETAS, M≥5 Geniş Marmara", nb, BE), ("ETAS+Coulomb, M≥5 Geniş Marmara", nb, BC)):
        from scipy.stats import poisson
        N, L = int(n.sum()), float(lam.sum())
        ntest.append({"model": nm, "gozlenen": N, "beklenen": L, "P(≤gözlenen)": float(poisson.cdf(N, L)),
                      "P(≥gözlenen)": float(poisson.sf(N - 1, L))})
    ara = now < fc.MAIN_EVAL
    res = {"degerlendirme_ani": now.isoformat(), "pencere_sayisi": W, "donem": [t0.isoformat(), t1.isoformat()],
           "durum": "ARA BAKIŞ (karar sayılmaz; asıl değerlendirme 2031-12-01)" if ara else "ASIL DEĞERLENDİRME",
           "kaynaklar": used, "birincil": [h1, h2], "ikincil": ikincil, "sayim_testi": ntest,
           "olaylar_m65": e65.astype({"time": str}).to_dict("records") if len(e65) else [],
           "olaylar_m5_marmara": eb[okb].astype({"time": str}).to_dict("records") if okb.any() else [],
           "tek_kurumlu_sayilmayan": tek.astype({"time": str}).to_dict("records") if len(tek) else [],
           "not": fc.NOTE}
    print(json.dumps(res, indent=1, ensure_ascii=False, default=str))
    if args.yaz:
        (fc.LIVE / f"degerlendirme_{now:%Y-%m-%d}.json").write_text(
            json.dumps(res, indent=1, ensure_ascii=False, default=str))


def long_run(boxes, etas_box):
    """Uzun dönem sabit hız: arka plan / (1 − dallanma oranı), pencere uzunluğuyla."""
    mh = pd.read_csv(fc.FROZEN / "marmara_hucreler.csv.gz")
    bg = mh["arka_plan_m45_gun"].to_numpy() * 10 ** (-etas_box["b"] * (fc.M_BOX - etas_box["m0"]))
    n = min(etas_box["dallanma"], 0.95)
    return np.stack([bg * (d["d1"].iat[0] - d["d0"].iat[0]).total_seconds() / 86400 / (1 - n) for d in boxes])


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest="adim", required=True)
    f = sub.add_parser("dondur")
    f.add_argument("--kesim", default=str(fc.FREEZE.date()))
    t = sub.add_parser("tahmin")
    t.add_argument("--simdi", default=None)
    t.add_argument("--zorla", action="store_true", help="12 gün kuralını atla (yalnız test)")
    t.add_argument("--katalog-guncelleme", action=argparse.BooleanOptionalAction, default=True)
    d = sub.add_parser("degerlendir")
    d.add_argument("--simdi", default=None)
    d.add_argument("--katalog", default=None, help="test için hazır katalog (csv)")
    d.add_argument("--yaz", action="store_true")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s", stream=sys.stdout)
    {"dondur": dondur, "tahmin": tahmin, "degerlendir": degerlendir}[args.adim](args)


if __name__ == "__main__":
    main()
