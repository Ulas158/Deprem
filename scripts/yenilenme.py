"""Marmara yenilenme (biriken gerilim) modelleri: kontrol, geriye dönük sınama, güç, mantık ağacı.

Ön kayıt: docs/onkayit_yenilenme.md. Rapor: reports/yenilenme.md.

    python scripts/yenilenme.py k0
    python scripts/yenilenme.py geriye          # ~3 dk
    python scripts/yenilenme.py guc --jobs 4    # ~15 dk
    python scripts/yenilenme.py agac
    python scripts/yenilenme.py sekil
"""

from __future__ import annotations

import argparse
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from deprem import yenilenme as yn  # noqa: E402

TAB = ROOT / "reports" / "tables"
FIG = ROOT / "reports" / "figures"
TOHUM = 2026
ALFALAR = (0.3, 0.5, 0.7, 0.9)
YENI = ("bpt", "lognormal", "weibull")
PENCERELER = (1, 10, 30, 50)


def _yaz(df: pd.DataFrame, ad: str):
    TAB.mkdir(parents=True, exist_ok=True)
    df.to_csv(TAB / ad, index=False)
    print(f"-> reports/tables/{ad}")


# ============================================================ ağaç örnekleme ve tahmin
def _sec(rng, n, dallar: dict):
    k = list(dallar.keys())
    w = np.array(list(dallar.values()), float)
    return np.array(k, dtype=object)[rng.choice(len(k), size=n, p=w / w.sum())]


def agac_ornekle(N: int, rng, tur: str = "karma", sabit: dict | None = None) -> dict:
    sabit = sabit or {}
    o = {}
    for dugum, dallar in yn.AGAC.items():
        if dugum in sabit:
            o[dugum] = np.array([sabit[dugum]] * N, dtype=object)
        else:
            o[dugum] = _sec(rng, N, dallar)
    o["alfa"] = o["alfa"].astype(float)
    o["gec"] = yn.gecmis_ornekle(N, rng, tur)
    mk_ = yn.mu_kayma(N, rng)
    mt_ = yn.mu_tarihsel(o["gec"], rng)
    o["mu"] = np.where((o["mu_kaynak"] == "kayma")[:, None], mk_, mt_)
    if "mu_carpan" in sabit:
        o["mu"] = o["mu"] * float(sabit["mu_carpan"])
    o["dsig"] = np.exp(rng.uniform(np.log(yn.DSIGMA[0]), np.log(yn.DSIGMA[1]), N))
    return o


def saat_kaymasi(o: dict, t0: float, dcff: pd.DataFrame) -> np.ndarray:
    last = o["gec"].son_kirilma(t0)
    acik = np.isnan(last)
    dt = np.zeros_like(o["mu"])
    var = (o["gerilme"] == "var")[:, None]
    d = dcff.set_index("parca").loc[list(yn.KESIMLER)]
    for olay in ("1912", "1999"):
        y = int(olay)
        if y >= t0:
            continue
        etki = (acik | (last < y)) & var
        dt += np.where(etki, d[f"dcff_{olay}"].to_numpy()[None, :] / o["dsig"][:, None] * o["mu"], 0.0)
    # 2025 Silivri M6,2: OYK saatini moment oranında geri al
    if t0 > 2025.3:
        oyk = yn.KS["OYK"]
        L = float(yn.mk.load_parcalar().set_index("parca").loc["OYK", "uzunluk_km"])
        oran = yn.m0(6.2) / yn.m0(yn.mw_uzunluk(L))
        g = o["silivri2025"] == "geri_al"
        dt[g, oyk] -= oran * o["mu"][g, oyk]
    return dt


def tahmin(o: dict, t0: float, pencereler=PENCERELER, dcff: pd.DataFrame | None = None) -> dict:
    """Kesim olasılıkları (N, S, W) ve hedef grup olasılıkları {hedef: (N, W)}."""
    gec = o["gec"]
    last = gec.son_kirilma(t0)
    acik = np.isnan(last)
    e = np.where(acik, t0 - yn.T_BASLA, t0 - last)
    if dcff is not None:
        e = np.maximum(e + saat_kaymasi(o, t0, dcff), 0.0)
    N, S = e.shape
    P = np.zeros((N, S, len(pencereler)))
    model, alfa = o["model"], o["alfa"]
    for m in yn.MODELLER:
        for a in (ALFALAR if m != "poisson" else (0.5,)):
            sel = (model == m) & ((alfa == a) if m != "poisson" else True)
            if not sel.any():
                continue
            for wi, w in enumerate(pencereler):
                P[sel, :, wi] = yn.kosullu(m, a, e[sel], float(w), o["mu"][sel], acik=acik[sel])
    out = {"kesim": P}
    tam = (o["bagimlilik"] == "tam")[:, None]
    for h, ks in yn.HEDEFLER.items():
        idx = [yn.KS[k] for k in ks]
        bag = 1 - np.prod(1 - P[:, idx, :], axis=1) ** (1.0 / yn.OLAY_K[h])
        out[h + "_bagimsiz"] = 1 - np.prod(1 - P[:, idx, :], axis=1)
        mx = P[:, idx, :].max(axis=1)
        out[h] = np.where(tam, mx, bag)
    return out


def ozet(x: np.ndarray, w: np.ndarray | None = None) -> dict:
    if w is None:
        w = np.ones(len(x))
    w = w / w.sum()
    srt = np.argsort(x)
    cw = np.cumsum(w[srt])
    q = lambda p: float(x[srt][np.searchsorted(cw, p)])
    return {"ortalama": float(np.sum(w * x)), "p05": q(0.05), "p50": q(0.5), "p95": q(0.95)}


# ============================================================ K0
def cmd_k0(args):
    rows = []
    for m in YENI:
        for a in ALFALAR:
            d = yn._dist(m, a)
            rows.append({"model": m, "alfa": a, "ortalama": d.mean(), "cov": d.std() / d.mean(),
                         "gecti": abs(d.mean() - 1) < 0.02 and abs(d.std() / d.mean() - a) < 0.02})
    k0a = pd.DataFrame(rows)
    rng = np.random.default_rng(TOHUM)
    o = agac_ornekle(20_000, rng, sabit=dict(model="bpt", alfa=0.5, mu_kaynak="kayma", gerilme="yok",
                                             silivri2025="etkisiz", bagimlilik="olay_duzeltmeli"))
    t = tahmin(o, 2004.0, (30,))
    o_p = dict(o, model=np.array(["poisson"] * len(o["alfa"]), dtype=object))
    tp = tahmin(o_p, 2004.0, (30,))
    r = {"T4_2004_30y_bpt05_bagimsiz_eski": ozet(t["T4_marmara_denizi_bagimsiz"][:, 0]),
         "T4_2004_30y_poisson_bagimsiz_eski": ozet(tp["T4_marmara_denizi_bagimsiz"][:, 0]),
         "T4_2004_30y_bpt05": ozet(t["T4_marmara_denizi"][:, 0]),
         "T4_2004_30y_poisson": ozet(tp["T4_marmara_denizi"][:, 0]),
         "T1_2004_30y_bpt05": ozet(t["T1_istanbul_cekirdek"][:, 0]),
         "T1_2004_30y_poisson": ozet(tp["T1_istanbul_cekirdek"][:, 0])}
    v = r["T4_2004_30y_bpt05"]["ortalama"]
    r["K0_dagilimlar_gecti"] = bool(k0a["gecti"].all())
    r["K0_parsons_araliginda"] = bool(0.26 <= v <= 0.62)
    print(k0a.round(4).to_string())
    print(json.dumps(r, indent=1))
    _yaz(k0a, "yenilenme_k0_dagilim.csv")
    (TAB / "yenilenme_k0.json").write_text(json.dumps(r, indent=1, ensure_ascii=False))


# ============================================================ geriye dönük sınama
def cmd_geriye(args):
    rng = np.random.default_rng(TOHUM)
    J = args.J
    rows, yil = [], {}
    for tur in ("karma", "istanbul_1766", "istanbul_1894"):
        if tur != "karma" and not args.varyant:
            continue
        gec = yn.gecmis_ornekle(J, rng, tur)
        mu_k = yn.mu_kayma(J, rng)
        mu_t = yn.mu_tarihsel(gec, rng)
        n_obs = gec.sayi().sum(1)
        for mu_ad, mu in (("kayma", mu_k), ("tarihsel", mu_t)):
            if tur != "karma" and mu_ad != "kayma":
                continue
            for m in yn.MODELLER:
                for a in (ALFALAR if m != "poisson" else (np.nan,)):
                    kayit = tur == "karma" and mu_ad == "kayma" and (m == "poisson" or (m == "bpt" and a == 0.5))
                    res = yn.geriye_donuk_LL(gec, mu, m, 0.5 if m == "poisson" else a, yil_kaydet=kayit)
                    LL = res[0] if kayit else res
                    if kayit:
                        yil[m] = res[1]
                    rows.append({"senaryo": tur, "mu_kaynak": mu_ad, "model": m, "alfa": a,
                                 "lnZ": yn.logmeanexp(LL), "LL_ort": float(LL.mean()),
                                 "kirilma_sayisi_ort": float(n_obs.mean())})
                    print(rows[-1])
        if tur == "karma":
            beklenen = (len(yn.YILLAR) / mu_k).sum(1)
            print(f"gözlenen kesim kırılması (örnek ort.) {n_obs.mean():.1f}; kayma hızı μ ile beklenen "
                  f"{beklenen.mean():.1f} (%5-%95 {np.percentile(beklenen, 5):.1f}-{np.percentile(beklenen, 95):.1f})")
            kal = {"gozlenen_ort": float(n_obs.mean()), "gozlenen_min": int(n_obs.min()), "gozlenen_max": int(n_obs.max()),
                   "beklenen_kayma_ort": float(beklenen.mean()),
                   "beklenen_p05": float(np.percentile(beklenen, 5)), "beklenen_p95": float(np.percentile(beklenen, 95)),
                   "kesim_gozlenen": dict(zip(yn.KESIMLER, gec.sayi().mean(0).round(2).tolist())),
                   "kesim_beklenen_kayma": dict(zip(yn.KESIMLER, (len(yn.YILLAR) / mu_k).mean(0).round(2).tolist()))}
            (TAB / "yenilenme_sayi_kalibrasyon.json").write_text(json.dumps(kal, indent=1, ensure_ascii=False))
            # olay yılı katkıları: BPT 0,5 − Poisson (örnek ortalaması, sonsal ağırlıksız)
            d = yil["bpt"] - yil["poisson"]
            olay_yil = sorted(set(yn.senaryolar()["yil"]))
            kat = [{"yil": y, "fark_ort": float(d[:, y - yn.T_BASLA].mean())} for y in olay_yil]
            sessiz = np.ones(len(yn.YILLAR), bool)
            for y in olay_yil:
                sessiz[y - yn.T_BASLA] = False
            kat.append({"yil": "sessiz yıllar toplamı", "fark_ort": float(d[:, sessiz].sum(1).mean())})
            _yaz(pd.DataFrame(kat), "yenilenme_geriye_olay_katki.csv")
            np.save(TAB.parent / "_yenilenme_yil_katki.npy", np.stack([yil["bpt"].mean(0), yil["poisson"].mean(0)]))
    df = pd.DataFrame(rows)
    ref = df[(df.model == "poisson")].set_index(["senaryo", "mu_kaynak"])["lnZ"]
    df["lnBF_poissona_gore"] = [r.lnZ - ref.loc[(r.senaryo, r.mu_kaynak)] for r in df.itertuples()]
    _yaz(df, "yenilenme_geriye.csv")
    k1 = df[(df.senaryo == "karma") & (df.mu_kaynak == "kayma") & (df.model == "bpt") & (df.alfa == 0.5)]
    print("K1 ln BF (BPT 0,5 − Poisson) =", float(k1["lnBF_poissona_gore"].iloc[0]))


# ============================================================ güç analizi
def _guc_dunya(arg):
    dunya, gercek_model, gercek_alfa, J = arg
    rng = np.random.default_rng([TOHUM, dunya, int(gercek_alfa * 10), {"bpt": 1, "poisson": 2}[gercek_model]])
    mu_gercek = yn.mu_kayma(1, rng)[0]
    R = yn.yapay_gecmis(mu_gercek, gercek_model, gercek_alfa, rng)
    gec = yn.Gecmis(R[None], pd.DataFrame())
    mu = yn.mu_kayma(J, rng)
    out = {"dunya": dunya, "gercek": f"{gercek_model}_{gercek_alfa}", "kirilma": int(R.sum())}
    lz = {}
    for m, a in (("poisson", 0.5), ("bpt", 0.5), ("bpt", 0.9)):
        lz[f"{m}_{a}"] = yn.logmeanexp(yn.geriye_donuk_LL(gec, mu, m, a))
    out["lnBF_bpt05"] = lz["bpt_0.5"] - lz["poisson_0.5"]
    out["lnBF_bpt09"] = lz["bpt_0.9"] - lz["poisson_0.5"]
    return out


def cmd_guc(args):
    isler = ([(i, "bpt", 0.5, args.J) for i in range(args.n05)]
             + [(i, "bpt", 0.3, args.J) for i in range(args.n03)]
             + [(i, "poisson", 0.5, args.J) for i in range(args.npoi)])
    with Pool(args.jobs) as p:
        res = []
        for k, r in enumerate(p.imap_unordered(_guc_dunya, isler, chunksize=2)):
            res.append(r)
            if k % 50 == 0:
                print(k, r, flush=True)
    df = pd.DataFrame(res).sort_values(["gercek", "dunya"])
    _yaz(df, "yenilenme_guc.csv")
    oz = df.groupby("gercek").agg(dunya=("dunya", "size"), kirilma_ort=("kirilma", "mean"),
                                  lnBF_medyan=("lnBF_bpt05", "median"),
                                  destek_orani=("lnBF_bpt05", lambda x: float((x >= 2.3).mean())),
                                  ters_orani=("lnBF_bpt05", lambda x: float((x <= -2.3).mean()))).reset_index()
    print(oz.to_string())
    _yaz(oz, "yenilenme_guc_ozet.csv")


# ============================================================ mantık ağacı
def cmd_agac(args):
    dcff = yn.kesim_dcff()
    _yaz(dcff.round(4), "yenilenme_dcff.csv")
    print(dcff.round(3).to_string())
    rng = np.random.default_rng(TOHUM)
    N = args.N
    o = agac_ornekle(N, rng)
    t = tahmin(o, 2026.0, PENCERELER, dcff)
    rows = []
    for h in yn.HEDEFLER:
        for wi, w in enumerate(PENCERELER):
            rows.append({"hedef": h, "pencere_yil": w, **ozet(t[h][:, wi])})
    ana = pd.DataFrame(rows)
    _yaz(ana, "yenilenme_agac_2026.csv")
    print(ana.round(3).to_string())

    # kesim bazlı (30 yıl) ve son kırılma
    son = o["gec"].son_kirilma(2026.0)
    kes = []
    for s, k in enumerate(yn.KESIMLER):
        sk = son[:, s]
        kes.append({"kesim": k, **{f"P30_{kk}": v for kk, v in ozet(t["kesim"][:, s, 2]).items()},
                    "son_kirilma_medyan": float(np.nanmedian(sk)) if np.isfinite(sk).any() else np.nan,
                    "son_kirilma_bilinmiyor_orani": float(np.isnan(sk).mean()),
                    "mu_medyan_kayma": float(np.median(o["mu"][o["mu_kaynak"] == "kayma", s])),
                    "mu_medyan_tarihsel": float(np.median(o["mu"][o["mu_kaynak"] == "tarihsel", s]))})
    kes = pd.DataFrame(kes)
    _yaz(kes, "yenilenme_kesim_2026.csv")
    print(kes.round(3).to_string())

    # dal bazında T1 / T2 30 yıl
    dal = []
    for dugum in yn.AGAC:
        for v in yn.AGAC[dugum]:
            sel = (o[dugum] == v) if dugum != "alfa" else (o["alfa"] == v) & (o["model"] != "poisson")
            for h in ("T1_istanbul_cekirdek", "T2_istanbul_genis", "T3_ana_fay"):
                dal.append({"dugum": dugum, "dal": v, "hedef": h, "n": int(sel.sum()), **ozet(t[h][sel, 2])})
    dal = pd.DataFrame(dal)
    _yaz(dal, "yenilenme_agac_dallar.csv")

    # 2027 yılı (t0 = 2027,0; 1 yıl) — canlı kontrol için donduruldu
    t27 = tahmin(o, 2027.0, (1,), dcff)
    y27 = pd.DataFrame([{"hedef": h, "yil": 2027, **ozet(t27[h][:, 0])} for h in yn.HEDEFLER])
    _yaz(y27, "yenilenme_2027.csv")

    # senaryo duyarlılığı
    sen = []
    for tur in ("istanbul_1766", "istanbul_1894"):
        r2 = np.random.default_rng(TOHUM)
        o2 = agac_ornekle(N // 2, r2, tur)
        t2 = tahmin(o2, 2026.0, (30,), dcff)
        for h in yn.HEDEFLER:
            sen.append({"senaryo": tur, "hedef": h, **ozet(t2[h][:, 0])})
    for h in yn.HEDEFLER:
        sen.append({"senaryo": "karma", "hedef": h, **ozet(t[h][:, 2])})
    sen = pd.DataFrame(sen)
    _yaz(sen, "yenilenme_senaryo_duyarlilik.csv")
    print(sen.round(3).to_string())

    # K5 ayrıştırma
    adimlar = [
        ("1 literatür benzeri: BPT α=0,5, kayma μ, gerilme saati", dict(model="bpt", alfa=0.5, mu_kaynak="kayma", gerilme="var")),
        ("2 gerilme saati yok", dict(model="bpt", alfa=0.5, mu_kaynak="kayma", gerilme="yok")),
        ("3 α = 0,9 (bizim modelin öğrendiği)", dict(model="bpt", alfa=0.9, mu_kaynak="kayma", gerilme="yok")),
        ("4 Poisson (hafızasız)", dict(model="poisson", alfa=0.5, mu_kaynak="kayma", gerilme="yok")),
        ("5 tekrar süresi × e^0,8 (bizim modelin öğrendiği uzatma)", dict(model="poisson", alfa=0.5, mu_kaynak="kayma", gerilme="yok", mu_carpan=float(np.exp(0.8)))),
    ]
    ayr = []
    for ad, sb in adimlar:
        sb = dict(sb, silivri2025="etkisiz", bagimlilik="olay_duzeltmeli")
        r2 = np.random.default_rng(TOHUM)
        o2 = agac_ornekle(N // 2, r2, sabit=sb)
        t2 = tahmin(o2, 2026.0, (30,), dcff)
        for h in ("T1_istanbul_cekirdek", "T2_istanbul_genis", "T3_ana_fay"):
            ayr.append({"adim": ad, "hedef": h, **ozet(t2[h][:, 0])})
    ayr = pd.DataFrame(ayr)
    _yaz(ayr, "yenilenme_k5_ayristirma.csv")
    print(ayr.round(3).to_string())

    # K6: geriye dönük sınamayla güncellenmiş ağırlıklar (ikincil)
    g = pd.read_csv(TAB / "yenilenme_geriye.csv")
    g = g[(g.senaryo == "karma") & (g.mu_kaynak == "kayma")]
    lz = {(r.model, 0.5 if r.model == "poisson" else r.alfa): r.lnZ for r in g.itertuples()}
    on = {}
    for m, wm in yn.AGAC["model"].items():
        if m == "poisson":
            on[(m, 0.5)] = wm
        else:
            for a, wa in yn.AGAC["alfa"].items():
                on[(m, a)] = wm * wa
    mx = max(lz.values())
    son_w = {k: on[k] * np.exp(lz[k] - mx) for k in on}
    Z = sum(son_w.values())
    son_w = {k: v / Z for k, v in son_w.items()}
    kombi = [(m, 0.5 if m == "poisson" else a) for m, a in zip(o["model"], o["alfa"])]
    iw = np.array([son_w[k] / on[k] for k in kombi])
    k6 = []
    for h in yn.HEDEFLER:
        k6.append({"hedef": h, "on_agirlik": ozet(t[h][:, 2])["ortalama"], **{f"guncel_{k}": v for k, v in ozet(t[h][:, 2], iw).items()}})
    k6 = pd.DataFrame(k6)
    _yaz(k6, "yenilenme_k6.csv")
    _yaz(pd.DataFrame([{"model": k[0], "alfa": k[1], "on": on[k], "sonsal": son_w[k]} for k in on]), "yenilenme_k6_agirlik.csv")
    print(k6.round(3).to_string())

    # geriye dönük 30 yıllık olasılık zaman serisi (T1), BPT 0,5 ve Poisson, kayma μ, gerilmesiz
    zs = []
    for yil in range(1500, 2027, 5):
        for m in ("bpt", "poisson"):
            r2 = np.random.default_rng(TOHUM)
            o2 = agac_ornekle(4000, r2, sabit=dict(model=m, alfa=0.5, mu_kaynak="kayma", gerilme="yok",
                                                   silivri2025="etkisiz", bagimlilik="olay_duzeltmeli"))
            t2 = tahmin(o2, float(yil), (30,))
            for h in ("T1_istanbul_cekirdek", "T3_ana_fay"):
                zs.append({"yil": yil, "model": m, "hedef": h, **ozet(t2[h][:, 0])})
    _yaz(pd.DataFrame(zs), "yenilenme_zaman_serisi.csv")


def main():
    ap = argparse.ArgumentParser()
    sp = ap.add_subparsers(dest="cmd", required=True)
    sp.add_parser("k0")
    g = sp.add_parser("geriye")
    g.add_argument("--J", type=int, default=4000)
    g.add_argument("--varyant", action="store_true")
    g = sp.add_parser("guc")
    g.add_argument("--J", type=int, default=2000)
    g.add_argument("--n05", type=int, default=200)
    g.add_argument("--n03", type=int, default=100)
    g.add_argument("--npoi", type=int, default=200)
    g.add_argument("--jobs", type=int, default=4)
    g = sp.add_parser("agac")
    g.add_argument("--N", type=int, default=40_000)
    a = ap.parse_args()
    {"k0": cmd_k0, "geriye": cmd_geriye, "guc": cmd_guc, "agac": cmd_agac}[a.cmd](a)


if __name__ == "__main__":
    main()
