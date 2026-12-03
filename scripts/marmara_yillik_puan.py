"""Marmara yıllık olasılık modeli: ön kayıtlı sınama (H1, H2), ikincil analizler ve 2027 tahmini.

Önce: scripts/marmara_yillik.py, scripts/marmara_saat.py --no-tdfh (+ ikinciller)
Çıktı: runs/marmara_yillik/ozet.json, reports/tables/marmara_yillik_*.csv, reports/figures/marmara_yillik_*.png
"""

from __future__ import annotations

import json
import pickle
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import poisson

from deprem import fault_memory as fm
from deprem import marmara_yillik as my

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "runs" / "marmara_yillik"
REP = ROOT / "reports"
B = 2000
H1_YEARS = np.arange(1975, 2026)


# ------------------------------------------------------------------ ortak
def pois_ll(lam, n):
    lam = np.maximum(lam, 1e-15)
    return n * np.log(lam) - lam


def bern_ll(q, n):
    q = np.clip(q, 1e-12, 1 - 1e-12)
    return np.where(n > 0, np.log(q), np.log1p(-q))


def boot(dl_year, n_year, years, rng, block):
    blocks = (years - years[0]) // block
    ub = np.unique(blocks)
    D = np.array([dl_year[blocks == b].sum() for b in ub])
    N = np.array([n_year[blocks == b].sum() for b in ub])
    idx = rng.integers(0, len(ub), (B, len(ub)))
    Ds, Ns = D[idx].sum(1), N[idx].sum(1)
    return np.where(Ns > 0, Ds / np.maximum(Ns, 1), 0.0)


def summarize(name, dl, n, years, rng, block, counts=True):
    ny = n.sum(1) if counts else (n > 0).sum(1)
    N = int(ny.sum())
    dly = dl.sum(1)
    ig = dly.sum() / max(N, 1)
    bs = boot(dly, ny, years, rng, block)
    p = (1 + (bs <= 0).sum()) / (B + 1)
    lo, hi = np.quantile(bs, [0.025, 0.975])
    return {"karşılaştırma": name, "olay": N, "olay başına kazanç": round(float(ig), 3),
            "%95 GA": f"[{lo:+.3f}, {hi:+.3f}]", "p (tek yönlü)": round(float(p), 4)}


def holm(ps):
    ps = np.asarray(ps, float)
    o = np.argsort(ps)
    adj = np.empty_like(ps)
    run = 0.0
    for r, i in enumerate(o):
        run = max(run, (len(ps) - r) * ps[i])
        adj[i] = min(1.0, run)
    return adj


# ------------------------------------------------------------------ H1
def h1_targets(cells, mmin):
    cat = my.load_catalog(ROOT)
    t = cat[my.box_mask(cat["latitude"], cat["longitude"], my.BOX_TEST) & (cat["mag"] >= mmin)
            & cat["time"].dt.year.between(H1_YEARS[0], H1_YEARS[-1])].copy()
    t["cell"] = my.cell_index(t["latitude"], t["longitude"], cells)
    t = t[t["cell"] >= 0]
    n = np.zeros((len(H1_YEARS), len(cells)))
    for _, e in t.iterrows():
        n[e["time"].year - H1_YEARS[0], e["cell"]] += 1
    return t, n


def combine(bg, tr, G, norm=True):
    if norm:
        G = G * bg.sum(1, keepdims=True) / (bg * G).sum(1, keepdims=True)
    return bg * G + tr


def h1(rng):
    cells = pd.read_csv(RUN / "cells.csv")
    E = np.load(RUN / "etas.npz")
    R = np.load(RUN / "rs.npz")
    fits = pd.read_csv(RUN / "etas_fits.csv")
    ny = len(H1_YEARS)
    assert (E["years"][:ny] == H1_YEARS).all() and (R["years"][:ny] == H1_YEARS).all()
    res, extra = [], {}
    out = {}
    for m in (5.0, 5.5):
        tg, n = h1_targets(cells, m)
        bg, tr = E[f"bg_{m}"][:ny], E[f"tr_{m}"][:ny]
        lamE = bg + tr
        G = R["G"][:ny]
        lamB = combine(bg, tr, G)
        out[m] = {"n": n, "tg": tg, "lamE": lamE, "lamB": lamB, "bg": bg, "tr": tr}
        if m == 5.0:
            prim = summarize("H1: ETAS + Coulomb hız-durum (uzaysal) − ETAS, M≥5,0, 1975-2025",
                             pois_ll(lamB, n) - pois_ll(lamE, n), n, H1_YEARS, rng, 1)
            res.append(("Normalize edilmemiş kazanç (zaman + yer) − ETAS",
                        pois_ll(combine(bg, tr, G, norm=False), n) - pois_ll(lamE, n), n))
            res.append(("Dikdörtgen kaynak geometrisi − ETAS",
                        pois_ll(combine(bg, tr, R["G_dikdortgen"][:ny]), n) - pois_ll(lamE, n), n))
            # Poisson referansı: durağan ETAS ortalaması
            fy = fits["year"].to_numpy()
            nfit = np.array([fits["n"].to_numpy()[np.flatnonzero(fy <= Y)[-1]] for Y in H1_YEARS])
            lamP = bg / (1 - np.minimum(nfit, 0.95))[:, None]
            res.append(("ETAS − Poisson (durağan)", pois_ll(lamE, n) - pois_ll(lamP, n), n))
            res.append(("ETAS + Coulomb − Poisson (durağan)", pois_ll(lamB, n) - pois_ll(lamP, n), n))
            # hız-durum ızgarası: 1975-1999 ile seç, 2000-2025'te puanla
            tr_mask = H1_YEARS < 2000
            best, bestll = None, -np.inf
            grid_rows = []
            for k in R.files:
                if not k.startswith("G_0"):
                    continue
                lb = combine(bg, tr, R[k][:ny])
                ll_tr = (pois_ll(lb, n) - pois_ll(lamE, n))[tr_mask].sum()
                ll_te = (pois_ll(lb, n) - pois_ll(lamE, n))[~tr_mask].sum()
                grid_rows.append({"ayar": k[2:], "1975-1999 LL farkı": round(ll_tr, 2),
                                  "2000-2025 LL farkı": round(ll_te, 2)})
                if ll_tr > bestll:
                    best, bestll = k, ll_tr
            lb = combine(bg, tr, R[best][:ny])
            dl = pois_ll(lb, n) - pois_ll(lamE, n)
            res.append((f"Izgaradan seçilen ayar ({best[2:]}), yalnız 2000-2025",
                        dl[~tr_mask], n[~tr_mask], H1_YEARS[~tr_mask]))
            extra["izgara"] = grid_rows
            extra["secilen"] = best[2:]
            # N-testi
            cnt = n.sum(1)
            for nm, lam in (("ETAS", lamE), ("ETAS + Coulomb", lamB)):
                L = lam.sum(1)
                lo, hi = poisson.ppf(0.025, L), poisson.ppf(0.975, L)
                extra[f"N-testi {nm}"] = {
                    "aralıkta yıl oranı": round(float(((cnt >= lo) & (cnt <= hi)).mean()), 3),
                    "beklenen toplam": round(float(L.sum()), 1), "gözlenen toplam": int(cnt.sum())}
        else:
            res.append(("Eşik M≥5,5", pois_ll(lamB, n) - pois_ll(lamE, n), n))
    sec_rows = []
    for r in res:
        if len(r) == 3:
            sec_rows.append(summarize(r[0], r[1], r[2], H1_YEARS, rng, 1))
        else:
            sec_rows.append(summarize(r[0], r[1], r[2], r[3], rng, 1))
    return prim, sec_rows, extra, out, cells


# ------------------------------------------------------------------ H2
def h2_targets(coords, mmin, mainshock_only=True):
    cat = fm.load_instrumental(ROOT)
    big = cat[cat["mw"] >= mmin].copy()
    d = fm.section_distance(fm.Sections(None, coords, None), big["latitude"].to_numpy(),
                            big["longitude"].to_numpy())
    big["sec"] = d.argmin(1)
    big["d_km"] = d.min(1)
    big = big[big["d_km"] <= fm.SEED_KM].copy()
    from deprem.geo import haversine_km
    c55 = cat[cat["mw"] >= 5.5]
    after = []
    for _, e in big.iterrows():
        prev = c55[(c55["time"] < e["time"]) & (c55["time"] >= e["time"] - pd.Timedelta(days=365))
                   & (c55["mw"] >= e["mw"])]
        dd = haversine_km(e["latitude"], e["longitude"], prev["latitude"].to_numpy(), prev["longitude"].to_numpy())
        after.append(bool((dd <= 100).any()))
    big["artci"] = after
    if mainshock_only:
        big = big[~big["artci"]]
    big["Y"] = big["time"].dt.year
    return big


def ev_matrix(tg, years, S):
    n = np.zeros((len(years), S))
    for _, e in tg.iterrows():
        if years[0] <= e["Y"] <= years[-1]:
            n[e["Y"] - years[0], int(e["sec"])] += 1
    return n


def h2(rng):
    sec = pd.read_csv(RUN / "sections.csv")
    coords = pickle.load(open(RUN / "sections_coords.pkl", "rb"))
    S = len(sec)
    frac = np.minimum(1.0, sec["len_km"].to_numpy() / sec["L_kar"].to_numpy())
    A = np.load(RUN / "saat_tdfhsiz.npz")
    years = A["years"][:-2]                      # 1900-2025
    ny = len(years)

    def qs(X, k):
        q = X[k][:ny] * frac
        qP = X["pP"][:ny] * frac
        return (1 - fm.FLOOR) * q + fm.FLOOR * qP if k != "pP" else qP

    tg = h2_targets(coords, fm.M_TARGET, True)
    n = ev_matrix(tg, years, S)
    qR, qC, qP = qs(A, "pR"), qs(A, "pC3"), qs(A, "pP")
    prim = summarize("H2: hafıza + Coulomb saat kayması − hafıza, ana şoklar M≥6,5, 1900-2025",
                     bern_ll(qC, n) - bern_ll(qR, n), n, years, rng, 10, counts=False)
    mm = my.box_mask(sec["mid_lat"], sec["mid_lon"], my.BOX_TEST)
    rows = []
    rows.append(summarize("Hafıza (izsiz) − hafızasız", bern_ll(qR, n) - bern_ll(qP, n), n, years, rng, 10, False))
    rows.append(summarize("Hafıza + saat kayması − hafızasız", bern_ll(qC, n) - bern_ll(qP, n), n, years, rng, 10, False))
    for d in (1, 10):
        rows.append(summarize(f"Δσ = {d} MPa: saat kaymalı − hafıza", bern_ll(qs(A, f"pC{d}"), n) - bern_ll(qR, n),
                              n, years, rng, 10, False))
    for d in (6.0, 7.0):
        t2 = h2_targets(coords, d, True)
        n2 = ev_matrix(t2, years, S)
        rows.append(summarize(f"Eşik M≥{d:.1f}: saat kaymalı − hafıza", bern_ll(qC, n2) - bern_ll(qR, n2),
                              n2, years, rng, 10, False))
    dl = bern_ll(qC, n) - bern_ll(qR, n)
    rows.append(summarize("Geniş Marmara parçaları: saat kaymalı − hafıza", dl[:, mm], n[:, mm], years, rng, 10, False))
    for nm, lab in (("saat_tdfhsiz_izkaynak", "İz geometrili Coulomb kaynakları (sızıntı riski)"),
                    ("saat_tdfh", "Diri Fay Haritası izli hafıza temeli (PR #24 birincili)"),
                    ("saat_tdfhsiz_duzeltme", "Olay terimi düzeltilmiş hafıza (ön kayıt sonrası)")):
        p = RUN / f"{nm}.npz"
        if p.exists():
            X = np.load(p)
            rows.append(summarize(f"{lab}: hafıza − hafızasız", bern_ll(qs(X, "pR"), n) - bern_ll(qs(X, "pP"), n),
                                  n, years, rng, 10, False))
            rows.append(summarize(f"{lab}: saat kaymalı − hafıza", bern_ll(qs(X, "pC3"), n) - bern_ll(qs(X, "pR"), n),
                                  n, years, rng, 10, False))
    # olay olay
    ev_rows = []
    for _, e in tg.sort_values("time").iterrows():
        yi = e["Y"] - years[0]
        s = int(e["sec"])
        if 0 <= yi < ny:
            ev_rows.append({"tarih": e["time"].strftime("%Y-%m-%d"), "Mw": round(e["mw"], 2),
                            "boylam": round(e["longitude"], 2), "enlem": round(e["latitude"], 2),
                            "fay": sec.at[s, "name"] if isinstance(sec.at[s, "name"], str) else "",
                            "saat kaymalı / hafıza": round(qC[yi, s] / qR[yi, s], 2),
                            "hafıza / hafızasız": round(qR[yi, s] / qP[yi, s], 2)})
    return prim, rows, pd.DataFrame(ev_rows), A, sec, frac


# ------------------------------------------------------------------ 2027
def forecast_2027(h1out, cells, A, sec, frac, use_rs: bool, use_clock: bool):
    E = np.load(RUN / "etas.npz")
    R = np.load(RUN / "rs.npz")
    yi_e = int(np.flatnonzero(E["years"] == 2027)[0])
    yi_r = int(np.flatnonzero(R["years"] == 2027)[0])
    yi_a = int(np.flatnonzero(A["years"] == 2027)[0])
    rows = []
    for box in (my.BOX_CORE, my.BOX_IST):
        cm = my.box_mask(cells["lat"], cells["lon"], box)
        sm = my.box_mask(sec["mid_lat"], sec["mid_lon"], box)
        r = {"bölge": box.name}
        for m in (5.0, 5.5, 6.0):
            bg, tr = E[f"bg_{m}"][yi_e], E[f"tr_{m}"][yi_e]
            G = R["G"][yi_r]
            # normalizasyon sınama bölgesinin tamamında (ön kayıt)
            Gn = G * bg.sum() / (bg * G).sum()
            lE = (bg + tr)[cm].sum()
            lB = (bg * Gn + tr)[cm].sum()
            r[f"M≥{m:.1f} ETAS"] = 1 - np.exp(-lE)
            r[f"M≥{m:.1f} ETAS+Coulomb"] = 1 - np.exp(-lB)
        for m, sc in ((6.5, 1.0), (7.0, 10 ** -0.5)):
            tr = E[f"tr_{m}"][yi_e][cm].sum()
            for key, lab in (("pR", "hafıza"), ("pC3", "hafıza+saat"), ("pP", "hafızasız")):
                q = A[key][yi_a] * frac
                if key != "pP":
                    q = (1 - fm.FLOOR) * q + fm.FLOOR * A["pP"][yi_a] * frac
                r[f"M≥{m:.1f} 1 yıl {lab}"] = 1 - np.exp(-(sc * q[sm].sum() + tr))
            for H in (10, 30):
                for key, lab in (("pR", "hafıza"), ("pC3", "hafıza+saat"), ("pP", "hafızasız")):
                    q = A[f"{key}_{H}y"] * frac
                    r[f"M≥{m:.1f} {H} yıl {lab}"] = 1 - np.exp(-sc * q[sm].sum())
        for nm, lab in (("saat_tdfh", "izli temel"), ("saat_tdfhsiz_duzeltme", "düzeltilmiş temel")):
            p = RUN / f"{nm}.npz"
            if not p.exists():
                continue
            X = np.load(p)
            for H in (10, 30):
                q = X[f"pR_{H}y"] * frac
                r[f"M≥6.5 {H} yıl hafıza ({lab})"] = 1 - np.exp(-q[sm].sum())
                r[f"M≥7.0 {H} yıl hafıza ({lab})"] = 1 - np.exp(-(10 ** -0.5) * q[sm].sum())
            xi = int(np.flatnonzero(X["years"] == 2027)[0])
            q = ((1 - fm.FLOOR) * X["pR"][xi] + fm.FLOOR * X["pP"][xi]) * frac
            r[f"M≥6.5 1 yıl hafıza ({lab})"] = 1 - np.exp(-(q[sm].sum() + E["tr_6.5"][yi_e][cm].sum()))
        # ana Marmara fayı (kayma hızı ≥ 10 mm/yıl) — PR #24 ile karşılaştırma
        smf = sm & (sec["v"].to_numpy() >= 10)
        for key, lab in (("pR", "hafıza"), ("pP", "hafızasız")):
            r[f"Ana fay M≥6.5 30 yıl {lab}"] = 1 - np.exp(-(A[f"{key}_30y"] * frac)[smf].sum())
        rows.append(r)
    return pd.DataFrame(rows)


def figures(h1out, cells, A, sec, frac):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    E = np.load(RUN / "etas.npz")
    R = np.load(RUN / "rs.npz")
    cm = my.box_mask(cells["lat"], cells["lon"], my.BOX_CORE)
    yrs = E["years"]
    fig, ax = plt.subplots(2, 1, figsize=(9, 7))
    for m, col in ((5.0, "#2b6cb0"), (6.0, "#c05621")):
        bg, tr = E[f"bg_{m}"], E[f"tr_{m}"]
        G = R["G"][: len(yrs)] if len(R["years"]) == len(yrs) else R["G"][np.searchsorted(R["years"], yrs)]
        Gn = G * bg.sum(1, keepdims=True) / (bg * G).sum(1, keepdims=True)
        pE = 1 - np.exp(-(bg + tr)[:, cm].sum(1))
        pB = 1 - np.exp(-(bg * Gn + tr)[:, cm].sum(1))
        ax[0].plot(yrs, pE * 100, "-", color=col, label=f"M≥{m:.0f} ETAS")
        ax[0].plot(yrs, pB * 100, "--", color=col, label=f"M≥{m:.0f} ETAS + Coulomb")
        cat = my.load_catalog(ROOT)
        ev = cat[my.box_mask(cat["latitude"], cat["longitude"], my.BOX_CORE) & (cat["mag"] >= m)
                 & (cat["time"].dt.year >= 1975)]
        for y in ev["time"].dt.year.unique():
            ax[0].plot([y], [100 if m == 5 else 96], "v", color=col, ms=5)
    ax[0].set_ylabel("yıllık olasılık (%)")
    ax[0].set_title("Çekirdek Marmara: o yıl en az bir deprem olasılığı (▼: gerçekleşen yıl)")
    ax[0].legend(fontsize=8, ncol=2)
    ax[0].set_ylim(0, 105)
    sm = my.box_mask(sec["mid_lat"], sec["mid_lon"], my.BOX_CORE) & (sec["v"].to_numpy() >= 10)
    ya = A["years"]
    for key, lab, st in (("pR", "fay hafızası", "-"), ("pC3", "hafıza + Coulomb saat kayması", "--"),
                         ("pP", "hafızasız (Poisson)", ":")):
        q = A[key] * frac
        if key != "pP":
            q = (1 - fm.FLOOR) * q + fm.FLOOR * A["pP"] * frac
        ax[1].plot(ya, (1 - np.exp(-q[:, sm].sum(1))) * 100, st, color="k", label=lab)
    for y in (1912, 1999):
        ax[1].axvline(y, color="#c05621", lw=0.8)
    ax[1].set_ylabel("yıllık olasılık (%)")
    ax[1].set_title("Ana Marmara fayı (Ganos-İzmit): o yıl M≥6,5 deprem başlama olasılığı")
    ax[1].legend(fontsize=8)
    fig.tight_layout()
    (REP / "figures").mkdir(parents=True, exist_ok=True)
    fig.savefig(REP / "figures" / "marmara_yillik_zaman.png", dpi=130)


def main():
    rng = np.random.default_rng(11)
    p1, s1, ex1, h1out, cells = h1(rng)
    p2, s2, evt, A, sec, frac = h2(rng)
    adj = holm([p1["p (tek yönlü)"], p2["p (tek yönlü)"]])
    p1["Holm p"], p2["Holm p"] = round(adj[0], 4), round(adj[1], 4)
    for p in (p1, p2):
        p["karar"] = "destekleniyor" if (p["olay başına kazanç"] > 0 and p["Holm p"] < 0.05) else "desteklenmedi"
    prim = pd.DataFrame([p1, p2])
    use_rs = p1["karar"] == "destekleniyor"
    use_clock = p2["karar"] == "destekleniyor"
    fc = forecast_2027(h1out, cells, A, sec, frac, use_rs, use_clock)
    figures(h1out, cells, A, sec, frac)
    (REP / "tables").mkdir(parents=True, exist_ok=True)
    prim.to_csv(REP / "tables" / "marmara_yillik_birincil.csv", index=False)
    pd.DataFrame(s1).to_csv(REP / "tables" / "marmara_yillik_h1_ikincil.csv", index=False)
    pd.DataFrame(s2).to_csv(REP / "tables" / "marmara_yillik_h2_ikincil.csv", index=False)
    evt.to_csv(REP / "tables" / "marmara_yillik_h2_olaylar.csv", index=False)
    fc.to_csv(REP / "tables" / "marmara_yillik_2027.csv", index=False)
    json.dump({"h1_extra": ex1, "use_rs": use_rs, "use_clock": use_clock}, open(RUN / "ozet.json", "w"),
              ensure_ascii=False, indent=1, default=float)
    pd.set_option("display.width", 250)
    pd.set_option("display.max_columns", 50)
    print(prim.to_string())
    print(pd.DataFrame(s1).to_string())
    print(pd.DataFrame(s2).to_string())
    print(json.dumps(ex1, ensure_ascii=False, indent=1, default=float))
    print(fc.T.to_string())
    print(evt.to_string())


if __name__ == "__main__":
    main()
