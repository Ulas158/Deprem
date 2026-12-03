"""Belirsiz hafızalı fay parçaları: ön kayıtlı sınama ve rapor.

Önce: scripts/fault_memory.py (ana + --placebo), scripts/fault_memory_etas.py
Çıktı: reports/fault_memory.md, reports/tables/fault_memory_*.csv, reports/figures/fault_memory_*.png
"""

from __future__ import annotations

import json
import pickle
from pathlib import Path

import numpy as np
import pandas as pd

from deprem import fault_memory as fm
from deprem.geo import haversine_km
from deprem.region import SUBREGIONS

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "runs" / "fault_memory"
REP = ROOT / "reports"
B = 2000
MARMARA = SUBREGIONS["marmara"]


# ------------------------------------------------------------------ hedefler
def targets(coords, mmin: float, mainshock_only: bool) -> pd.DataFrame:
    cat = fm.load_instrumental(ROOT)
    big = cat[cat["mw"] >= mmin].copy()
    d = fm.section_distance(fm.Sections(None, coords, None), big["latitude"].to_numpy(),
                            big["longitude"].to_numpy())
    big["sec"] = d.argmin(1)
    big["d_km"] = d.min(1)
    big = big[big["d_km"] <= fm.SEED_KM].copy()
    # ana şok: aynı veya daha büyük bir depremden sonraki 365 gün ve 100 km içinde değil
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


def event_matrix(tg: pd.DataFrame, years, S) -> np.ndarray:
    n = np.zeros((len(years), S))
    for _, e in tg.iterrows():
        if years[0] <= e["Y"] <= years[-1]:
            n[e["Y"] - years[0], int(e["sec"])] += 1
    return n


# ------------------------------------------------------------------ puanlar
def bern_ll(q, n):
    q = np.clip(q, 1e-12, 1 - 1e-12)
    hit = n > 0
    return np.where(hit, np.log(q), np.log1p(-q))


def pois_ll(lam, n):
    lam = np.maximum(lam, 1e-15)
    return n * np.log(lam) - lam


def block_boot(dl_year, n_year, years, rng, block=10):
    """Yıl başına LL farkı ve olay sayısından 10 yıllık bloklarla bootstrap IG dağılımı."""
    blocks = (years - years[0]) // block
    ub = np.unique(blocks)
    D = np.array([dl_year[blocks == b].sum() for b in ub])
    N = np.array([n_year[blocks == b].sum() for b in ub])
    idx = rng.integers(0, len(ub), (B, len(ub)))
    Ds, Ns = D[idx].sum(1), N[idx].sum(1)
    ig = np.where(Ns > 0, Ds / np.maximum(Ns, 1), 0.0)
    return ig


def summarize(name, dl, n, years, rng, mask_sec=None, poisson=False):
    if mask_sec is not None:
        dl = dl[:, mask_sec]
        n = n[:, mask_sec]
    ny = n.sum(1) if poisson else (n > 0).sum(1)
    N = int(ny.sum())
    dly = dl.sum(1)
    ig = dly.sum() / max(N, 1)
    boot = block_boot(dly, ny, years, rng)
    p = (1 + (boot <= 0).sum()) / (B + 1)
    lo, hi = np.quantile(boot, [0.025, 0.975])
    return {"karşılaştırma": name, "olay": N, "olay başına kazanç": round(ig, 3),
            "%95 GA": f"[{lo:+.3f}, {hi:+.3f}]", "p (tek yönlü)": round(p, 4)}


def holm(ps):
    ps = np.asarray(ps)
    o = np.argsort(ps)
    adj = np.empty_like(ps)
    run = 0
    for r, i in enumerate(o):
        run = max(run, (len(ps) - r) * ps[i])
        adj[i] = min(1.0, run)
    return adj


def main():
    rng = np.random.default_rng(7)
    sec = pd.read_csv(RUN / "sections.csv")
    coords = pickle.load(open(RUN / "sections_coords.pkl", "rb"))
    S = len(sec)
    A = np.load(RUN / "ana.npz")
    PL = np.load(RUN / "plasebo.npz")
    E = np.load(RUN / "etas.npz")
    years = A["years"][:-1]          # 1900-2025 (2026 tahmini puanlanmaz)
    frac = np.minimum(1.0, sec["len_km"].to_numpy() / sec["L_kar"].to_numpy())

    def q(arr, key):
        return arr[key][:-1] * frac

    qR, qP = q(A, "pR"), q(A, "pP")
    qRs = (1 - fm.FLOOR) * qR + fm.FLOOR * qP
    qR0, qP0 = q(A, "pR0"), q(A, "pP0")
    qR0s = (1 - fm.FLOOR) * qR0 + fm.FLOOR * qP0
    qRpl, qPpl = q(PL, "pR"), q(PL, "pP")
    qRpls = (1 - fm.FLOOR) * qRpl + fm.FLOOR * qPpl

    tg_main = targets(coords, fm.M_TARGET, True)
    tg_all = targets(coords, fm.M_TARGET, False)
    n_main = event_matrix(tg_main, years, S)
    n_all = event_matrix(tg_all, years, S)

    rows = []
    # H1
    dl1 = bern_ll(qRs, n_main) - bern_ll(qP, n_main)
    rows.append(summarize("H1: hafızalı (Bayesçi) − hafızasız, ana şoklar M≥6,5, 1900-2025", dl1, n_main, years, rng))
    # H2: ETAS × g vs ETAS, 1920-2025, tüm hedefler
    ey = E["years"]
    sl = slice(int(ey[0] - years[0]), int(ey[-1] - years[0]) + 1)
    g = qRs[sl] / qP[sl]
    lam = E["lam"]
    dl2 = pois_ll(lam * g, n_all[sl]) - pois_ll(lam, n_all[sl])
    rows.append(summarize("H2: ETAS × hafıza çarpanı − ETAS, tüm M≥6,5, 1920-2025", dl2, n_all[sl], ey, rng, poisson=True))
    adj = holm([rows[0]["p (tek yönlü)"], rows[1]["p (tek yönlü)"]])
    rows[0]["Holm p"], rows[1]["Holm p"] = round(adj[0], 4), round(adj[1], 4)
    primary = pd.DataFrame(rows)

    # ikincil
    sec_rows = []
    mmask = MARMARA.contains(sec.rename(columns={"mid_lat": "latitude", "mid_lon": "longitude"})).to_numpy()
    sec_rows.append(summarize("Yalnız öncül (ağırlıksız) − hafızasız, ana şoklar", bern_ll(qR0s, n_main) - bern_ll(qP0, n_main),
                              n_main, years, rng))
    sec_rows.append(summarize("Plasebo: tarihleri karıştırılmış geçmiş − hafızasız", bern_ll(qRpls, n_main) - bern_ll(qPpl, n_main),
                              n_main, years, rng))
    sec_rows.append(summarize("Hafızalı, taban karışımı olmadan − hafızasız", bern_ll(qR, n_main) - bern_ll(qP, n_main),
                              n_main, years, rng))
    for mm in (6.0, 7.0):
        t = targets(coords, mm, True)
        n = event_matrix(t, years, S)
        sec_rows.append(summarize(f"Eşik M≥{mm:.1f}, ana şoklar", bern_ll(qRs, n) - bern_ll(qP, n), n, years, rng))
    for nm, lab in (("tdfhsiz", "Diri Fay Haritası izleri olmadan (sızıntı kontrolü)"),
                    ("plasebo_tdfhsiz", "Plasebo, Diri Fay Haritası izleri olmadan")):
        X = np.load(RUN / f"{nm}.npz")
        xR, xP = q(X, "pR"), q(X, "pP")
        xRs = (1 - fm.FLOOR) * xR + fm.FLOOR * xP
        sec_rows.append(summarize(f"{lab}: H1", bern_ll(xRs, n_main) - bern_ll(xP, n_main), n_main, years, rng))
        gx = xRs[sl] / xP[sl]
        sec_rows.append(summarize(f"{lab}: H2", pois_ll(lam * gx, n_all[sl]) - pois_ll(lam, n_all[sl]),
                                  n_all[sl], ey, rng, poisson=True))
    sec_rows.append(summarize("Marmara alt bölgesi, ana şoklar", dl1, n_main, years, rng, mask_sec=mmask))
    sec_rows.append(summarize("Marmara, ETAS × çarpan − ETAS", dl2, n_all[sl], ey, rng, mask_sec=mmask, poisson=True))
    secondary = pd.DataFrame(sec_rows)

    # olay olay tablo
    ev_rows = []
    for _, e in tg_all.sort_values("time").iterrows():
        yi = e["Y"] - years[0]
        s = int(e["sec"])
        if yi < 0 or yi >= len(years):
            continue
        r = {"tarih": e["time"].strftime("%Y-%m-%d"), "Mw": round(e["mw"], 2),
             "fay": sec.at[s, "name"] if isinstance(sec.at[s, "name"], str) else sec.at[s, "fault_id"],
             "artçı?": "evet" if e["artci"] else "",
             "hafızalı/hafızasız": round(qRs[yi, s] / qP[yi, s], 2),
             "yalnız öncül": round(qR0s[yi, s] / qP0[yi, s], 2)}
        ev_rows.append(r)
    evt = pd.DataFrame(ev_rows)

    # genel kalibrasyon: yıllık beklenen hedef sayısı
    cal = {"hafızasız beklenen (yıl başına)": float(qP.sum(1).mean()),
           "hafızalı beklenen": float(qRs.sum(1).mean()),
           "gözlenen ana şok (yıl başına)": float((n_main > 0).sum() / len(years)),
           "ETAS beklenen (1920-2025)": float(lam.sum(1).mean()),
           "gözlenen tümü (1920-2025)": float(n_all[sl].sum() / len(ey))}

    # ızgara ağırlıkları
    grid = A["grid"]
    wg = A["wg"]
    post = pd.DataFrame({"alpha": grid[:, 0], "eps_g": grid[:, 1], "1900": wg[0], "1950": wg[50],
                         "2000": wg[100], "2026": wg[-1]})
    a_mean = {y: float((wg[i] * grid[:, 0]).sum()) for y, i in (("1900", 0), ("2026", -1))}
    e_mean = {y: float((wg[i] * grid[:, 1]).sum()) for y, i in (("1900", 0), ("2026", -1))}

    # Marmara 30 yıl
    U = np.load(RUN / "ufuk_30y.npz")
    mar = sec[mmask & (sec["v"] >= 10)].copy()
    mar["30 yıl hafızalı"] = U["p30"][mar.index]
    mar["30 yıl hafızasız"] = U["p30P"][mar.index]
    mar["2026 hafıza çarpanı"] = (A["pR"][-1] / A["pP"][-1])[mar.index]
    st = pickle.load(open(RUN / "state_2026.pkl", "rb"))["last_q"]
    mar["son kırılma (medyan)"] = st[1][mar.index].round(0)
    mar["son kırılma %10-%90"] = [f"{st[0][i]:.0f}-{st[2][i]:.0f}" for i in mar.index]
    mar = mar.sort_values("mid_lon")
    agg = {}
    for lo, hi, nm in ((26.0, 30.6, "Ganos-İzmit ana Marmara fayı"), (27.9, 29.3, "Orta Marmara (İstanbul açıkları)")):
        mm = mar["mid_lon"].between(lo, hi)
        fr = np.minimum(1.0, mar.loc[mm, "len_km"] / mar.loc[mm, "L_kar"])
        agg[nm] = {"parça": int(mm.sum()),
                   "hafızalı": float(1 - np.exp(-(mar.loc[mm, "30 yıl hafızalı"] * fr).sum())),
                   "hafızasız": float(1 - np.exp(-(mar.loc[mm, "30 yıl hafızasız"] * fr).sum()))}

    (REP / "tables").mkdir(parents=True, exist_ok=True)
    primary.to_csv(REP / "tables" / "fault_memory_birincil.csv", index=False)
    secondary.to_csv(REP / "tables" / "fault_memory_ikincil.csv", index=False)
    evt.to_csv(REP / "tables" / "fault_memory_olaylar.csv", index=False)
    mar.to_csv(REP / "tables" / "fault_memory_marmara_2026.csv", index=False)
    post.to_csv(REP / "tables" / "fault_memory_izgara.csv", index=False)
    json.dump({"cal": cal, "a_mean": a_mean, "e_mean": e_mean, "n_main": int((n_main > 0).sum()),
               "n_all": int(n_all.sum()), "S": S, "marmara_30y": agg},
              open(RUN / "ozet.json", "w"), ensure_ascii=False, indent=1)
    pd.set_option("display.width", 250)
    print(primary.to_string())
    print(secondary.to_string())
    print(json.dumps(cal, ensure_ascii=False, indent=1), a_mean, e_mean)
    print(json.dumps(agg, ensure_ascii=False, indent=1))
    print(evt.to_string())
    print(mar[["name", "mid_lon", "mid_lat", "v", "30 yıl hafızalı", "30 yıl hafızasız", "2026 hafıza çarpanı",
               "son kırılma (medyan)", "son kırılma %10-%90"]].to_string())


if __name__ == "__main__":
    main()
