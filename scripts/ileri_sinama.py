"""Marmara'da üç modelin ileriye doğru sınanması (ön kayıt: docs/onkayit_ileri_sinama.md).

Kullanım:
    python scripts/ileri_sinama.py fay --jobs 3       # F: fay hafızası, 1500-2025, 3 tohum -> runs/ileri_sinama/
    python scripts/ileri_sinama.py gercek             # P, R, R0,5 gerçek geçmişte
    python scripts/ileri_sinama.py yapay --jobs 4     # P ve R dünyaları, 300'er yapay geçmiş
    python scripts/ileri_sinama.py puanla             # K1-K8, reports/tables/ileri_sinama_*.csv
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fault_memory_fix as fx  # noqa: E402

from deprem import fault_memory as fm  # noqa: E402
from deprem import fay_senaryo as fsn  # noqa: E402
from deprem import ileri_sinama as isn  # noqa: E402
from deprem import yenilenme as yn  # noqa: E402
from deprem.region import SUBREGIONS  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "runs" / "ileri_sinama"
TAB = ROOT / "reports" / "tables"
FIG = ROOT / "reports" / "figures"
TOHUMLAR = (2026, 2027, 2028)
J = 4000
TOHUM = 2026
N_YAPAY = 300
OLAY_ARALIK = (4, 12)
log = logging.getLogger("ileri")


# ------------------------------------------------------------------ F: fay hafızası
def _f_tek(tohum: int):
    f = OUT / f"fay_{tohum}.npz"
    if f.exists():
        return tohum, 0.0
    t0 = time.time()
    sec = fm.build_sections(fx.GEM)
    ev = fm.load_events(ROOT)
    rupt = fm.sample_ruptures(sec, ev, {}, fm.K_DRAWS, np.random.default_rng(tohum))
    rupt, _, _ = fsn.bagla(rupt, ev, sec.df, "karma", np.random.default_rng(tohum + 500))
    rng = np.random.default_rng(tohum + 1)
    st = fm.init_state(sec, fm.K_DRAWS, rng)
    yrs = ev["year"].to_numpy()
    order = np.argsort(yrs, kind="stable")
    S = len(sec.df)
    pR = np.empty((len(yn.YILLAR), S), np.float32)
    pP = np.empty((len(yn.YILLAR), S), np.float32)
    pos = 0
    for yi, Y in enumerate(yn.YILLAR):
        while pos < len(order) and yrs[order[pos]] < Y:
            i = order[pos]
            fm.apply_event_fixed(st, float(yrs[i]), rupt[i], rng, joint=True, norm="ref")
            pos += 1
        r = fm.forecast_year(st, float(Y))
        pR[yi], pP[yi] = r["pR"], r["pP"]
    p30, p30P, _ = fm.multi_year_prob(st, 2026.0, 30.0)   # uygulama kontrolü: PR #29 karma ile karşılaştırma
    np.savez_compressed(f, pR=pR, pP=pP, p30=p30, p30P=p30P)
    if tohum == TOHUMLAR[0]:
        sec.df.to_csv(OUT / "sections.csv", index=False)
        e = ev[["year", "latitude", "longitude", "mag", "src"]]
        e.to_csv(OUT / "fay_olaylari.csv", index=False)
    return tohum, time.time() - t0


def fay(jobs: int):
    OUT.mkdir(parents=True, exist_ok=True)
    with ProcessPoolExecutor(jobs) as ex:
        for t, dt in ex.map(_f_tek, TOHUMLAR):
            log.info("F tohum %d bitti (%.0f sn)", t, dt)


def fay_bolge(sec: pd.DataFrame, pR: np.ndarray, pP: np.ndarray) -> np.ndarray:
    """PR #29 'ana' kutusunda yıllık en az bir M≥6,5 başlama olasılığı (Y,)."""
    mar = (sec["v"] >= 10) & SUBREGIONS["marmara"].contains(
        sec.rename(columns={"mid_lat": "latitude", "mid_lon": "longitude"}))
    m = (mar & sec["mid_lon"].between(26.0, 30.6)).to_numpy()
    frac = np.minimum(1.0, sec["len_km"] / sec["L_kar"]).to_numpy()
    q = pR.astype(float) * frac
    qp = pP.astype(float) * frac
    qs = (1 - fm.FLOOR) * q + fm.FLOOR * qp
    return -np.expm1(-qs[:, m].sum(1))


# ------------------------------------------------------------------ P, R gerçek geçmişte
def _onsel():
    rng = np.random.default_rng(TOHUM)
    gec = yn.gecmis_ornekle(J, rng, "karma")
    mu = yn.mu_kayma(J, rng)
    return gec, mu


def gercek():
    OUT.mkdir(parents=True, exist_ok=True)
    gec, mu = _onsel()
    o = isn.modelleri_calistir(gec.R, mu)
    y = isn.bolge_sonucu(gec.R)
    np.savez_compressed(OUT / "gercek.npz", y=y,
                        **{f"{k}_{a}": v[a] for k, v in o.items() for a in v})


# ------------------------------------------------------------------ yapay geçmişler
def _yapay_tek(args):
    tur, i = args
    rng = np.random.default_rng([TOHUM, 7 if tur == "P" else 11, i])
    while True:
        Rg, a = isn.yapay_dunya(tur, rng)
        n = int(isn.bolge_sonucu(Rg).sum())
        if OLAY_ARALIK[0] <= n <= OLAY_ARALIK[1]:
            break
    _, mu = _onsel_mu()
    y = isn.bolge_sonucu(Rg)
    R1 = Rg[None]
    pP = isn.sirali(R1, mu, "poisson")
    pR = isn.sirali(R1, mu, "bpt", isn.ALFALAR, isn.ALFA_ONSEL)
    llP = isn.bern_ll(pP["p_bolge"], y).sum()
    llR = isn.bern_ll(pR["p_bolge"], y).sum()
    return dict(dunya=tur, i=i, alfa=a, n_yil=n, ll_P=llP, ll_R=llR, dLL=llR - llP,
                dLL_kesim=pR["ll_kesim_yil"].sum() - pP["ll_kesim_yil"].sum())


_MU = {}


def _onsel_mu():
    if not _MU:
        _MU["v"] = _onsel()
    return _MU["v"]


def yapay(jobs: int):
    OUT.mkdir(parents=True, exist_ok=True)
    isler = [(t, i) for t in ("P", "R") for i in range(N_YAPAY)]
    rows = []
    t0 = time.time()
    with ProcessPoolExecutor(jobs) as ex:
        for k, r in enumerate(ex.map(_yapay_tek, isler, chunksize=4)):
            rows.append(r)
            if k % 50 == 0:
                log.info("yapay %d/%d (%.0f sn)", k, len(isler), time.time() - t0)
    pd.DataFrame(rows).to_csv(OUT / "yapay.csv", index=False)


# ------------------------------------------------------------------ puanlama
def puanla():
    TAB.mkdir(parents=True, exist_ok=True)
    G = np.load(OUT / "gercek.npz")
    y = G["y"].astype(bool)
    Y = yn.YILLAR
    sec = pd.read_csv(OUT / "sections.csv")
    pF = np.mean([fay_bolge(sec, *(lambda A: (A["pR"], A["pP"]))(np.load(OUT / f"fay_{t}.npz")))
                  for t in TOHUMLAR], axis=0)
    pF_t = [fay_bolge(sec, *(lambda A: (A["pR"], A["pP"]))(np.load(OUT / f"fay_{t}.npz"))) for t in TOHUMLAR]
    # ek (ön kayıt dışı, sonuçtan sonra; sapma 1): F'nin hafızasız eşi (aynı ağırlıklar, aynı μ)
    pFP = np.mean([fay_bolge(sec, *(lambda A: (A["pP"], A["pP"]))(np.load(OUT / f"fay_{t}.npz")))
                   for t in TOHUMLAR], axis=0)
    p = {"P": G["P_p_bolge"], "R": G["R_p_bolge"], "R05": G["R05_p_bolge"], "F": pF, "FP": pFP}
    ll = {k: isn.bern_ll(v, y) for k, v in p.items()}
    sonuc = {}

    def toplam(k, maske=slice(None)):
        return float(ll[k][maske].sum())

    # yapay geçmişler
    yp = pd.read_csv(OUT / "yapay.csv")
    dP = yp[yp.dunya == "P"]["dLL"].to_numpy()
    dR = yp[yp.dunya == "R"]["dLL"].to_numpy()

    # K1
    d1 = toplam("R") - toplam("P")
    if d1 > 0:
        p1 = float((dP >= d1).mean())
    else:
        p1 = float((-dR >= -d1).mean())
    guc = float((dR >= isn.ESIK_LL).mean())
    yanlis = float((dP >= isn.ESIK_LL).mean())
    if d1 >= isn.ESIK_LL and p1 < 0.05:
        k1 = "biriken gerilim modeli Poisson'dan daha iyi, şansla açıklanması zor"
    elif d1 <= -isn.ESIK_LL and p1 < 0.05:
        k1 = "Poisson daha iyi"
    else:
        k1 = "şanstan ayırt edilemiyor"
    if guc < 0.5:
        k1 += " (K8: sınama zayıf; sonuç kanıt değil)"
    sonuc["K1"] = dict(dLL=d1, p=p1, karar=k1)
    sonuc["K8"] = dict(guc=guc, yanlis_alarm_P_dunyasi=yanlis,
                       dLL_P_dunyasi_q=np.quantile(dP, [0.05, 0.5, 0.95]).tolist(),
                       dLL_R_dunyasi_q=np.quantile(dR, [0.05, 0.5, 0.95]).tolist(),
                       n=[int(len(dP)), int(len(dR))])

    # olay yılları ve işaret sınamaları
    oy = np.flatnonzero(y)

    def isaret(a, b):
        k = int((p[a][oy] > p[b][oy]).sum())
        return k, isn.binom_tek_yonlu(k, len(oy))

    d2 = toplam("F") - toplam("P")
    k2, p2 = isaret("F", "P") if d2 > 0 else isaret("P", "F")
    sonuc["K2"] = dict(dLL=d2, isaret_k=k2, n=len(oy), p=p2,
                       karar=("F daha iyi" if d2 > 0 else "Poisson daha iyi")
                       if abs(d2) >= isn.ESIK_LL and p2 < 0.05 else "şanstan ayırt edilemiyor",
                       tohum_dLL=[float(isn.bern_ll(q, y).sum() - toplam("P")) for q in pF_t])
    d3 = toplam("R") - toplam("F")
    sonuc["K3"] = dict(dLL=d3, karar=("R daha iyi (kanıt zayıf)" if d3 > 0 else "F daha iyi (kanıt zayıf)")
                       if abs(d3) >= isn.ESIK_LL else "ayırt edilemiyor")
    kR, pRs = isaret("R", "P")
    sonuc["K1_isaret"] = dict(k=kR, n=len(oy), p=pRs)
    sonuc["K4"] = dict(dLL_kesim=float(G["R_ll_kesim_yil"].sum() - G["P_ll_kesim_yil"].sum()),
                       dLL_kesim_R05=float(G["R05_ll_kesim_yil"].sum() - G["P_ll_kesim_yil"].sum()),
                       dLL_kesim_yapay_P_q=np.quantile(yp[yp.dunya == "P"]["dLL_kesim"], [0.05, 0.5, 0.95]).tolist())
    m17 = Y >= 1700
    sonuc["K5"] = {f"{a}-{b}": float(ll[a][m17].sum() - ll[b][m17].sum())
                   for a, b in (("R", "P"), ("F", "P"), ("R", "F"))}
    sonuc["K6"] = dict(dLL=toplam("R05") - toplam("P"))
    sonuc["toplam_LL"] = {k: toplam(k) for k in p}
    sonuc["ek_F_eksi_FP"] = dict(dLL=toplam("F") - toplam("FP"), isaret=isaret("F", "FP"))
    sonuc["ek_R_eksi_P_isaret_tum_yillar"] = float((p["R"] > p["P"]).mean())

    # K7 deprem başına tablo
    rows = []
    for t in oy:
        r = dict(yil=int(Y[t]))
        for k in ("P", "R", "R05", "F", "FP"):
            r[f"p_{k}"] = float(p[k][t])
        r["R/P"] = r["p_R"] / r["p_P"]
        r["F/P"] = r["p_F"] / r["p_P"]
        rows.append(r)
    k7 = pd.DataFrame(rows)
    k7.to_csv(TAB / "ileri_sinama_depremler.csv", index=False)
    # yıllık seriler
    pd.DataFrame({"yil": Y, "deprem": y.astype(int), **{f"p_{k}": v for k, v in p.items()},
                  **{f"alfa_{a}": G["R_alfa_agirlik"][:, i] for i, a in enumerate(isn.ALFALAR)}}
                 ).to_csv(TAB / "ileri_sinama_yillik.csv", index=False)
    # dönem bazında katkılar
    donem = []
    sinir = [1500, 1600, 1700, 1800, 1900, 2026]
    for a, b in zip(sinir[:-1], sinir[1:]):
        m = (Y >= a) & (Y < b)
        donem.append(dict(donem=f"{a}-{b - 1}", deprem_yili=int(y[m].sum()),
                          gozlenen_yillik=float(y[m].mean()),
                          **{f"ort_p_{k}": float(p[k][m].mean()) for k in p},
                          **{f"LL_{k}": float(ll[k][m].sum()) for k in p}))
    pd.DataFrame(donem).to_csv(TAB / "ileri_sinama_donemler.csv", index=False)
    # α öğrenmesi: her deprem sonrası
    al = pd.DataFrame([dict(sonraki_yil=int(Y[t + 1]), **{f"alfa_{a}": float(G["R_alfa_agirlik"][t + 1, i])
                                                         for i, a in enumerate(isn.ALFALAR)})
                       for t in oy if t + 1 < len(Y)])
    al.to_csv(TAB / "ileri_sinama_alfa.csv", index=False)
    sonuc["alfa_2025"] = {str(a): float(G["R_alfa_agirlik"][-1, i]) for i, a in enumerate(isn.ALFALAR)}
    sonuc["F_olaylari_marmara"] = _f_olaylari(sec)
    json.dump(sonuc, open(TAB / "ileri_sinama_sonuc.json", "w"), ensure_ascii=False, indent=1)
    print(json.dumps(sonuc, ensure_ascii=False, indent=1))
    print(k7.round(4).to_string())
    print(pd.DataFrame(donem).round(2).to_string())
    print(al.round(3).to_string())
    sekil(Y, y, p, G)


def _f_olaylari(sec):
    ev = pd.read_csv(OUT / "fay_olaylari.csv")
    m = ev["longitude"].between(26.0, 30.6) & ev["latitude"].between(40.2, 41.2)
    return ev[m].round(2).to_dict("records")


def sekil(Y, y, p, G):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    FIG.mkdir(parents=True, exist_ok=True)
    fig, ax = plt.subplots(2, 1, figsize=(10, 6.5), sharex=True, gridspec_kw=dict(height_ratios=[2, 1]))
    renk = {"P": "#6b7280", "R": "#c2410c", "F": "#1d4ed8"}
    ad = {"P": "Poisson (hafızasız)", "R": "Biriken gerilim (BPT)", "F": "Fay hafızası (PR #26/#29)"}
    for k in ("P", "R", "F"):
        ax[0].plot(Y, 100 * p[k], color=renk[k], lw=1.4, label=ad[k])
    for t in np.flatnonzero(y):
        ax[0].axvline(Y[t], color="#111827", lw=0.8, ls=":")
    ax[0].set_ylabel("o yıl büyük deprem olasılığı (%)")
    ax[0].legend(frameon=False, loc="upper left")
    ax[0].set_title("Her yıl başında, yalnız o güne kadarki depremlerle verilen olasılık (noktalı: gerçek depremler)")
    llP = isn.bern_ll(p["P"], y)
    for k in ("R", "F"):
        ax[1].plot(Y, np.cumsum(isn.bern_ll(p[k], y) - llP), color=renk[k], lw=1.4, label=f"{ad[k]} − Poisson")
    ax[1].axhline(0, color="#6b7280", lw=0.8)
    for v in (2.3, -2.3):
        ax[1].axhline(v, color="#9ca3af", lw=0.6, ls="--")
    ax[1].set_ylabel("birikmiş puan farkı")
    ax[1].legend(frameon=False, loc="lower left", fontsize=8)
    ax[1].set_xlabel("yıl")
    fig.tight_layout()
    fig.savefig(FIG / "ileri_sinama.png", dpi=150)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("komut", choices=["fay", "gercek", "yapay", "puanla"])
    ap.add_argument("--jobs", type=int, default=3)
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    {"fay": lambda: fay(a.jobs), "gercek": gercek, "yapay": lambda: yapay(a.jobs), "puanla": puanla}[a.komut]()


if __name__ == "__main__":
    main()
