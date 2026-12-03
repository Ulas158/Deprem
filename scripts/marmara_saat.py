"""H2: fay hafızası (PR #24 modeli) + Coulomb saat kayması, parça-yıl olasılıkları (1900-2027).

Ön kayıt: docs/onkayit_marmara_yillik.md (H2). Temel: fault_memory.py ile aynı tohum ve çekilişler.
Önce: scripts/marmara_yillik.py (runs/marmara_yillik/coulomb.npz)

Kullanım:
    python scripts/marmara_saat.py --no-tdfh     # birincil (sızıntısız temel)
    python scripts/marmara_saat.py               # ikincil (Diri Fay Haritası izli temel)
"""

from __future__ import annotations

import argparse
import logging
import pickle
import time
from pathlib import Path

import numpy as np
from scipy.special import logsumexp

from deprem import fault_memory as fm
from deprem import marmara_yillik as my

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "runs" / "marmara_yillik"
TDFH = Path("/mnt/project-files/TDFH_2026.geojson")
DSIGS = (1.0, 3.0, 10.0)


def shifts(st: fm.State, Y: float, ev_year, Ccum):
    """(G,S,K) birikmiş ΔCFF (MPa): son kırılmadan Y'ye kadar."""
    S = st.last.shape[1]
    iY = np.searchsorted(ev_year, Y, side="left")          # Y'den önceki olaylar
    il = np.searchsorted(ev_year, st.last, side="right")    # son kırılma dahil
    il = np.minimum(il, iY)
    sidx = np.arange(S)[None, :, None]
    return Ccum[iY][None, :, None] - Ccum[il, sidx]


def forecast(st: fm.State, Y: float, dC, H: float = 1.0):
    """Temel ve saat kaymalı (her Δσ) H yıllık kırılma olasılıkları; ağırlıklar temelinkiyle aynı."""
    G, S, K = st.mu.shape
    base = np.empty((G, S))
    sh = {d: np.empty((G, S)) for d in DSIGS}
    pois = np.empty((G, S))
    m_gs = np.empty((G, S))
    for g in range(G):
        a = st.alpha[g]
        mu = st.mu[g]
        t = np.maximum(Y - st.last[g], 1e-3)
        logS = fm.bpt_logS(t, mu, a)
        h = -np.expm1(fm.bpt_logS(t + H, mu, a) - logS)
        lw = st.ll[g] + logS
        lse = logsumexp(lw, axis=1, keepdims=True)
        m_gs[g] = lse[:, 0] - np.log(K)
        w = np.exp(lw - lse)
        base[g] = (w * h).sum(1)
        for d in DSIGS:
            te = np.maximum(t + dC[g] / d * mu, 0.01 * mu)
            hs = -np.expm1(fm.bpt_logS(te + H, mu, a) - fm.bpt_logS(te, mu, a))
            sh[d][g] = (w * hs).sum(1)
        pois[g] = (-np.expm1(-H / mu)).mean(1)
    lg = st.logprior_g + fm.TAU * m_gs.sum(1)
    wg = np.exp(lg - logsumexp(lg))
    out = {"pR": wg @ base, "pP": wg @ pois}
    for d in DSIGS:
        out[f"pC{int(d)}"] = wg @ sh[d]
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--no-tdfh", action="store_true")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--olay-duzeltme", action="store_true",
                    help="ikincil, ön kayıt sonrası: örneklenen kırık olay terimini μ ile çarp (Poisson'a göre "
                         "normalize); kırılan ve kırılmayan örnekler hafızasız durumda eşit ağırlık alır")
    ap.add_argument("--iz-kaynak", action="store_true",
                    help="Coulomb kaynaklarında Diri Fay Haritası iz geometrisi (ikincil)")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    log = logging.getLogger("saat")
    rng = np.random.default_rng(args.seed)
    gem_path = ROOT / "data" / "raw" / "gem" / "gem_active_faults_harmonized.geojson"
    sec = fm.build_sections(gem_path)
    ev = fm.load_events(ROOT)
    tdfh = fm.tdfh_ruptures(TDFH, sec, ev) if TDFH.exists() and not args.no_tdfh else {}
    name = ("saat_tdfhsiz" if args.no_tdfh else "saat_tdfh") + ("_izkaynak" if args.iz_kaynak else "") \
        + ("_duzeltme" if args.olay_duzeltme else "")
    if args.olay_duzeltme:
        def apply_event(st, year, rupt_k):
            a = st.alpha[:, None]
            for k, ss in enumerate(rupt_k):
                if len(ss) == 0:
                    continue
                dt = year - st.last[:, ss, k]
                mu = st.mu[:, ss, k]
                st.ll[:, ss, k] += fm.bpt_logpdf(np.maximum(dt, 0.05), mu, a) + np.log(mu)
                st.last[:, ss, k] = year
        fm.apply_event = apply_event
    t0 = time.time()
    rupt = fm.sample_ruptures(sec, ev, tdfh, fm.K_DRAWS, rng)
    st = fm.init_state(sec, fm.K_DRAWS, rng)

    Z = np.load(OUT / ("coulomb.npz" if args.iz_kaynak else "coulomb_dikdortgen.npz"))
    o = np.argsort(Z["year"], kind="stable")
    ev_year = Z["year"][o]
    Ccum = np.vstack([np.zeros(Z["sec"].shape[1]), np.cumsum(Z["sec"][o], axis=0)])

    years = np.arange(1900, 2028)
    keys = ["pR", "pP"] + [f"pC{int(d)}" for d in DSIGS]
    res = {k: np.empty((len(years), len(sec.df))) for k in keys}
    order = list(ev.index)
    pos = 0
    for yi, Y in enumerate(years):
        # 2027 tahmini: 2026 sonuna kadarki olaylar (1 Aralık 2026'ya kadar bilinen)
        while pos < len(order) and ev.at[order[pos], "year"] < Y:
            i = order[pos]
            fm.apply_event(st, float(ev.at[i, "year"]), rupt[ev.index.get_loc(i)])
            pos += 1
        dC = shifts(st, float(Y), ev_year, Ccum)
        r = forecast(st, float(Y), dC)
        for k in keys:
            res[k][yi] = r[k]
        if Y % 20 == 0:
            log.info("%d: pR=%.4f pC3=%.4f pP=%.4f", Y, r["pR"].mean(), r["pC3"].mean(), r["pP"].mean())
    out = {"years": years, **res}
    # 2027 başından 10 ve 30 yıllık olasılıklar
    dC = shifts(st, 2027.0, ev_year, Ccum)
    for H in (10.0, 30.0):
        r = forecast(st, 2027.0, dC, H)
        for k in keys:
            out[f"{k}_{int(H)}y"] = r[k]
    out["last_q"] = np.quantile(st.last, [0.1, 0.5, 0.9], axis=(0, 2))
    out["dC_2027_med"] = np.median(dC, axis=(0, 2))
    np.savez_compressed(OUT / f"{name}.npz", **out)
    sec.df.to_csv(OUT / "sections.csv", index=False)
    with open(OUT / "sections_coords.pkl", "wb") as f:
        pickle.dump(sec.coords, f)
    log.info("bitti: %s (%.0f sn)", name, time.time() - t0)


if __name__ == "__main__":
    main()
