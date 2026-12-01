"""Düzeltilmiş fay hafızası süzgeci: gerçek veri ve gerçeği bilinen yapay dünyalar.

Ön kayıt: docs/onkayit_fay_hafizasi_duzeltme.md

Kullanım:
    python scripts/fault_memory_fix.py gercek                 # gerçek veri, bütün sürümler
    python scripts/fault_memory_fix.py sentetik --worlds 12   # hafızasız + hafızalı dünyalar

Sürümler (yontem): eski (PR #24, hatalı), duzeltilmis (sabit başvuru hızı + ortak ağırlık),
onkayit_mu (ön kayıttaki ilk düzeltme: μ ölçeği + ortak ağırlık), sadece_ref, sadece_ortak.
Her biri haritasız ve haritalı (Diri Fay Haritası izleri) çalışır.
Çıktı: runs/fault_memory_fix/
"""

from __future__ import annotations

import argparse
import json
import logging
import pickle
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

from deprem import fault_memory as fm
from deprem import fault_memory_synth as fs

ROOT = Path(__file__).resolve().parents[1]
TDFH = Path("/mnt/project-files/TDFH_2026.geojson")
OUT = ROOT / "runs" / "fault_memory_fix"
GEM = ROOT / "data" / "raw" / "gem" / "gem_active_faults_harmonized.geojson"
# yöntem: (ortak ağırlık, olay terimi ölçeği)
METHODS = {"eski": (False, "none"), "duzeltilmis": (True, "ref"), "onkayit_mu": (True, "mu"),
           "sadece_ref": (False, "ref"), "sadece_ortak": (True, "none")}
YEARS = np.arange(1900, 2027)
log = logging.getLogger("fix")


def run_filter(sec, ev, rupt, method: str, seed: int, horizon: bool = False, diag_year: float | None = None):
    joint, norm = METHODS[method]
    rng = np.random.default_rng(seed)
    st = fm.init_state(sec, fm.K_DRAWS, rng)
    S = len(sec.df)
    pR = np.empty((len(YEARS), S), np.float32)
    pP = np.empty((len(YEARS), S), np.float32)
    wg = np.empty((len(YEARS), len(st.alpha)))
    order = np.argsort(ev["year"].to_numpy(), kind="stable")
    yrs = ev["year"].to_numpy()
    pos = 0
    diag = None
    for yi, Y in enumerate(YEARS):
        while pos < len(order) and yrs[order[pos]] < Y:
            i = order[pos]
            if method == "eski":
                fm.apply_event(st, float(yrs[i]), rupt[i])
            else:
                fm.apply_event_fixed(st, float(yrs[i]), rupt[i], rng, joint=joint, norm=norm)
            pos += 1
        r = fm.forecast_year(st, float(Y))
        pR[yi], pP[yi], wg[yi] = r["pR"], r["pP"], r["wg"]
        if diag_year is not None and Y == diag_year:
            diag = izmit_diag(sec, st, r["wg"], Y)
    out = {"pR": pR, "pP": pP, "wg": wg, "grid": np.array(st.grid),
           "ess": np.array(st.ess) if st.ess else np.empty((0, 2))}
    if horizon:
        p30, p30P, _ = fm.multi_year_prob(st, 2026.0, 30.0)
        out["p30"], out["p30P"] = p30, p30P
        out["last_q"] = np.quantile(st.last, [0.1, 0.5, 0.9], axis=(0, 2))
    if diag is not None:
        out["diag"] = diag
    return out


def izmit_diag(sec, st, wg, Y):
    """1999 İzmit kırığı üstündeki KAF parçalarında 1999'da kırıldı diyen örneklerin sayı ve ağırlık payı."""
    df = sec.df
    m = df["mid_lon"].between(29.5, 30.4) & df["mid_lat"].between(40.55, 40.85) & (df["v"] >= 10)
    g = int(np.argmax(wg))
    a = st.alpha[g]
    rows = []
    for s in np.flatnonzero(m.to_numpy()):
        t = np.maximum(Y - st.last[g, s], 1e-3)
        lw = st.ll[g, s] + fm.bpt_logS(t, st.mu[g, s], a)
        w = np.exp(lw - lw.max())
        w /= w.sum()
        hit = (st.last[g, s] >= 1999.0) & (st.last[g, s] < 2000.0)
        rows.append({"parca": int(s), "boylam": round(float(df.at[s, "mid_lon"]), 2),
                     "kiriliyor_orani": float(hit.mean()), "agirlik_payi": float(w[hit].sum())})
    return rows


# ------------------------------------------------------------------ puan (H1 biçimi)
def h1_gain(sec, pR, pP, tg) -> dict:
    """Ana şok hedefleriyle olay başına Bernoulli kazancı (1900-2025) ve yıl başına LL farkı."""
    frac = np.minimum(1.0, sec.df["len_km"].to_numpy() / sec.df["L_kar"].to_numpy())
    qR = pR[:-1].astype(float) * frac
    qP = pP[:-1].astype(float) * frac
    qRs = (1 - fm.FLOOR) * qR + fm.FLOOR * qP
    n = np.zeros_like(qR)
    for _, e in tg.iterrows():
        if 1900 <= e["Y"] <= 2025:
            n[int(e["Y"]) - 1900, int(e["sec"])] = 1
    hit = n > 0

    def ll(q):
        q = np.clip(q, 1e-12, 1 - 1e-12)
        return np.where(hit, np.log(q), np.log1p(-q))
    dl = (ll(qRs) - ll(qP)).sum(1)
    N = int(hit.sum())
    return {"ig": float(dl.sum() / max(N, 1)), "N": N, "dl_year": dl.tolist(), "n_year": hit.sum(1).tolist()}


# ------------------------------------------------------------------ sentetik
_SEC = None


def _sec():
    global _SEC
    if _SEC is None:
        _SEC = fm.build_sections(GEM)
    return _SEC


def synth_world(args):
    kind, seed, map_frac, methods = args
    t0 = time.time()
    sec = _sec()
    ev, tdfh, tg, oracle = fs.simulate(sec, kind, seed, map_frac)
    res = {"kind": kind, "seed": seed, "n_ev": len(ev), "n_tg": len(tg), "n_map": len(tdfh)}
    # kâhin: gerçek μ, gerçek son kırılma ve gerçek α ile (ulaşılabilecek üst sınır)
    res["kahin"] = h1_gain(sec, oracle["pR"], oracle["pP"], tg)
    for use_map in (False, True):
        rupt = fm.sample_ruptures(sec, ev, tdfh if use_map else {}, fm.K_DRAWS,
                                  np.random.default_rng(seed + 77))
        for m in methods:
            o = run_filter(sec, ev, rupt, m, seed + 99)
            g = h1_gain(sec, o["pR"], o["pP"], tg)
            gr = o["grid"]
            g["a_ort_2026"] = float(o["wg"][-1] @ gr[:, 0])
            g["e_ort_2026"] = float(o["wg"][-1] @ gr[:, 1])
            g["ess_ort"] = float(o["ess"][:, 1].mean()) if len(o["ess"]) else None
            res[f"{m}_{'harita' if use_map else 'haritasiz'}"] = g
    res["sure_sn"] = time.time() - t0
    out = OUT / "sentetik" / f"{kind}_{seed:02d}.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    json.dump(res, open(out, "w"))
    return kind, seed, {k: v["ig"] for k, v in res.items() if isinstance(v, dict)}, res["sure_sn"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mod", choices=["gercek", "sentetik"])
    ap.add_argument("--worlds", type=int, default=12)
    ap.add_argument("--first", type=int, default=1)
    ap.add_argument("--kinds", nargs="+", default=["poisson", "bpt"])
    ap.add_argument("--methods", nargs="+", default=["eski", "duzeltilmis"])
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--K", type=int, default=fm.K_DRAWS)
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    OUT.mkdir(parents=True, exist_ok=True)
    fm.K_DRAWS = args.K
    sec = fm.build_sections(GEM)
    ev_real = fm.load_events(ROOT)
    tdfh_real = fm.tdfh_ruptures(TDFH, sec, ev_real)
    n_inst = int(((ev_real["src"] == "aletsel") & (ev_real["mag"] >= fm.M_TARGET)).sum())
    map_frac = len(tdfh_real) / max(n_inst, 1)
    log.info("harita izi alan aletsel olay: %d / %d (M≥%.1f) -> oran %.3f", len(tdfh_real), n_inst,
             fm.M_TARGET, map_frac)

    if args.mod == "sentetik":
        jobs = [(k, s, map_frac, args.methods) for s in range(args.first, args.first + args.worlds)
                for k in args.kinds if not (OUT / "sentetik" / f"{k}_{s:02d}.json").exists()]
        with ProcessPoolExecutor(args.jobs) as ex:
            for kind, seed, igs, dur in ex.map(synth_world, jobs):
                log.info("%s %02d (%.0f sn): %s", kind, seed, dur,
                         " ".join(f"{k}={v:+.3f}" for k, v in igs.items()))
        return

    suffix = "" if args.K == 200 else f"_K{args.K}"
    for use_map in (False, True):
        rupt = fm.sample_ruptures(sec, ev_real, tdfh_real if use_map else {}, fm.K_DRAWS,
                                  np.random.default_rng(args.seed))
        for m in args.methods:
            t0 = time.time()
            o = run_filter(sec, ev_real, rupt, m, args.seed + 1, horizon=True, diag_year=2000)
            name = f"{m}_{'harita' if use_map else 'haritasiz'}{suffix}"
            np.savez_compressed(OUT / f"{name}.npz", years=YEARS, **{k: v for k, v in o.items() if k != "diag"})
            json.dump(o.get("diag"), open(OUT / f"{name}_izmit.json", "w"), indent=1)
            log.info("%s bitti (%.0f sn)", name, time.time() - t0)
    sec.df.to_csv(OUT / "sections.csv", index=False)
    ev_real.to_csv(OUT / "events.csv", index=False)
    with open(OUT / "sections_coords.pkl", "wb") as f:
        pickle.dump(sec.coords, f)
    json.dump({"map_frac": map_frac, "n_map": len(tdfh_real), "n_inst": n_inst},
              open(OUT / "harita_orani.json", "w"))


if __name__ == "__main__":
    main()
