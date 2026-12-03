"""Belirsiz hafızalı fay parçaları: yıllık olasılıkları üret (1900-2026).

Kullanım:
    python scripts/fault_memory.py                 # ana çalışma
    python scripts/fault_memory.py --placebo       # tarihleri karıştırılmış geçmiş (ikincil)

Çıktı: runs/fault_memory/<ad>.npz (yıl × parça olasılıkları), sections.csv, events.csv
Ön kayıt: docs/onkayit_fay_hafizasi.md
"""

from __future__ import annotations

import argparse
import logging
import pickle
import time
from pathlib import Path

import numpy as np

from deprem import fault_memory as fm

ROOT = Path(__file__).resolve().parents[1]
TDFH = Path("/mnt/project-files/TDFH_2026.geojson")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--placebo", action="store_true")
    ap.add_argument("--tdfh", type=Path, default=TDFH)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--no-tdfh", action="store_true",
                    help="Diri Fay Haritası kırık izlerini kullanma (sızıntı duyarlılık testi)")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    out = ROOT / "runs" / "fault_memory"
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(args.seed)

    sec = fm.build_sections(ROOT / "data" / "raw" / "gem" / "gem_active_faults_harmonized.geojson")
    ev = fm.load_events(ROOT)
    tdfh = fm.tdfh_ruptures(args.tdfh, sec, ev) if args.tdfh.exists() and not args.no_tdfh else {}
    name = "ana" if not args.no_tdfh else "tdfhsiz"
    if args.placebo:
        # plasebo: 1900 öncesi olayların yılları kendi aralarında karıştırılır (yer ve büyüklük aynı)
        name = "plasebo" if not args.no_tdfh else "plasebo_tdfhsiz"
        old = ev.index[ev["src"] == "tarihsel"]
        ev.loc[old, "year"] = rng.permutation(ev.loc[old, "year"].to_numpy())
        ev.loc[old, "thr"] = fm.M_TARGET
        ev = ev.sort_values("year")
        tdfh = {i: v for i, v in tdfh.items()}
    t0 = time.time()
    rupt = fm.sample_ruptures(sec, ev, tdfh, fm.K_DRAWS, rng)
    log_ = logging.getLogger("fault_memory")
    log_.info("kırık örnekleri: %.0f sn", time.time() - t0)
    st = fm.init_state(sec, fm.K_DRAWS, rng)

    years = np.arange(1900, 2027)
    res = {k: np.empty((len(years), len(sec.df))) for k in ("pR", "pR0", "pP", "pP0")}
    wg = np.empty((len(years), len(st.alpha)))
    order = list(ev.index)
    pos = 0
    for yi, Y in enumerate(years):
        while pos < len(order) and ev.at[order[pos], "year"] < Y:
            i = order[pos]
            fm.apply_event(st, float(ev.at[i, "year"]), rupt[ev.index.get_loc(i)])
            pos += 1
        r = fm.forecast_year(st, float(Y))
        for k in res:
            res[k][yi] = r[k]
        wg[yi] = r["wg"]
        if Y % 10 == 0:
            log_.info("%d: ortalama p_R=%.4f p_P=%.4f", Y, r["pR"].mean(), r["pP"].mean())
    np.savez_compressed(out / f"{name}.npz", years=years, wg=wg,
                        grid=np.array(st.grid), **res)
    if not args.placebo and not args.no_tdfh:
        # 2026 başından 30 yıllık olasılıklar (Marmara tutarlılık kontrolü)
        p30, p30P, _ = fm.multi_year_prob(st, 2026.0, 30.0)
        np.savez_compressed(out / "ufuk_30y.npz", p30=p30, p30P=p30P)
        with open(out / "state_2026.pkl", "wb") as f:
            pickle.dump({"last_q": np.quantile(st.last, [0.1, 0.5, 0.9], axis=(0, 2))}, f)
        sec.df.to_csv(out / "sections.csv", index=False)
        ev.to_csv(out / "events.csv", index=False)
        with open(out / "sections_coords.pkl", "wb") as f:
            pickle.dump(sec.coords, f)
    log_.info("bitti: %s (%.0f sn)", name, time.time() - t0)


if __name__ == "__main__":
    main()
