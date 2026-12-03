"""Marmara yıllık olasılık modeli: Coulomb ΔCFF, hız-durum kazancı ve ETAS hücre beklentileri.

Ön kayıt: docs/onkayit_marmara_yillik.md

Kullanım:
    python scripts/fetch_catalogs.py
    python scripts/marmara_yillik.py            # ~10-20 dk
    python scripts/marmara_saat.py              # H2 (fay hafızası + saat kayması)
    python scripts/marmara_yillik_puan.py       # sınama tabloları ve rapor

Çıktı: runs/marmara_yillik/{coulomb.npz, etas.npz, rs.npz, cells.csv, sources.csv}
"""

from __future__ import annotations

import logging
import pickle
import time
from pathlib import Path

import numpy as np
import pandas as pd

from deprem import fault_memory as fm
from deprem import marmara_yillik as my
from deprem.forecast.etas import ETAS, _xy_km

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "runs" / "marmara_yillik"
GEM = ROOT / "data" / "raw" / "gem" / "gem_active_faults_harmonized.geojson"
TDFH = Path("/mnt/project-files/TDFH_2026.geojson")
MAGS = (5.0, 5.5, 6.0, 6.5, 7.0)
YEARS = np.arange(1975, 2026)
RS_GRID = [(a, t) for a in (0.01, 0.04, 0.1) for t in (0.001, 0.01)]


def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    log = logging.getLogger("marmara")
    OUT.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    sec = fm.build_sections(GEM)
    mech = my.section_mechanisms(sec, GEM)
    cells = my.make_cells(my.BOX_TEST)
    cells.to_csv(OUT / "cells.csv", index=False)
    C = len(cells)

    # ---------------------------------------------------------------- Coulomb
    cpath = OUT / "coulomb.npz"
    if cpath.exists():
        Z = np.load(cpath)
        d_cells, d_sec, ev_year = Z["cells"], Z["sec"], Z["year"]
        log.info("Coulomb önbellekten")
    else:
        src = my.build_sources(ROOT, sec, mech, GEM, TDFH if TDFH.exists() else None)
        src.meta.to_csv(OUT / "sources.csv", index=False)
        rx_c = my.cell_receivers(cells, mech)
        rx_s = mech[["lat", "lon", "strike", "dip", "rake"]]
        rx = pd.concat([rx_c, rx_s], ignore_index=True)
        d = my.event_dcff(src, rx)
        d_cells, d_sec = d[:, :C], d[:, C:]
        ev_year = src.meta["year"].to_numpy()
        np.savez_compressed(cpath, cells=d_cells, sec=d_sec, year=ev_year)
        d2 = my.event_dcff(src, rx, simple=True)
        np.savez_compressed(OUT / "coulomb_dikdortgen.npz", cells=d2[:, :C], sec=d2[:, C:], year=ev_year)
        with open(OUT / "sources_rects.pkl", "wb") as f:
            pickle.dump(src, f)
        log.info("Coulomb: %d olay × %d alıcı (%.0f sn)", d.shape[0], d.shape[1], time.time() - t0)

    # ---------------------------------------------------------------- hız-durum
    yrs_all = np.r_[YEARS, 2026, 2027]
    rs = {"G": my.rs_gain(d_cells, ev_year, yrs_all),
          "G_dikdortgen": my.rs_gain(np.load(OUT / "coulomb_dikdortgen.npz")["cells"], ev_year, yrs_all)}
    for a, t in RS_GRID:
        rs[f"G_{a}_{t}"] = my.rs_gain(d_cells, ev_year, yrs_all, a, t)
    np.savez_compressed(OUT / "rs.npz", years=yrs_all, **rs)
    log.info("hız-durum kazancı: ortalama %.3f, %%5-%%95 %.3f-%.3f", rs["G"].mean(),
             *np.quantile(rs["G"], [0.05, 0.95]))

    # ---------------------------------------------------------------- ETAS
    cat = my.load_catalog(ROOT)
    fitcat = cat[my.box_mask(cat["latitude"], cat["longitude"], my.BOX_FIT)
                 & (cat["mag"] >= my.ETAS_M0)].reset_index(drop=True)
    log.info("ETAS kataloğu: %d olay M≥%.1f", len(fitcat), my.ETAS_M0)
    lat, lon, own, area = my.sub_points(cells)
    px, py = _xy_km(lat, lon)
    pts = np.column_stack([px, py])
    start = pd.Timestamp(my.ETAS_START, tz="UTC")
    res = {m: {"bg": [], "tr": []} for m in MAGS}
    fits = []
    model = None
    windows = [(int(Y), pd.Timestamp(f"{Y}-01-01", tz="UTC"), pd.Timestamp(f"{Y + 1}-01-01", tz="UTC"))
               for Y in YEARS]
    # 2027 tahmini: 1 Aralık 2026'ya kadarki bilgi
    windows.append((2027, pd.Timestamp("2027-01-01", tz="UTC"), pd.Timestamp("2028-01-01", tz="UTC")))
    for Y, a_t, b_t in windows:
        info_end = a_t if Y < 2027 else pd.Timestamp("2026-12-01", tz="UTC")
        if model is None or (Y - 1975) % 5 == 0 or Y == 2027:
            model = ETAS(m0=my.ETAS_M0).fit(fitcat, start, info_end)
            fits.append({"year": Y, "b": model.b, "n": model.fit_info["branching_ratio_truncated"],
                         **{k: float(v) for k, v in model.params.items()}})
            log.info("%d ETAS: b=%.2f n=%.2f mu=%.3f", Y, model.b, fits[-1]["n"], model.params["mu"])
        known = fitcat[fitcat["time"] < info_end]
        a_day = (a_t - model.origin).total_seconds() / 86400
        b_day = (b_t - model.origin).total_seconds() / 86400
        ex = my.etas_expect(model, known, a_day, b_day, pts, area, own, C, model.origin, MAGS)
        for m in MAGS:
            res[m]["bg"].append(ex[m][0])
            res[m]["tr"].append(ex[m][1])
        # uzun dönem durağan ortalama (Poisson referansı): arka plan / (1 − n)
    out = {"years": np.array([w[0] for w in windows])}
    for m in MAGS:
        out[f"bg_{m}"] = np.array(res[m]["bg"])
        out[f"tr_{m}"] = np.array(res[m]["tr"])
    fits = pd.DataFrame(fits)
    fits.to_csv(OUT / "etas_fits.csv", index=False)
    np.savez_compressed(OUT / "etas.npz", **out)
    log.info("bitti (%.0f sn)", time.time() - t0)


if __name__ == "__main__":
    main()
