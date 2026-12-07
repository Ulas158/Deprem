"""Bölge panellerine GPS özelliklerini ekle (ay başı t0'a kadar bilinen istasyon özellikleri)."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
from deprem import iterasyon as it
from deprem.observations import gnss as g
from deprem.region import SUBREGIONS

OUT = Path("runs/gps"); OUT.mkdir(parents=True, exist_ok=True)
sta = pd.read_csv("data/raw/gnss/istasyon_aylik.csv.gz")
sta["t0"] = sta.t0.round(4)


def add_gps(p):
    pc = p.groupby("parca")[["lat", "lon"]].first()
    win_t0 = 2003 + p.pencere / 12.0
    p["t0"] = np.round(win_t0, 4)
    cols = ["gps_gerinim", "gps_hacim", "gps_kesme", "gps_ist", "gps_trz_max", "gps_tr_hiz"]
    res = []
    for t0 in sorted(p.t0.unique()):
        s = sta[sta.t0 == t0]
        if len(s) < 4:
            continue
        sr = g.strain_rate_at(pc.lat.to_numpy(), pc.lon.to_numpy(), s)
        px, py = g._xy(pc.lat, pc.lon); sx, sy = g._xy(s.lat, s.lon)
        trz = s.tr_z.to_numpy(); trm = np.hypot(s.tr_e, s.tr_n).to_numpy()
        zmax = np.full(len(pc), np.nan); tmag = np.full(len(pc), np.nan)
        for k in range(len(pc)):
            d = np.hypot(sx - px[k], sy - py[k]); sel = (d <= 75) & np.isfinite(trz)
            if sel.any():
                zmax[k] = np.log1p(np.nanmax(trz[sel])); tmag[k] = np.nanmedian(trm[sel])
        res.append(pd.DataFrame({"parca": pc.index, "t0": t0, "gps_gerinim": sr.strain_2inv.to_numpy(),
                                 "gps_hacim": sr.dilatation.to_numpy(), "gps_kesme": sr.max_shear.to_numpy(),
                                 "gps_ist": sr.n_sta.to_numpy(), "gps_trz_max": zmax, "gps_tr_hiz": tmag}))
    G = pd.concat(res)
    p = p.merge(G, on=["parca", "t0"], how="left")
    # gerinim hızının 12 ay önceye göre değişimi
    p = p.sort_values(["parca", "pencere"])
    p["gps_gerinim_degisim"] = p.groupby("parca").gps_gerinim.diff(12)
    return p.drop(columns="t0").reset_index(drop=True)


for reg in sys.argv[1:]:
    p, meta = it.build_panel(SUBREGIONS[reg], mc=3.1)
    p = add_gps(p)
    p.to_pickle(OUT / f"panel_{reg}.pkl")
    print(reg, meta, p.shape, "GPS kapsama (2012+):", round(p[p.yil >= 2012].gps_gerinim.notna().mean(), 2))
