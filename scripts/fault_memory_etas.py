"""ETAS referansı: parça başlama bölgelerinde M≥6,5 yıllık beklenen sayı (1920-2025).

Ön kayıt (docs/onkayit_fay_hafizasi.md, H2): ETAS M≥5,5 olaylarla 1900'den Y−1'e en çok olabilirlikle
eğitilir, 5 yılda bir yeniden eğitilir. Y yılı beklentisi 1 Ocak'taki bilgiyle: arka plan + bilinen
olayların doğrudan artçıları (analitik); Gutenberg-Richter ile M≥6,5'e ölçeklenir ve her parçanın
başlama bölgesine (en yakın parçası o olan, 20 km içindeki 2 km × 2 km noktalar) toplanır.

Çıktı: runs/fault_memory/etas.npz (years × parça)
"""

from __future__ import annotations

import logging
import pickle
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from deprem import fault_memory as fm
from deprem.forecast.etas import ETAS, _omori_integral

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "runs" / "fault_memory"
STEP = 2.0


def zone_points(coords):
    """Parçalara 20 km içindeki ızgara noktaları ve en yakın parça."""
    px, py, own = [], [], []
    for s, c in enumerate(coords):
        c = np.asarray(c)
        x, y = fm.xy(c[:, 1], c[:, 0])
        L = np.r_[0, np.cumsum(np.hypot(np.diff(x), np.diff(y)))]
        if L[-1] == 0:
            continue
        t = np.linspace(0, L[-1], max(2, int(L[-1] / 0.5) + 1))
        px.append(np.interp(t, L, x)), py.append(np.interp(t, L, y)), own.append(np.full(t.size, s))
    P = np.column_stack([np.concatenate(px), np.concatenate(py)])
    own = np.concatenate(own)
    lo, hi = P.min(0) - fm.SEED_KM, P.max(0) + fm.SEED_KM
    gx, gy = np.meshgrid(np.arange(lo[0], hi[0], STEP), np.arange(lo[1], hi[1], STEP))
    G = np.column_stack([gx.ravel(), gy.ravel()])
    d, j = cKDTree(P).query(G, distance_upper_bound=fm.SEED_KM)
    ok = np.isfinite(d)
    return G[ok], own[j[ok]]


def main():
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    log = logging.getLogger("etas")
    coords = pickle.load(open(OUT / "sections_coords.pkl", "rb"))
    S = len(coords)
    pts, owner = zone_points(coords)
    log.info("başlama bölgesi noktaları: %d", len(pts))
    cat = pd.read_csv(ROOT / "data" / "processed" / "turkey_catalog.csv.gz")
    cat["time"] = pd.to_datetime(cat["time"], utc=True, format="ISO8601")
    cat["mag"] = cat["mw_best"].fillna(cat["mag"])
    cat = cat[(cat["time"].dt.year >= 1900) & (cat["depth_km"].fillna(10) <= 70) & (cat["mag"] >= 5.5)]
    cat = cat.sort_values("time").reset_index(drop=True)
    ex, ey = fm.xy(cat["latitude"].to_numpy(), cat["longitude"].to_numpy())
    years = np.arange(1920, 2026)
    lam = np.zeros((len(years), S))
    t1900 = pd.Timestamp("1900-01-01", tz="UTC")
    tev = ((cat["time"] - t1900).dt.total_seconds() / 86400).to_numpy()
    model, u = None, None
    info = []
    for yi, Y in enumerate(years):
        start = pd.Timestamp(f"{Y}-01-01", tz="UTC")
        if model is None or (Y - 1920) % 5 == 0:
            model = ETAS(m0=5.5, aux_years=0).fit(cat, t1900, start)
            P = model.params
            # arka plan yoğunluğu (olay/gün/km², integrali 1) noktalarda; ETAS kendi koordinatıyla aynı
            u = model._u(pts[:, 0], pts[:, 1])
            info.append({"year": int(Y), "b": model.b, **{k: float(v) for k, v in P.items()},
                         "n": model.fit_info["branching_ratio_truncated"]})
            log.info("%d ETAS: b=%.2f n=%.2f mu=%.4f", Y, model.b, info[-1]["n"], P["mu"])
        a = (start - t1900).days
        b = a + 365.25
        rate = P["mu"] * u * 365.25
        past = np.flatnonzero((tev < a) & (a - tev <= model.dt_max_days))
        for j in past:
            mj = cat.at[j, "mag"] - model.m0
            kap = P["K"] * np.exp(P["alpha"] * mj)
            om = _omori_integral(min(b - tev[j], model.dt_max_days), P["c"], P["p"]) \
                - _omori_integral(a - tev[j], P["c"], P["p"])
            sig = P["D"] ** 2 * np.exp(P["gamma"] * mj)
            r2 = (pts[:, 0] - ex[j]) ** 2 + (pts[:, 1] - ey[j]) ** 2
            rate += kap * om * (P["q"] - 1) / (np.pi * sig) * (1 + r2 / sig) ** (-P["q"])
        rate *= STEP ** 2 * 10 ** (-model.b * (fm.M_TARGET - model.m0))
        lam[yi] = np.bincount(owner, weights=rate, minlength=S)
    np.savez_compressed(OUT / "etas.npz", years=years, lam=lam)
    pd.DataFrame(info).to_csv(OUT / "etas_fits.csv", index=False)
    log.info("bitti")


if __name__ == "__main__":
    main()
