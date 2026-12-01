"""Marmara yıllık olasılık modeli: ETAS + yenilenme (fay hafızası) + Coulomb gerilme aktarımı.

Ön kayıt: ``docs/onkayit_marmara_yillik.md`` (sonuçlardan önce donduruldu).

Mekanik kırılma bileşeni iki fiziksel yolla girer:

* **Hız-durum sürtünmesi (Dieterich 1994):** gerilme adımları arka plan deprem hızını geçici olarak
  değiştirir. Normalize durum değişkeni g (= γ τ̇): adımda g ← g·exp(−ΔCFF/Aσ), aralarda
  g(t) = 1 + (g₀ − 1)·exp(−t/t_a), t_a = Aσ/τ̇; hız oranı R/r = 1/g.
* **Saat kayması (Parsons 2004):** son kırılmadan sonra biriken ΔCFF, yenilenme saatini
  Δt = ΔCFF/Δσ × μ kadar ileri (artış) ya da geri (azalış) alır.

ΔCFF, ``faults/coulomb.py``'deki üçgen dislokasyon (cutde) çözümüyle olay olay hesaplanır.
"""

from __future__ import annotations

import logging
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import fault_memory as fm
from .faults import coulomb as cb
from .faults import gem
from .faults.moment import mw_to_m0
from .region import Region, TURKEY

log = logging.getLogger(__name__)

# ------------------------------------------------------------------ dondurulmuş ayarlar
BOX_TEST = Region("Geniş Marmara (sınama)", 39.5, 41.5, 25.5, 31.0, 40.0)
BOX_CORE = Region("Çekirdek Marmara", 40.0, 41.3, 26.0, 30.5, 40.0)
BOX_IST = Region("İstanbul açıkları", 40.6, 41.2, 27.9, 29.4, 40.0)
BOX_FIT = Region("ETAS uyum bölgesi", 38.5, 42.5, 24.0, 32.5, 40.0)
# Türkiye kutusu + ~300 km (Coulomb kaynakları ve onların fay mekanizmaları)
BOX_SRC = Region("Kaynak bölgesi", TURKEY.min_lat - 2.7, TURKEY.max_lat + 2.7,
                 TURKEY.min_lon - 3.6, TURKEY.max_lon + 3.6, 40.0)
CELL = 0.1
SUB = 4                 # ETAS integrali için hücre başına SUB × SUB alt nokta
M_SRC = 6.0
CLIP_MPA = 1.0
MU_EFF = 0.4
DEPTH_RX = 10.0
A_SIGMA = 0.04          # MPa
TAU_DOT = 0.01          # MPa/yıl
DSIG = 3.0              # MPa, saat kayması için karakteristik gerilme düşümü
ETAS_M0 = 4.5
ETAS_START = "1964-01-01"
M_TEST = 5.0
MAX_DEPTH = 40.0


def box_mask(lat, lon, box: Region) -> np.ndarray:
    lat, lon = np.asarray(lat), np.asarray(lon)
    return (lat >= box.min_lat) & (lat <= box.max_lat) & (lon >= box.min_lon) & (lon <= box.max_lon)


def make_cells(box: Region = BOX_TEST) -> pd.DataFrame:
    lats = np.arange(box.min_lat + CELL / 2, box.max_lat, CELL)
    lons = np.arange(box.min_lon + CELL / 2, box.max_lon, CELL)
    LA, LO = np.meshgrid(lats, lons, indexing="ij")
    return pd.DataFrame({"lat": LA.ravel().round(4), "lon": LO.ravel().round(4)})


def cell_index(lat, lon, cells: pd.DataFrame) -> np.ndarray:
    """Noktanın düştüğü hücre (yoksa −1)."""
    key = {(round(a, 4), round(b, 4)): i for i, (a, b) in enumerate(zip(cells["lat"], cells["lon"]))}
    out = []
    for a, b in zip(np.asarray(lat), np.asarray(lon)):
        ca = np.floor((a - BOX_TEST.min_lat) / CELL) * CELL + BOX_TEST.min_lat + CELL / 2
        co = np.floor((b - BOX_TEST.min_lon) / CELL) * CELL + BOX_TEST.min_lon + CELL / 2
        out.append(key.get((round(ca, 4), round(co, 4)), -1))
    return np.array(out, int)


# ------------------------------------------------------------------ katalog
def load_catalog(root: Path) -> pd.DataFrame:
    c = pd.read_csv(Path(root) / "data" / "processed" / "turkey_catalog.csv.gz")
    c["time"] = pd.to_datetime(c["time"], utc=True, format="ISO8601")
    c["mag"] = c["mw_best"].fillna(c["mag"])
    c = c[c["depth_km"].fillna(10) <= MAX_DEPTH].copy()
    c["year"] = c["time"].dt.year + (c["time"].dt.dayofyear - 0.5) / 365.25
    return c.sort_values("time").reset_index(drop=True)


# ------------------------------------------------------------------ Coulomb kaynakları
def _bearing(lon0, lat0, lon1, lat1):
    dx = (lon1 - lon0) * np.cos(np.radians((lat0 + lat1) / 2))
    dy = lat1 - lat0
    return (np.degrees(np.arctan2(dx, dy)) + 360) % 360


def section_mechanisms(sec: fm.Sections, gem_path: Path) -> pd.DataFrame:
    """Parça başına doğrultu (uç noktalardan), eğim, rake, sismojenik derinlikler."""
    f = gem.load_faults(gem_path, TURKEY)
    f = f[(f["slip_rate_mm_yr"] >= fm.MIN_SLIP) & (f["length_km"] >= fm.MIN_LEN)].reset_index(drop=True)
    df = sec.df
    out = pd.DataFrame({
        "lat": df["mid_lat"], "lon": df["mid_lon"],
        "strike": _bearing(df["lon0"], df["lat0"], df["lon1"], df["lat1"]),
        "dip": f.loc[df["seg"], "dip"].to_numpy(),
        "rake": f.loc[df["seg"], "rake"].fillna(180.0).to_numpy(),
        "up": f.loc[df["seg"], "upper_depth_km"].to_numpy(),
        "low": f.loc[df["seg"], "lower_depth_km"].to_numpy(),
    })
    out["low"] = np.where(out["low"] <= out["up"] + 3, out["up"] + 12, out["low"])
    return out


def trace_sources(parts: np.ndarray, sec: fm.Sections, mech: pd.DataFrame, mw: float) -> pd.DataFrame:
    """Diri Fay Haritası izleriyle eşleşen parçalar boyunca dikdörtgen kaynak dizisi."""
    df = sec.df
    rows = []
    for s in parts:
        r = df.loc[s]
        L = fm.xy(r["lat1"], r["lon1"])
        L0 = fm.xy(r["lat0"], r["lon0"])
        Lkm = float(np.hypot(L[0] - L0[0], L[1] - L0[1]))
        if Lkm < 1:
            continue
        dip = float(mech.at[s, "dip"])
        W = (mech.at[s, "low"] - mech.at[s, "up"]) / max(np.sin(np.radians(dip)), 0.2)
        zc = (mech.at[s, "up"] + mech.at[s, "low"]) / 2
        xyz = cb.to_local_m((r["lat0"] + r["lat1"]) / 2, (r["lon0"] + r["lon1"]) / 2, zc)[0]
        rows.append({"x_m": xyz[0], "y_m": xyz[1], "z_m": xyz[2], "strike": mech.at[s, "strike"],
                     "dip": dip, "rake": mech.at[s, "rake"], "L_m": Lkm * 1e3, "W_m": W * 1e3})
    src = pd.DataFrame(rows)
    if src.empty:
        return src
    src["slip_m"] = mw_to_m0(mw) / (cb.MU_SHEAR * (src["L_m"] * src["W_m"]).sum())
    return src


@dataclass
class Sources:
    meta: pd.DataFrame          # olay: time, year, mw, latitude, longitude, geometri türü
    rects: list                 # olay başına kaynak dikdörtgenleri tablosu
    rects_simple: list          # aynı olaylar, yalnız merkez üssüne ortalanmış tek dikdörtgen


def build_sources(root: Path, sec: fm.Sections, mech: pd.DataFrame, gem_path: Path,
                  tdfh_path: Path | None) -> Sources:
    cat = load_catalog(root)
    big = cat[(cat["mag"] >= M_SRC) & (cat["time"].dt.year >= 1900) & box_mask(
        cat["latitude"], cat["longitude"], BOX_SRC)].copy().reset_index(drop=True)
    big["mw_best"] = big["mag"]
    faults = gem.load_faults(gem_path, BOX_SRC)
    simple = cb.build_sources(big, faults, mw_col="mw_best", min_mw=M_SRC, max_dist_km=30.0)
    # Diri Fay Haritası izleri (M≥6,5; depremden sonra bilinen kırık yeri)
    cover = {}
    if tdfh_path is not None and Path(tdfh_path).exists():
        ev = fm.load_events(root)
        cov = fm.tdfh_ruptures(tdfh_path, sec, ev)
        for i, parts in cov.items():
            t = ev.at[i, "time"]
            if pd.isna(t):
                continue
            d = (big["time"] - pd.Timestamp(t)).abs()
            j = int(d.idxmin())
            if d[j] <= pd.Timedelta(days=1):
                cover[j] = parts
    rects, kind = [], []
    simple_list = [simple.iloc[[j]].reset_index(drop=True) for j in range(len(big))]
    for j in range(len(big)):
        src = None
        if j in cover:
            src = trace_sources(cover[j], sec, mech, float(big.at[j, "mag"]))
        if src is not None and len(src):
            kind.append("iz")
        else:
            src = simple.iloc[[j]].reset_index(drop=True)
            kind.append("dikdörtgen")
        rects.append(src)
    meta = big[["time", "year", "mag", "latitude", "longitude", "depth_km"]].copy()
    meta["geometri"] = kind
    log.info("Coulomb kaynakları: %d olay (%d iz geometrili)", len(meta), kind.count("iz"))
    return Sources(meta, rects, simple_list)


def event_dcff(src: Sources, rx: pd.DataFrame, simple: bool = False) -> np.ndarray:
    """(olay, alıcı) ΔCFF, MPa, ±CLIP_MPA kırpılmış. rx: lat, lon, strike, dip, rake."""
    obs = cb.to_local_m(rx["lat"], rx["lon"], np.full(len(rx), DEPTH_RX))
    rects = src.rects_simple if simple else src.rects
    out = np.zeros((len(rects), len(rx)))
    for e, r in enumerate(rects):
        st = cb.stress_from_sources(obs, r)
        d, _, _ = cb.coulomb_on_receivers(st, rx["strike"].to_numpy(), rx["dip"].to_numpy(),
                                          rx["rake"].to_numpy(), MU_EFF)
        out[e] = np.clip(np.nan_to_num(d / 1e6), -CLIP_MPA, CLIP_MPA)
    return out


def cell_receivers(cells: pd.DataFrame, mech: pd.DataFrame) -> pd.DataFrame:
    """Hücre merkezleri, en yakın fay parçasının mekanizmasıyla."""
    px, py = fm.xy(mech["lat"].to_numpy(), mech["lon"].to_numpy())
    cx, cy = fm.xy(cells["lat"].to_numpy(), cells["lon"].to_numpy())
    _, j = cKDTree(np.column_stack([px, py])).query(np.column_stack([cx, cy]))
    return pd.DataFrame({"lat": cells["lat"], "lon": cells["lon"], "strike": mech["strike"].to_numpy()[j],
                         "dip": mech["dip"].to_numpy()[j], "rake": mech["rake"].to_numpy()[j]})


# ------------------------------------------------------------------ hız-durum kazancı
def rs_gain(dcff: np.ndarray, ev_year: np.ndarray, years: np.ndarray,
            a_sigma: float = A_SIGMA, tau_dot: float = TAU_DOT, n_sub: int = 12) -> np.ndarray:
    """(yıl, hücre) yıllık ortalama R/r. Y yılı için yalnız Y'den önceki adımlar kullanılır."""
    ta = a_sigma / tau_dot
    order = np.argsort(ev_year)
    ev_year, dcff = ev_year[order], dcff[order]
    C = dcff.shape[1]
    g = np.ones(C)
    t = float(min(ev_year.min(), years[0])) if len(ev_year) else float(years[0])
    out = np.empty((len(years), C))
    e = 0
    frac = (np.arange(n_sub) + 0.5) / n_sub
    for yi, Y in enumerate(years):
        while e < len(ev_year) and ev_year[e] < Y:
            g = 1 + (g - 1) * np.exp(-(ev_year[e] - t) / ta)
            g = g * np.exp(-dcff[e] / a_sigma)
            t = ev_year[e]
            e += 1
        g0 = 1 + (g - 1) * np.exp(-(Y - t) / ta)
        gs = 1 + (g0[None, :] - 1) * np.exp(-frac[:, None] / ta)
        out[yi] = (1.0 / gs).mean(0)
    return out


# ------------------------------------------------------------------ ETAS hücre beklentileri
def sub_points(cells: pd.DataFrame):
    """Hücre başına SUB×SUB alt nokta (lat, lon), sahibi hücre ve alanı (km²)."""
    off = (np.arange(SUB) + 0.5) / SUB * CELL - CELL / 2
    dla, dlo = np.meshgrid(off, off, indexing="ij")
    lat = (cells["lat"].to_numpy()[:, None] + dla.ravel()[None, :]).ravel()
    lon = (cells["lon"].to_numpy()[:, None] + dlo.ravel()[None, :]).ravel()
    own = np.repeat(np.arange(len(cells)), SUB * SUB)
    area = (CELL / SUB * 111.195) ** 2 * np.cos(np.radians(lat))
    return lat, lon, own, area


def etas_expect(model, cat_m0: pd.DataFrame, a_day: float, b_day: float, pts_xy, area, own, C,
                origin: pd.Timestamp, mags=(M_TEST,)):
    """[a, b) gün aralığında hücre başına beklenen sayı: arka plan ve tetiklenen ayrı (M≥mags)."""
    from .forecast.etas import _omori_integral

    P = model.params
    u = model._u(pts_xy[:, 0], pts_xy[:, 1])
    bg = P["mu"] * u * (b_day - a_day) * area
    tr = np.zeros(len(area))
    tev = ((cat_m0["time"] - origin).dt.total_seconds() / 86400).to_numpy()
    from .forecast.etas import _xy_km
    ex, ey = _xy_km(cat_m0["latitude"], cat_m0["longitude"])
    past = np.flatnonzero((tev < a_day) & (a_day - tev <= model.dt_max_days))
    for j in past:
        mj = cat_m0["mag"].iat[j] - model.m0
        kap = P["K"] * np.exp(P["alpha"] * mj)
        om = _omori_integral(min(b_day - tev[j], model.dt_max_days), P["c"], P["p"]) \
            - _omori_integral(a_day - tev[j], P["c"], P["p"])
        if om <= 0:
            continue
        sig = P["D"] ** 2 * np.exp(P["gamma"] * mj)
        r2 = (pts_xy[:, 0] - ex[j]) ** 2 + (pts_xy[:, 1] - ey[j]) ** 2
        tr += kap * om * (P["q"] - 1) / (np.pi * sig) * (1 + r2 / sig) ** (-P["q"]) * area
    out = {}
    for m in mags:
        sc = 10 ** (-model.b * (m - model.m0))
        out[m] = (np.bincount(own, bg, C) * sc, np.bincount(own, tr, C) * sc)
    return out
