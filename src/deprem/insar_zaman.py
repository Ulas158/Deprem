"""Uydu radarı (InSAR, COMET LiCSAR) yer hareketi ve Marmara M≥4 deprem zamanları.

Ön kayıt: ``docs/onkayit_insar_zaman.md``. Girdi: ``scripts/insar_indir.py`` çıktısı
(``data/insar/<çerçeve>/bloklar.npz``). Her şey nedenseldir: t günündeki değer yalnız iki tarihi
de t − 1'den önce olan girişim görüntülerini kullanır.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass

import numpy as np
import pandas as pd

from . import gps_zaman as gz
from .geo import haversine_km

STEP = 3
SHORT = (60, 1)          # [t − 60, t − 1]
LONG = (1095, 61)        # [t − 1095, t − 61]
MIN_SHORT_N, MIN_SHORT_DT = 3, 24 / 365.25
MIN_LONG_N, MIN_LONG_SPAN = 20, 365
MIN_Z_REF = 60
R_KM = 30.0
MIN_BLOCKS = 5
MIN_IFG_FRAC = 0.30
MAX_IFG_STD = 25.0
EVER_FRAC = 0.20         # "çerçevede geçerli blok": görüntülerin ≥ %20'sinde değeri olan blok (sapma 1)

CAL = (pd.Timestamp("2017-01-01"), pd.Timestamp("2019-12-31"))
TEST = (pd.Timestamp("2020-01-01"), pd.Timestamp("2025-10-31"))


@dataclass
class Frame:
    name: str
    d: np.ndarray        # (n_ifg, n_pix) mm, düzeltilmiş
    t1: np.ndarray       # gün indeksi (gz.D0'dan)
    t2: np.ndarray
    lat: np.ndarray      # (n_pix,)
    lon: np.ndarray


def load_frame(path, name) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    z = np.load(path)
    D, pairs, lon, lat, hgt = z["d"].astype(float), z["pairs"], z["lon"], z["lat"], z["hgt"].astype(float)
    ny, nx = D.shape[1:]
    LON, LAT = np.meshgrid(lon[:nx], lat[:ny])
    D = D.reshape(len(D), -1)
    ever = np.isfinite(D).mean(axis=0) >= EVER_FRAC
    t1 = np.array([(pd.Timestamp(p[:8]) - gz.D0).days for p in pairs])
    t2 = np.array([(pd.Timestamp(p[9:]) - gz.D0).days for p in pairs])
    return D[:, ever], t1, t2, LAT.ravel()[ever], LON.ravel()[ever], hgt.ravel()[ever]


def correct(D: np.ndarray, lat, lon, hgt) -> tuple[np.ndarray, np.ndarray]:
    """Her görüntüden düzlem + yükseklik terimi; kalite eşikleri. Dönen: (düzeltilmiş D, tutulan)."""
    out = np.full_like(D, np.nan)
    keep = np.zeros(len(D), bool)
    h = np.nan_to_num(hgt, nan=np.nanmedian(hgt))
    A_all = np.column_stack([np.ones_like(lat), lon - lon.mean(), lat - lat.mean(), (h - h.mean()) / 1000])
    for i in range(len(D)):
        ok = np.isfinite(D[i])
        if ok.mean() < MIN_IFG_FRAC:
            continue
        A = A_all[ok]
        beta, *_ = np.linalg.lstsq(A, D[i, ok], rcond=None)
        r = D[i] - A_all @ beta
        s = 1.4826 * np.nanmedian(np.abs(r - np.nanmedian(r)))
        if s > MAX_IFG_STD:
            continue
        out[i] = r
        keep[i] = True
    return out, keep


def eval_days(lo: int, hi: int) -> np.ndarray:
    return np.arange(lo, hi + 1, STEP)


def window_velocity(fr: Frame, days: np.ndarray, back: int, fwd: int, pix=None):
    """Her t için [t − back, t − fwd] içinde tamamen kalan görüntülerden hız (mm/yıl), n, ΣΔt, kapsam."""
    d = fr.d if pix is None else fr.d[:, pix]
    dt = (fr.t2 - fr.t1) / 365.25
    ok = np.isfinite(d)
    x = np.where(ok, d, 0.0) * dt[:, None]
    w = ok * (dt[:, None] ** 2)
    c = ok.astype(float)
    sdt = ok * dt[:, None]
    o = np.argsort(fr.t2, kind="stable")
    t1s, t2s = fr.t1[o], fr.t2[o]
    P = [np.vstack([np.zeros((1, d.shape[1])), np.cumsum(a[o], axis=0)]) for a in (x, w, c, sdt)]
    V = np.full((len(days), d.shape[1]), np.nan)
    N = np.zeros_like(V)
    T = np.zeros_like(V)
    for k, t in enumerate(days):
        a, b = t - back, t - fwd
        ib = np.searchsorted(t2s, b, side="right")
        ia = np.searchsorted(t2s, a, side="left")
        sums = [p[ib] - p[ia] for p in P]
        bad = np.flatnonzero((t2s >= a) & (t2s <= b) & (t1s < a))
        for j in bad:
            jj = o[j]
            sums[0] -= x[jj]
            sums[1] -= w[jj]
            sums[2] -= c[jj]
            sums[3] -= sdt[jj]
        with np.errstate(all="ignore"):
            V[k] = sums[0] / sums[1] * 1.0
        N[k], T[k] = sums[2], sums[3]
    return V, N, T


def transient(fr: Frame, days: np.ndarray, pix=None) -> np.ndarray:
    vs, ns, ts = window_velocity(fr, days, *SHORT, pix=pix)
    vl, nl, _ = window_velocity(fr, days, *LONG, pix=pix)
    # uzun pencere kapsamı: içindeki en eski ve en yeni görüntü arası ≥ 365 gün
    span = np.zeros(len(days))
    for k, t in enumerate(days):
        m = (fr.t1 >= t - LONG[0]) & (fr.t2 <= t - LONG[1])
        span[k] = (fr.t2[m].max() - fr.t1[m].min()) if m.any() else 0
    vs[(ns < MIN_SHORT_N) | (ts < MIN_SHORT_DT)] = np.nan
    vl[(nl < MIN_LONG_N) | (span[:, None] < MIN_LONG_SPAN)] = np.nan
    return np.abs(vs - vl)


def causal_z_grid(v: np.ndarray) -> np.ndarray:
    """v: (n_t, n_pix) 3 günlük; referans [t − 1095, t − 61] → adım olarak [k − 365, k − 21]."""
    lo_s, hi_s = LONG[0] // STEP, -(-LONG[1] // STEP)   # 365, 21
    z = np.full_like(v, np.nan)
    for k in range(len(v)):
        a, b = max(k - lo_s, 0), k - hi_s + 1
        if b - a < MIN_Z_REF:
            continue
        W = v[a:b]
        cnt = np.isfinite(W).sum(axis=0)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            med = np.nanmedian(W, axis=0)
            mad = 1.4826 * np.nanmedian(np.abs(W - med), axis=0)
            zz = (v[k] - med) / np.where(mad > 0, mad, np.nan)
        zz[cnt < MIN_Z_REF] = np.nan
        z[k] = zz
    return z


def to_daily(days: np.ndarray, s: np.ndarray) -> np.ndarray:
    """3 günlük seriyi günlüğe: bir sonraki değerlendirmeye kadar aynı değer."""
    out = np.full(gz.NDAYS, np.nan)
    for k, t in enumerate(days):
        e = days[k + 1] if k + 1 < len(days) else t + STEP
        out[t:min(e, gz.NDAYS)] = s[k]
    return out


def g_series(fr: Frame, z: np.ndarray, days: np.ndarray, lat: float, lon: float) -> np.ndarray:
    sel = np.flatnonzero(haversine_km(lat, lon, fr.lat, fr.lon) <= R_KM)
    if sel.size < MIN_BLOCKS:
        return np.full(gz.NDAYS, np.nan)
    zz = z[:, sel]
    cnt = np.isfinite(zz).sum(axis=1)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        g = np.nanmean(zz, axis=1)
    g[cnt < MIN_BLOCKS] = np.nan
    return to_daily(days, g)


def combine(series: list[np.ndarray]) -> np.ndarray:
    S = np.vstack(series)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(S, axis=0)
