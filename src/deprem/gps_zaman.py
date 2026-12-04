"""GPS sinyalleri Marmara'da M≥4 depremlerin zamanı hakkında bilgi taşıyor mu?

Ön kayıt: ``docs/onkayit_gps_zaman.md`` (sonuçlardan önce donduruldu).
Rapor: ``reports/gps_zaman.md``. Çalıştırma: ``scripts/gps_zaman.py``.

İki sinyal:

* **S1 (yavaş kayma / geçici hareket):** istasyonların uzun dönem hareketinden sapmasının son 60
  gündeki hızı; nedensel z-puanı; depreme 75 km içindeki istasyonların ortalaması.
* **S2 (kayma açığı değişimi):** Marmara fay parçalarının iki yanındaki istasyonların faya paralel
  geçici hızlarının farkı; |z|.

Her şey nedenseldir: t günündeki değer yalnız t − 1'e kadarki konumlardan hesaplanır.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from .geo import haversine_km

D0 = pd.Timestamp("2005-01-01")
D_END = pd.Timestamp("2026-11-30")
NDAYS = (D_END - D0).days + 1

# ön kayıt sabitleri
MAX_SIG_MM = 5.0
REFIT_DAYS = 30
FIT_WIN = 1461          # 4 yıl
MIN_SPAN = 548          # 1,5 yıl
MIN_OBS = 200
STEP_BLANK = 90
MIN_CM_STA = 4
SLOPE_WIN = 60
MIN_SLOPE_OBS = 30
Z_LO, Z_HI = 1095, 61   # z referansı: [t − 1095, t − 61]
MIN_Z_REF = 180
R_S1_KM = 75.0
S2_PERP_KM = 60.0
S2_PAD_KM = 25.0
S2_EVENT_KM = 30.0
TOP = 0.90

# Sapma 2: NGL'de 2016 sonrası Marmara GPS'i neredeyse yok; veri olan dönem yeniden bölündü.
CAL = (pd.Timestamp("2009-01-01"), pd.Timestamp("2011-12-31"))
TEST = (pd.Timestamp("2012-01-01"), pd.Timestamp("2016-12-31"))
TEST_OZGUN = (pd.Timestamp("2017-01-01"), pd.Timestamp("2026-11-30"))  # ilk ön kayıt
INJ = (pd.Timestamp("2009-01-01"), pd.Timestamp("2016-12-31"))


def day_index(ts) -> np.ndarray:
    ts = pd.to_datetime(ts)
    if getattr(ts, "tz", None) is not None:
        ts = ts.tz_convert("UTC").tz_localize(None)
    if isinstance(ts, pd.Series):
        ts = ts.dt.tz_localize(None) if ts.dt.tz is not None else ts
        return ((ts.dt.normalize() - D0).dt.days).to_numpy()
    return np.asarray((ts.normalize() - D0).days)


# ------------------------------------------------------------------ okuma
@dataclass
class Station:
    site: str
    lat: float
    lon: float
    day: np.ndarray     # gün indeksi
    e: np.ndarray       # mm
    n: np.ndarray
    u: np.ndarray
    steps: np.ndarray   # adım günleri


def read_station(path: Path, steps: pd.DataFrame) -> Station | None:
    df = pd.read_csv(path, sep=r"\s+", header=0)
    if len(df) < MIN_OBS:
        return None
    c = df.columns
    date = pd.to_datetime(df[c[1]], format="%y%b%d")
    d = ((date - D0).dt.days).to_numpy()
    e = (df[c[7]] + df[c[8]]).to_numpy() * 1000.0
    n = (df[c[9]] + df[c[10]]).to_numpy() * 1000.0
    u = (df[c[11]] + df[c[12]]).to_numpy() * 1000.0
    se, sn = df[c[14]].to_numpy() * 1000.0, df[c[15]].to_numpy() * 1000.0
    ok = (se <= MAX_SIG_MM) & (sn <= MAX_SIG_MM) & (d >= 0) & (d < NDAYS)
    if ok.sum() < MIN_OBS:
        return None
    lat = float(df[c[20]].median())
    lon = float(df[c[21]].median())
    lon = (lon + 180) % 360 - 180
    site = str(df[c[0]].iloc[0])
    st = steps.loc[steps["site"] == site, "day"].to_numpy()
    # aynı güne düşen birden fazla adım tek
    st = np.unique(st[(st >= 0) & (st < NDAYS)])
    d, e, n, u = d[ok], e[ok], n[ok], u[ok]
    o = np.argsort(d)
    d, e, n, u = d[o], e[o], n[o], u[o]
    keep = np.concatenate([[True], np.diff(d) > 0])
    return Station(site, lat, lon, d[keep], e[keep] - e[keep][0], n[keep] - n[keep][0],
                   u[keep] - u[keep][0], st)


def read_steps(path: Path) -> pd.DataFrame:
    rows = []
    for line in Path(path).read_text(errors="ignore").splitlines():
        f = line.split()
        if len(f) < 3:
            continue
        try:
            t = pd.to_datetime(f[1], format="%y%b%d")
        except ValueError:
            continue
        rows.append((f[0], (t - D0).days, f[2]))
    return pd.DataFrame(rows, columns=["site", "day", "kind"])


# ------------------------------------------------------------------ nedensel artık
def _design(d, tau, steps):
    yr = d / 365.25
    cols = [np.ones_like(yr), (d - tau) / 365.25,
            np.sin(2 * np.pi * yr), np.cos(2 * np.pi * yr),
            np.sin(4 * np.pi * yr), np.cos(4 * np.pi * yr)]
    for s in steps:
        cols.append((d >= s).astype(float))
    return np.column_stack(cols)


def _robust_fit(A, y, n_iter=3):
    keep = np.ones(len(y), bool)
    beta = None
    for _ in range(n_iter):
        beta, *_ = np.linalg.lstsq(A[keep], y[keep], rcond=None)
        res = y - A @ beta
        mad = 1.4826 * np.median(np.abs(res[keep] - np.median(res[keep])))
        keep = np.abs(res) < 5 * max(mad, 0.5)
        if keep.sum() < 10:
            break
    return beta


def causal_residuals(st: Station) -> np.ndarray:
    """(3, NDAYS) D/K/Y artıkları; tanımsız günler NaN."""
    out = np.full((3, NDAYS), np.nan)
    if len(st.day) == 0:
        return out
    Y = np.vstack([st.e, st.n, st.u])
    first = st.day[0]
    for tau in range(first + MIN_SPAN, NDAYS, REFIT_DAYS):
        lo = np.searchsorted(st.day, tau - FIT_WIN)
        hi = np.searchsorted(st.day, tau)
        if hi - lo < MIN_OBS or st.day[hi - 1] - st.day[lo] < MIN_SPAN:
            continue
        pe = np.searchsorted(st.day, tau + REFIT_DAYS)
        if pe <= hi:
            continue
        d_fit = st.day[lo:hi].astype(float)
        steps = st.steps[(st.steps > st.day[lo]) & (st.steps < tau)]
        A = _design(d_fit, tau, steps)
        d_pr = st.day[hi:pe]
        Ap = _design(d_pr.astype(float), tau, steps)
        for k in range(3):
            beta = _robust_fit(A, Y[k, lo:hi])
            out[k, d_pr] = Y[k, hi:pe] - Ap @ beta
    for s in st.steps:
        out[:, s:min(s + STEP_BLANK, NDAYS)] = np.nan
    return out


def common_mode(R: np.ndarray) -> np.ndarray:
    """R: (n_sta, 3, NDAYS). Her gün geçerli istasyonların ortancası çıkarılır."""
    cnt = np.isfinite(R[:, 0, :]).sum(axis=0)
    with np.errstate(all="ignore"):
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            cm = np.nanmedian(R, axis=0)  # (3, NDAYS)
    out = R - cm[None]
    out[:, :, cnt < MIN_CM_STA] = np.nan
    return out


def trailing_slope(r: np.ndarray) -> np.ndarray:
    """t günü için [t − 60, t − 1] artıklarının eğimi (mm/yıl)."""
    w = np.isfinite(r).astype(float)
    d = np.arange(len(r), dtype=float)
    y = np.where(w > 0, r, 0.0)

    def wsum(x):
        c = np.concatenate([[0.0], np.cumsum(x)])
        s = np.full(len(r), np.nan)
        t = np.arange(SLOPE_WIN, len(r))
        s[t] = c[t] - c[t - SLOPE_WIN]  # günler t-60 .. t-1
        return s

    n = wsum(w)
    sd = wsum(w * d)
    sdd = wsum(w * d * d)
    sy = wsum(y)
    sdy = wsum(y * d)
    den = n * sdd - sd * sd
    with np.errstate(all="ignore"):
        slope = (n * sdy - sd * sy) / den * 365.25
    slope[~(n >= MIN_SLOPE_OBS)] = np.nan
    return slope


def causal_z(v: np.ndarray) -> np.ndarray:
    """z(t) = (v(t) − ortanca)/(1,4826·MAD), referans [t − 1095, t − 61]."""
    from numpy.lib.stride_tricks import sliding_window_view
    L = Z_LO - Z_HI + 1
    pad = np.concatenate([np.full(Z_LO, np.nan), v])
    win = sliding_window_view(pad, L)  # win[i] = pad[i : i+L] = v[i-Z_LO : i-Z_HI+1]
    z = np.full(len(v), np.nan)
    import warnings
    for a in range(0, len(v), 1000):
        b = min(a + 1000, len(v))
        W = win[a:b]
        cnt = np.isfinite(W).sum(axis=1)
        ok = (cnt >= MIN_Z_REF) & np.isfinite(v[a:b])
        if not ok.any():
            continue
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            med = np.nanmedian(W[ok], axis=1)
            mad = 1.4826 * np.nanmedian(np.abs(W[ok] - med[:, None]), axis=1)
        zz = (v[a:b][ok] - med) / np.where(mad > 0, mad, np.nan)
        z[a:b][np.flatnonzero(ok)] = zz
    return z


# ------------------------------------------------------------------ sinyaller
@dataclass
class Signals:
    sta: pd.DataFrame        # site, lat, lon
    ve: np.ndarray           # (n_sta, NDAYS) mm/yıl
    vn: np.ndarray
    z1: np.ndarray           # S1 istasyon z


def build_signals(stations: list[Station], residuals: np.ndarray | None = None) -> Signals:
    R = residuals if residuals is not None else np.stack([causal_residuals(s) for s in stations])
    Rc = common_mode(R)
    ve = np.stack([trailing_slope(Rc[i, 0]) for i in range(len(stations))])
    vn = np.stack([trailing_slope(Rc[i, 1]) for i in range(len(stations))])
    v = np.hypot(ve, vn)
    z1 = np.stack([causal_z(v[i]) for i in range(len(stations))])
    sta = pd.DataFrame({"site": [s.site for s in stations], "lat": [s.lat for s in stations],
                        "lon": [s.lon for s in stations]})
    return Signals(sta, ve, vn, z1)


def g1_series(sig: Signals, lat: float, lon: float) -> np.ndarray:
    d = haversine_km(lat, lon, sig.sta["lat"].to_numpy(), sig.sta["lon"].to_numpy())
    sel = np.flatnonzero(d <= R_S1_KM)
    if sel.size == 0:
        return np.full(NDAYS, np.nan)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        return np.nanmean(sig.z1[sel], axis=0)


def segment_geometry(seg: pd.Series, lat, lon):
    """(dik işaretli uzaklık km, boyunca km, uzunluk km, doğrultu açısı) — kuzey yanı +."""
    lat0 = np.radians((seg.lat0 + seg.lat1) / 2)
    kx, ky = 111.195 * np.cos(lat0), 111.195
    ax, ay = seg.lon0 * kx, seg.lat0 * ky
    dx, dy = (seg.lon1 - seg.lon0) * kx, (seg.lat1 - seg.lat0) * ky
    L = np.hypot(dx, dy)
    ux, uy = dx / L, dy / L
    px, py = np.asarray(lon) * kx - ax, np.asarray(lat) * ky - ay
    along = px * ux + py * uy
    perp = ux * py - uy * px  # sol (kuzey) +
    return perp, along, L, np.arctan2(dy, dx)


def g2_series(sig: Signals, seg: pd.Series) -> tuple[np.ndarray, int, int]:
    perp, along, L, alpha = segment_geometry(seg, sig.sta["lat"].to_numpy(), sig.sta["lon"].to_numpy())
    near = (np.abs(perp) <= S2_PERP_KM) & (along >= -S2_PAD_KM) & (along <= L + S2_PAD_KM)
    north, south = np.flatnonzero(near & (perp > 0)), np.flatnonzero(near & (perp < 0))
    if north.size == 0 or south.size == 0:
        return np.full(NDAYS, np.nan), north.size, south.size
    vpar = sig.ve * np.cos(alpha) + sig.vn * np.sin(alpha)
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        delta = np.nanmean(vpar[north], axis=0) - np.nanmean(vpar[south], axis=0)
    return np.abs(causal_z(delta)), north.size, south.size


# ------------------------------------------------------------------ test
def rank_in(series: np.ndarray, day: int, lo: int, hi: int) -> float:
    """Gün ``day``'in [lo, hi] dönemindeki geçerli günler arasındaki sırası (eşitlik yarım)."""
    ref = series[lo:hi + 1]
    ref = ref[np.isfinite(ref)]
    x = series[day] if 0 <= day < len(series) else np.nan
    if ref.size == 0 or not np.isfinite(x):
        return np.nan
    return (np.sum(ref < x) + 0.5 * np.sum(ref == x)) / ref.size


def shift_test(series_list: list[np.ndarray], days: np.ndarray, lo: int, hi: int,
               n_perm: int = 2000, min_shift: int = 60, seed: int = 2026) -> dict:
    """Gözlenen k/n ve dairesel kaydırma p'si."""
    P = hi - lo + 1
    # her seri için referans sıralaması bir kez
    refs = []
    for s in series_list:
        r = s[lo:hi + 1]
        refs.append(np.sort(r[np.isfinite(r)]))

    def frac(dd):
        u = []
        for s, ref, d in zip(series_list, refs, dd):
            x = s[d]
            if ref.size == 0 or not np.isfinite(x):
                continue
            u.append((np.searchsorted(ref, x, "left") + np.searchsorted(ref, x, "right")) / 2 / ref.size)
        u = np.asarray(u)
        return (np.mean(u >= TOP) if u.size else np.nan), u

    f_obs, u_obs = frac(days)
    rng = np.random.default_rng(seed)
    fs, ms = [], []
    for _ in range(n_perm):
        sh = rng.integers(min_shift, P - min_shift)
        dd = lo + (days - lo + sh) % P
        f, uu = frac(dd)
        if np.isfinite(f):
            fs.append(f)
            ms.append(uu.mean())
    fs, ms = np.asarray(fs), np.asarray(ms)
    n = u_obs.size
    k = int(np.sum(u_obs >= TOP))
    from scipy.stats import binom
    return {"n": n, "k": k, "kazanc": (k / n) / (1 - TOP) if n else np.nan,
            "p_kaydirma": float((np.sum(fs >= f_obs - 1e-12) + 1) / (fs.size + 1)) if n else np.nan,
            "p_binom": float(binom.sf(k - 1, n, 1 - TOP)) if n else np.nan,
            "ort_u": float(u_obs.mean()) if n else np.nan,
            "p_ort_u_kaydirma": float((np.sum(ms >= u_obs.mean() - 1e-12) + 1) / (ms.size + 1)) if n else np.nan,
            "u": u_obs}


def molchan_ass(u: np.ndarray) -> float:
    """Alan beceri puanı: Molchan eğrisinin üstündeki alan; şansta 0,5.

    τ alarm oranında kaçırma oranı ν(τ) = P(u < 1 − τ); ASS = 1 − ∫ν dτ = ort(u).
    """
    return float(np.mean(u)) if u.size else np.nan
