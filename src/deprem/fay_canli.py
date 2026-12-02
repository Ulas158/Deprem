"""Fay hafızası (PR #26) + Marmara yıllık modeli (PR #25): canlı (ileriye dönük) aylık tahmin kaydı.

Ön kayıt: docs/onkayit/2026-12-01_fay_hafizasi_canli.md

Üç adım (scripts/fay_canli.py):

* ``dondur``: modelin donmuş parçalarını üretir (bir kez; ön kayıttaki yeniden dondurma kuralı dışında
  değişmez): düzeltilmiş fay hafızası süzgecinin (haritasız) aylık çarpan tablosu, iki ETAS uyumu
  (parça düzeyi M≥5,5 Türkiye; Marmara M≥4,5) ve Coulomb hız-durum kazancı tablosu.
* ``tahmin``: sıradaki takvim ayı için parça başına M≥6,5 ve Marmara hücresi başına M≥5 beklenen
  sayıları yazar. Dosyalar yalnız eklenir; git commit zamanı tahminin önceden verildiğinin kanıtıdır.
* ``degerlendir``: AFAD, USGS ve EMSC'den çapraz kontrollü katalogla ön kayıtlı puanlama.

HİÇBİR ÇIKTI DEPREM TAHMİNİ (UYARI) DEĞİLDİR: olasılıksal hipotezlerin ileriye dönük sınamasıdır.
"""

from __future__ import annotations

import gzip
import json
import logging
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from .catalog.clean import basic_clean
from .catalog.sources import FetchSpec, fetch
from .forecast.etas import _omori_integral, _xy_km
from .geo import haversine_km
from .region import SUBREGIONS, TURKEY, Region

log = logging.getLogger("fay_canli")

ROOT = Path(__file__).resolve().parents[2]
LIVE = ROOT / "forecasts" / "fay_hafizasi"
FROZEN = LIVE / "donmus"
MONTHLY = LIVE / "aylik"
STATE = LIVE / "katalog_m45.csv.gz"

FREEZE = pd.Timestamp("2026-12-01T00:00:00", tz="UTC")   # donmuş bilgi kesimi (ilk dondurma)
FIRST_WINDOW = pd.Timestamp("2026-12-02T00:00:00", tz="UTC")
MAIN_EVAL = pd.Timestamp("2031-12-01T00:00:00", tz="UTC")
TABLE_MONTHS = 61                                         # çarpan tablosu: 2026-12 .. 2031-12
M_SEG = 6.5
M_BOX = 5.0
BOX_MAGS = (5.0, 5.5, 6.0)
STEP = 2.0               # parça başlama bölgesi ızgarası (km), scripts/fault_memory_etas.py ile aynı
SEED_KM = 20.0           # fault_memory.SEED_KM
MAX_DEPTH = 40.0         # hedef derinlik sınırı (fault_memory.MAX_DEPTH)
MARMARA = SUBREGIONS["marmara"]
# Marmara kutuları (src/deprem/marmara_yillik.py ile aynı; burada bağımsız tanımlı ki canlı iş GEM/cutde
# gerektirmesin)
BOX_TEST = Region("Geniş Marmara (sınama)", 39.5, 41.5, 25.5, 31.0, 40.0)
BOX_CORE = Region("Çekirdek Marmara", 40.0, 41.3, 26.0, 30.5, 40.0)
BOX_IST = Region("İstanbul açıkları", 40.6, 41.2, 27.9, 29.4, 40.0)
CELL = 0.1
SUB = 4
# çapraz kontrol
MATCH_S = 30.0
MATCH_KM = 60.0
AGENCIES = ("afad", "emsc", "usgs")
NOTE = "Deneysel araştırma çıktısıdır; deprem tahmini veya uyarısı değildir."


# ------------------------------------------------------------------ yardımcılar
def month_windows(start: pd.Timestamp = FIRST_WINDOW, n: int = TABLE_MONTHS):
    """[d0, d1) pencereleri: ilki 2026-12-02 → 2027-01-01, sonra takvim ayları."""
    out = [(start, (start + pd.offsets.MonthBegin(1)).normalize())]
    while len(out) < n:
        d0 = out[-1][1]
        out.append((d0, (d0 + pd.offsets.MonthBegin(1)).normalize()))
    return out


def window_for(now: pd.Timestamp):
    """``now`` anında verilecek tahminin penceresi: ``now``'dan sonra başlayan ilk pencere."""
    for d0, d1 in month_windows(n=600):
        if d0 > now:
            return d0, d1
    raise ValueError("pencere bulunamadı")


def window_key(d0: pd.Timestamp) -> str:
    return f"{d0:%Y-%m}"


def decimal_year(t: pd.Timestamp) -> float:
    return t.year + (t.dayofyear - 0.5) / 365.25


def box_mask(lat, lon, box: Region) -> np.ndarray:
    lat, lon = np.asarray(lat), np.asarray(lon)
    return (lat >= box.min_lat) & (lat <= box.max_lat) & (lon >= box.min_lon) & (lon <= box.max_lon)


def make_cells(box: Region = BOX_TEST) -> pd.DataFrame:
    lats = np.arange(box.min_lat + CELL / 2, box.max_lat, CELL)
    lons = np.arange(box.min_lon + CELL / 2, box.max_lon, CELL)
    LA, LO = np.meshgrid(lats, lons, indexing="ij")
    return pd.DataFrame({"lat": LA.ravel().round(4), "lon": LO.ravel().round(4)})


def cell_of(lat, lon, box: Region = BOX_TEST) -> np.ndarray:
    nlon = len(np.arange(box.min_lon + CELL / 2, box.max_lon, CELL))
    nlat = len(np.arange(box.min_lat + CELL / 2, box.max_lat, CELL))
    i = np.floor((np.asarray(lat, float) - box.min_lat) / CELL + 1e-9).astype(int)
    j = np.floor((np.asarray(lon, float) - box.min_lon) / CELL + 1e-9).astype(int)
    ok = (i >= 0) & (i < nlat) & (j >= 0) & (j < nlon)
    return np.where(ok, i * nlon + j, -1)


def sub_points(cells: pd.DataFrame):
    off = (np.arange(SUB) + 0.5) / SUB * CELL - CELL / 2
    dla, dlo = np.meshgrid(off, off, indexing="ij")
    lat = (cells["lat"].to_numpy()[:, None] + dla.ravel()[None, :]).ravel()
    lon = (cells["lon"].to_numpy()[:, None] + dlo.ravel()[None, :]).ravel()
    own = np.repeat(np.arange(len(cells)), SUB * SUB)
    area = (CELL / SUB * 111.195) ** 2 * np.cos(np.radians(lat))
    return lat, lon, own, area


def load_coords(path: Path = FROZEN / "parca_koordinat.json.gz") -> list:
    with gzip.open(path, "rt") as f:
        return [np.asarray(c, float) for c in json.load(f)]


def zone_points(coords):
    """Parçalara 20 km içindeki 2 km ızgara noktaları ve en yakın parça (scripts/fault_memory_etas.py)."""
    px, py, own = [], [], []
    for s, c in enumerate(coords):
        x, y = _xy_km(c[:, 1], c[:, 0])
        L = np.r_[0, np.cumsum(np.hypot(np.diff(x), np.diff(y)))]
        if L[-1] == 0:
            continue
        t = np.linspace(0, L[-1], max(2, int(L[-1] / 0.5) + 1))
        px.append(np.interp(t, L, x)), py.append(np.interp(t, L, y)), own.append(np.full(t.size, s))
    P = np.column_stack([np.concatenate(px), np.concatenate(py)])
    own = np.concatenate(own)
    lo, hi = P.min(0) - SEED_KM, P.max(0) + SEED_KM
    gx, gy = np.meshgrid(np.arange(lo[0], hi[0], STEP), np.arange(lo[1], hi[1], STEP))
    G = np.column_stack([gx.ravel(), gy.ravel()])
    d, j = cKDTree(P).query(G, distance_upper_bound=SEED_KM)
    ok = np.isfinite(d)
    return G[ok], own[j[ok]], P, own


def nearest_section(coords, lat, lon):
    """Her deprem için en yakın parça ve uzaklık (km); parçalar 0,5 km aralıkla örneklenir."""
    _, _, P, own = zone_points_cached(coords)
    x, y = _xy_km(np.asarray(lat, float), np.asarray(lon, float))
    d, j = cKDTree(P).query(np.column_stack([x, y]))
    return own[j], d


_ZP: dict = {}


def zone_points_cached(coords):
    k = id(coords)
    if k not in _ZP:
        _ZP[k] = zone_points(coords)
    return _ZP[k]


# ------------------------------------------------------------------ ETAS beklentisi
def etas_triggered(par: dict, cat: pd.DataFrame, a: pd.Timestamp, b: pd.Timestamp, info_end: pd.Timestamp,
                   pts_xy: np.ndarray, weight: np.ndarray | float = 1.0) -> np.ndarray:
    """[a, b) içinde noktalarda, ``info_end``'den önce bilinen olayların doğrudan artçılarının beklenen
    sayısı (M≥m0, nokta başına). ``weight``: nokta alanı (km²)."""
    P, m0, dtmax = par["params"], par["m0"], par["dt_max_days"]
    c = cat[(cat["mag"] >= m0) & (cat["time"] < info_end) & (cat["time"] >= a - pd.Timedelta(days=dtmax))]
    out = np.zeros(len(pts_xy))
    if c.empty:
        return out
    tp = ((c["time"] - a).dt.total_seconds() / 86400).to_numpy()     # negatif
    T = (b - a).total_seconds() / 86400
    lo, hi = -tp, np.minimum(T - tp, dtmax)
    m = c["mag"].to_numpy() - m0
    om = np.maximum(_omori_integral(hi, P["c"], P["p"]) - _omori_integral(lo, P["c"], P["p"]), 0.0)
    g = P["K"] * np.exp(P["alpha"] * m) * om
    ex, ey = _xy_km(c["latitude"].to_numpy(), c["longitude"].to_numpy())
    sig = P["D"] ** 2 * np.exp(P["gamma"] * m)
    for j in np.flatnonzero(g > 0):
        r2 = (pts_xy[:, 0] - ex[j]) ** 2 + (pts_xy[:, 1] - ey[j]) ** 2
        out += g[j] * (P["q"] - 1) / (np.pi * sig[j]) * (1 + r2 / sig[j]) ** (-P["q"])
    return out * weight


def segment_forecast(cat: pd.DataFrame, d0, d1, issued, coords, etas_seg: dict, bg_seg: np.ndarray):
    """Parça başına [d0, d1) M≥6,5 beklenen sayısı: ETAS (arka plan + bilinen olayların artçıları)."""
    pts, owner, _, _ = zone_points_cached(coords)
    T = (d1 - d0).total_seconds() / 86400
    tr = etas_triggered(etas_seg, cat, d0, d1, issued, pts, STEP ** 2)
    S = len(coords)
    sc = 10 ** (-etas_seg["b"] * (M_SEG - etas_seg["m0"]))
    return (bg_seg * T + np.bincount(owner, weights=tr, minlength=S) * sc), bg_seg * T


def box_forecast(cat: pd.DataFrame, d0, d1, issued, etas_box: dict, bg_cell: np.ndarray, G: np.ndarray):
    """Geniş Marmara hücreleri: M≥5,0 / 5,5 / 6,0 için (arka plan, tetiklenen, Coulomb kazancı)."""
    cells = make_cells()
    lat, lon, own, area = sub_points(cells)
    px, py = _xy_km(lat, lon)
    T = (d1 - d0).total_seconds() / 86400
    tr = np.bincount(own, etas_triggered(etas_box, cat, d0, d1, issued, np.column_stack([px, py]), area),
                     len(cells))
    bg = bg_cell * T
    Gn = G * bg.sum() / (bg * G).sum()          # ön kayıtlı normalizasyon (PR #25): toplam arka plan korunur
    out = {}
    for m in BOX_MAGS:
        sc = 10 ** (-etas_box["b"] * (m - etas_box["m0"]))
        out[m] = {"etas": (bg + tr) * sc, "coulomb": (bg * Gn + tr) * sc, "bg": bg * sc}
    return cells, out


# ------------------------------------------------------------------ çapraz kontrollü katalog
def fetch_agencies(t0: pd.Timestamp, t1: pd.Timestamp, min_mag: float, region: Region = TURKEY,
                   chunk: str = "30D") -> tuple[dict, list]:
    frames, used = {}, []
    with tempfile.TemporaryDirectory() as tmp:
        for src in AGENCIES:
            try:
                f = fetch(src, FetchSpec(region, t0, t1, max(min_mag - 0.5, 0.0), chunk=chunk), Path(tmp),
                          refresh=True)
                f = basic_clean(f, Region(region.name, region.min_lat, region.max_lat, region.min_lon,
                                          region.max_lon, 700.0))
                frames[src] = f
                used.append(f"{src}:{len(f)}")
            except Exception as e:  # noqa: BLE001  bir kurum çökerse diğerleriyle devam
                log.warning("%s çekilemedi: %s", src, e)
                used.append(f"{src}:hata")
    return frames, used


def cross_check(frames: dict, min_mag: float) -> pd.DataFrame:
    """Kurumlar arası eşleştirme (|Δt| ≤ 30 sn, ≤ 60 km). Bir olay en az iki kurumda varsa sayılır;
    büyüklük kurumların büyüklüklerinin ortancası; konum ve derinlik AFAD > EMSC > USGS önceliğiyle."""
    rows = []
    for src, f in frames.items():
        if f is None or f.empty:
            continue
        g = f[["time", "latitude", "longitude", "depth_km", "mag", "mag_type"]].copy()
        g["src"] = src
        rows.append(g)
    if not rows:
        return pd.DataFrame(columns=["time", "latitude", "longitude", "depth_km", "mag", "kurumlar",
                                     "kurum_sayisi", "buyuklukler"])
    a = pd.concat(rows, ignore_index=True).sort_values("time").reset_index(drop=True)
    t = a["time"].astype("int64").to_numpy() / 1e9
    grp = -np.ones(len(a), int)
    ng = 0
    for i in range(len(a)):
        if grp[i] >= 0:
            continue
        grp[i] = ng
        members = {a.at[i, "src"]}
        j = i + 1
        while j < len(a) and t[j] - t[i] <= MATCH_S:
            if grp[j] < 0 and a.at[j, "src"] not in members:
                d = haversine_km(a.at[i, "latitude"], a.at[i, "longitude"], a.at[j, "latitude"],
                                 a.at[j, "longitude"])
                if d <= MATCH_KM:
                    grp[j] = ng
                    members.add(a.at[j, "src"])
            j += 1
        ng += 1
    a["grp"] = grp
    pri = {s: k for k, s in enumerate(AGENCIES)}
    out = []
    for _, g in a.groupby("grp"):
        g = g.assign(p=g["src"].map(pri)).sort_values("p")
        best = g.iloc[0]
        out.append({"time": best["time"], "latitude": best["latitude"], "longitude": best["longitude"],
                    "depth_km": best["depth_km"], "mag": float(np.median(g["mag"])),
                    "kurumlar": "+".join(g["src"]), "kurum_sayisi": int(g["src"].nunique()),
                    "buyuklukler": " ".join(f"{s}:{m:.1f}{mt or ''}" for s, m, mt in
                                            zip(g["src"], g["mag"], g["mag_type"].fillna("")))})
    df = pd.DataFrame(out)
    return df[df["mag"] >= min_mag].sort_values("time").reset_index(drop=True)


# ------------------------------------------------------------------ puanlama
def pois_llr(n, lm, le):
    lm = np.maximum(lm, 1e-300)
    le = np.maximum(le, 1e-300)
    return float((n * np.log(lm / le)).sum() - (lm - le).sum())


def sim_p_value(lm, le, n, n_sim: int = 10_000, seed: int = 2026) -> float:
    """Koşullu benzetim p değeri: gözlenen olay sayısı N sabit tutulur, N olay referans (le) oranlarıyla
    birimlere dağıtılır ve Σ ln(lm/le) hesaplanır. p = P(benzetim ≥ gözlenen). Böylece "bir deprem
    oldu" bilgisinin kendisi değil, yalnız depremlerin modelin daha yüksek dediği yerlere/zamanlara
    düşüp düşmediği ölçülür."""
    le = np.asarray(le, float).ravel()
    w = np.log(np.maximum(np.asarray(lm, float).ravel(), 1e-300) / np.maximum(le, 1e-300))
    n = np.asarray(n, float).ravel()
    N = int(n.sum())
    if N == 0:
        return float("nan")
    obs = float((n * w).sum())
    cdf = np.cumsum(le / le.sum())
    rng = np.random.default_rng(seed)
    idx = np.minimum(np.searchsorted(cdf, rng.random((n_sim, N)) * cdf[-1]), len(w) - 1)
    sims = w[idx].sum(1)
    return float((1 + (sims >= obs - 1e-12).sum()) / (n_sim + 1))


def decide(ig: float, p: float, n_ev: int, min_events: int = 5) -> str:
    if n_ev < min_events:
        return f"kararsız ({min_events}'ten az olay)"
    if ig <= 0:
        return "desteklenmedi"
    if p < 0.05:
        return "destekleniyor"
    return "kararsız"


def holm(ps):
    ps = np.asarray(ps, float)
    o = np.argsort(ps)
    adj = np.empty_like(ps)
    run = 0.0
    for r, i in enumerate(o):
        run = max(run, (len(ps) - r) * ps[i])
        adj[i] = min(1.0, run)
    return adj
