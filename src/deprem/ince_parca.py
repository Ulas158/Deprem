"""Marmara faylarını küçük parçalara bölerek orta büyüklükte deprem tahmini.

Ön kayıt: ``docs/onkayit_ince_parca.md``. Sade özet ve sonuçlar: ``reports/ince_parca.md``.

Fay izleri (MTA TDFH 2026) 1 km aralıklı "atom"lara bölünür. Her model, her 3 aylık pencere için
her atomda beklenen M≥4 sayısını (Λ) verir; puan nokta süreç log-olabilirliğidir:

    LL = Σ_olay log Λ(atom, pencere) − Σ Λ

Başvuru modeli (R0) pencere sayıları üzerinden uydurulan bir ETAS'tır: arka plan + pencere başından
önce bilinen depremlerin Omori-Utsu artçı katkısı. (α, c, p, d0) bir ızgarada, (μ, K) her ızgara
noktasında Newton ile en çok olabilirlikle bulunur (profil olabilirlik).
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.cluster.vq import kmeans2
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial import cKDTree

from .region import Region

MARMARA = Region("Marmara (KAF batı)", 40.0, 41.3, 26.0, 30.5)
MARGIN_DEG = 0.25  # ~20 km
LAT0, LON0 = 40.65, 28.25
KM_LAT = 111.19
KM_LON = 111.19 * np.cos(np.radians(LAT0))
ATOM_KM = 1.0
LINK_KM = 1.5
TARGET_DIST_KM = 10.0
TRIG_YEARS = 5.0
Q = 1.5
DAY = 86400.0

ALPHAS = (0.8, 1.2, 1.6, 2.0)
CS = (0.01, 0.1)  # gün
PS = (1.0, 1.15, 1.3)
D0S = (1.0, 3.0, 8.0)  # km
PIECE_LS = (1, 2, 5, 10, 20, 50, "bilesen")


def xy_km(lat, lon):
    return np.c_[(np.asarray(lon) - LON0) * KM_LON, (np.asarray(lat) - LAT0) * KM_LAT]


# --------------------------------------------------------------------------------------------
# Fay atomları
# --------------------------------------------------------------------------------------------

def _resample(c: np.ndarray, step: float) -> np.ndarray:
    seg = np.hypot(*np.diff(c, axis=0).T)
    s = np.r_[0, np.cumsum(seg)]
    if s[-1] < step / 2:
        return c[[len(c) // 2]]
    n = max(int(round(s[-1] / step)), 1)
    t = (np.arange(n) + 0.5) * s[-1] / n
    return np.c_[np.interp(t, s, c[:, 0]), np.interp(t, s, c[:, 1])]


def load_atoms(tdfh: Path, gem_faults: pd.DataFrame | None, region: Region = MARMARA, step: float = ATOM_KM) -> pd.DataFrame:
    """TDFH izlerini 1 km atomlara böl. Dönen: x, y, lat, lon, ad, ic (kutu içi), kayma_hizi."""
    d = json.loads(Path(tdfh).read_text())
    lo0, lo1 = region.min_lon - MARGIN_DEG / np.cos(np.radians(LAT0)), region.max_lon + MARGIN_DEG / np.cos(np.radians(LAT0))
    la0, la1 = region.min_lat - MARGIN_DEG, region.max_lat + MARGIN_DEG
    pts, names = [], []
    for f in d["features"]:
        g = f.get("geometry")
        if not g:
            continue
        lines = [g["coordinates"]] if g["type"] == "LineString" else g["coordinates"] if g["type"] == "MultiLineString" else []
        for ln in lines:
            c = np.asarray(ln, float)[:, :2]
            m = (c[:, 0] >= lo0) & (c[:, 0] <= lo1) & (c[:, 1] >= la0) & (c[:, 1] <= la1)
            if not m.any():
                continue
            xy = xy_km(c[:, 1], c[:, 0])
            r = _resample(xy, step)
            pts.append(r)
            names += [f["properties"].get("FAY_ADI") or ""] * len(r)
    P = np.vstack(pts)
    # çok yakın (aynı izin parçalı çizimleri) atomları birleştir: 0,5 km ızgarada tekilleştir
    key = np.round(P / (0.5 * step)).astype(int)
    _, idx = np.unique(key, axis=0, return_index=True)
    idx = np.sort(idx)
    P = P[idx]
    names = np.asarray(names, dtype=object)[idx]
    lon = P[:, 0] / KM_LON + LON0
    lat = P[:, 1] / KM_LAT + LAT0
    m = (lon >= lo0) & (lon <= lo1) & (lat >= la0) & (lat <= la1)
    a = pd.DataFrame({"x": P[m, 0], "y": P[m, 1], "lat": lat[m], "lon": lon[m], "ad": names[m]})
    a["ic"] = ((a.lat >= region.min_lat) & (a.lat <= region.max_lat)
               & (a.lon >= region.min_lon) & (a.lon <= region.max_lon))
    a["kayma_hizi"] = 1.0
    if gem_faults is not None and len(gem_faults):
        gp, gs = [], []
        for _, r in gem_faults.iterrows():
            c = np.asarray(r.coords, float)
            rr = _resample(xy_km(c[:, 1], c[:, 0]), 0.5)
            gp.append(rr)
            gs += [r.slip_rate_mm_yr] * len(rr)
        gp = np.vstack(gp)
        gs = np.asarray(gs, float)
        dist, j = cKDTree(gp).query(a[["x", "y"]].to_numpy())
        ok = (dist <= 5.0) & np.isfinite(gs[np.minimum(j, len(gs) - 1)])
        a.loc[ok, "kayma_hizi"] = gs[j[ok]]
    return a.reset_index(drop=True)


def atom_graph(a: pd.DataFrame):
    xy = a[["x", "y"]].to_numpy()
    pairs = cKDTree(xy).query_pairs(LINK_KM, output_type="ndarray")
    w = np.hypot(*(xy[pairs[:, 0]] - xy[pairs[:, 1]]).T)
    n = len(a)
    G = sparse.coo_matrix((np.r_[w, w], (np.r_[pairs[:, 0], pairs[:, 1]], np.r_[pairs[:, 1], pairs[:, 0]])),
                          shape=(n, n)).tocsr()
    ncomp, comp = connected_components(G, directed=False)
    return G, comp


def make_pieces(a: pd.DataFrame, comp: np.ndarray, L, seed: int = 0, step: float = ATOM_KM) -> np.ndarray:
    """Her bağlı bileşeni ~L km'lik yoğun kümelere böl (k-ortalama). Dönen: atom başına parça no."""
    xy = a[["x", "y"]].to_numpy()
    out = np.empty(len(a), int)
    nxt = 0
    rng = np.random.default_rng(seed)
    for c in np.unique(comp):
        idx = np.flatnonzero(comp == c)
        if L != "bilesen" and L <= step:
            out[idx] = nxt + np.arange(len(idx))
            nxt += len(idx)
            continue
        if L == "bilesen" or len(idx) * step <= L:
            out[idx] = nxt
            nxt += 1
            continue
        if L == 1:
            out[idx] = nxt + np.arange(len(idx))
            nxt += len(idx)
            continue
        k = int(np.ceil(len(idx) * step / L))
        # yayılmış başlangıç: bileşen içinde ana eksen boyunca sıralı eşit aralıklı atomlar
        p = xy[idx] - xy[idx].mean(0)
        u = np.linalg.svd(p, full_matrices=False)[2][0]
        order = np.argsort(p @ u)
        init = p[order[np.linspace(0, len(idx) - 1, k).round().astype(int)]]
        _, lab = kmeans2(p, init, minit="matrix", iter=20, seed=rng)
        _, lab = np.unique(lab, return_inverse=True)
        out[idx] = nxt + lab
        nxt += lab.max() + 1
    return out


# --------------------------------------------------------------------------------------------
# Katalog ve pencereler
# --------------------------------------------------------------------------------------------

def load_catalog(path: Path, region: Region = MARMARA) -> pd.DataFrame:
    ev = pd.read_csv(path, low_memory=False)
    ev["time"] = pd.to_datetime(ev["time"], utc=True, format="ISO8601")
    ev["m"] = ev["mw_best"].fillna(ev["mag"])
    pad = MARGIN_DEG / np.cos(np.radians(LAT0))
    m = ((ev.latitude >= region.min_lat - MARGIN_DEG) & (ev.latitude <= region.max_lat + MARGIN_DEG)
         & (ev.longitude >= region.min_lon - pad) & (ev.longitude <= region.max_lon + pad)
         & (ev.depth_km.fillna(10) <= 40) & ev.m.notna())
    ev = ev[m].sort_values("time").reset_index(drop=True)
    ev[["x", "y"]] = xy_km(ev.latitude, ev.longitude)
    ev["ic"] = ((ev.latitude >= region.min_lat) & (ev.latitude <= region.max_lat)
                & (ev.longitude >= region.min_lon) & (ev.longitude <= region.max_lon))
    ev["t"] = (ev.time - pd.Timestamp("2000-01-01", tz="UTC")).dt.total_seconds() / DAY
    return ev[["time", "t", "latitude", "longitude", "depth_km", "m", "x", "y", "ic", "source"]]


def windows(start="2003-01-01", end="2026-01-01", months: int = 3, freq: str | None = None) -> pd.DataFrame:
    s = pd.date_range(start, end, freq=freq or f"{months}MS", tz="UTC")
    w = pd.DataFrame({"bas": s[:-1], "son": s[1:]})
    t0 = pd.Timestamp("2000-01-01", tz="UTC")
    w["t0"] = (w.bas - t0).dt.total_seconds() / DAY
    w["t1"] = (w.son - t0).dt.total_seconds() / DAY
    w["yil"] = w.bas.dt.year
    return w


def mc_feature(ev: pd.DataFrame) -> float:
    """Ön kayıt: 2003-2009 her yıl için kutu içi MAXC + 0,2; en büyüğü."""
    from .stats.gr import mc_maxc
    vals = []
    for y in range(2003, 2010):
        mm = ev.m[ev.ic & (ev.time.dt.year == y)].to_numpy()
        vals.append(mc_maxc(mm))
    return float(np.nanmax(vals)), vals


# --------------------------------------------------------------------------------------------
# Veri kümesi: hedefler, tetikleyiciler, çekirdekler
# --------------------------------------------------------------------------------------------

@dataclass
class Data:
    atoms: pd.DataFrame
    win: pd.DataFrame
    ev: pd.DataFrame
    mc: float
    tgt_mag: float
    ins: np.ndarray            # kutu içi atom indisleri (puanlanan)
    tgt_atom: np.ndarray       # hedef olay -> atom (ins içinde sıra değil, tüm atomlar)
    tgt_win: np.ndarray
    tgt_mag_arr: np.ndarray
    trig: pd.DataFrame         # tetikleyici (M≥Mc) olaylar
    feat_atom: np.ndarray      # her M≥Mc olayın en yakın atomu (≤10 km yoksa -1)
    G: object = None
    comp: np.ndarray = None
    extra: dict = field(default_factory=dict)


def build(atoms: pd.DataFrame, ev: pd.DataFrame, win: pd.DataFrame, mc: float, tgt_mag: float = 4.0) -> Data:
    tree = cKDTree(atoms[["x", "y"]].to_numpy())
    ins = np.flatnonzero(atoms.ic.to_numpy())
    tree_in = cKDTree(atoms.loc[ins, ["x", "y"]].to_numpy())
    tg = ev[ev.ic & (ev.m >= tgt_mag - 1e-9) & (ev.t >= win.t0.iloc[0]) & (ev.t < win.t1.iloc[-1])]
    d, j = tree_in.query(tg[["x", "y"]].to_numpy())
    keep = d <= TARGET_DIST_KM
    tg = tg[keep]
    tgt_atom = ins[j[keep]]
    tgt_win = np.searchsorted(win.t1.to_numpy(), tg.t.to_numpy(), side="right")
    trig = ev[ev.m >= mc - 1e-9].reset_index(drop=True)
    d2, j2 = tree.query(trig[["x", "y"]].to_numpy())
    feat_atom = np.where(d2 <= TARGET_DIST_KM, j2, -1)
    G, comp = atom_graph(atoms)
    D = Data(atoms, win, ev, mc, tgt_mag, ins, tgt_atom, tgt_win, tg.m.to_numpy(), trig, feat_atom, G, comp)
    D.extra["n_tgt_all"] = int((ev.ic & (ev.m >= tgt_mag - 1e-9) & (ev.t >= win.t0.iloc[0]) & (ev.t < win.t1.iloc[-1])).sum())
    D.extra["tgt_times"] = tg.time.to_numpy()
    return D


def omori_window(t0, t1, tj, c, p):
    """∫_{t0}^{t1} (c + t - tj)^-p dt, tj < t0."""
    a = c + t0 - tj
    b = c + t1 - tj
    if abs(p - 1) < 1e-9:
        return np.log(b / a)
    return (a ** (1 - p) - b ** (1 - p)) / (p - 1)


def trig_weights(D: Data, alpha: float, c: float, p: float) -> sparse.csr_matrix:
    """V[j, w] = e^{α(m_j−4)} ∫_w g; yalnız t_j < pencere başı ve pencere başı − t_j ≤ 5 yıl."""
    tj = D.trig.t.to_numpy()
    mj = D.trig.m.to_numpy()
    rows, cols, vals = [], [], []
    for w, (t0, t1) in enumerate(zip(D.win.t0, D.win.t1)):
        lo = np.searchsorted(tj, t0 - TRIG_YEARS * 365.25)
        hi = np.searchsorted(tj, t0)
        if hi <= lo:
            continue
        jj = np.arange(lo, hi)
        v = np.exp(alpha * (mj[jj] - 4.0)) * omori_window(t0, t1, tj[jj], c, p)
        rows.append(jj)
        cols.append(np.full(len(jj), w))
        vals.append(v)
    return sparse.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                             shape=(len(tj), len(D.win)))


def spatial_kernel(D: Data, d0: float, cutoff: float = 80.0, dist=None) -> sparse.csr_matrix:
    """F[a, j] = f(d_aj) (1/km²) × 1 km² atom alanı yerine 1 km fay boyu × 1 km genişlik varsayımı."""
    if dist is None:
        dist = trig_atom_dist(D, cutoff)
    F = dist.copy()
    F.data = (Q - 1) / (np.pi * d0 ** 2) * (1 + F.data ** 2 / d0 ** 2) ** (-Q)
    return F


def trig_atom_dist(D: Data, cutoff: float = 80.0) -> sparse.csr_matrix:
    A = cKDTree(D.atoms[["x", "y"]].to_numpy())
    T = cKDTree(D.trig[["x", "y"]].to_numpy())
    M = A.sparse_distance_matrix(T, cutoff, output_type="coo_matrix")
    # sıfır uzaklıklar sparse'ta düşer; küçük bir taban ekle
    M = sparse.coo_matrix((np.maximum(M.data, 1e-3), (M.row, M.col)), shape=M.shape)
    return M.tocsr()


# --------------------------------------------------------------------------------------------
# Arka plan yoğunlukları
# --------------------------------------------------------------------------------------------

def counts_before(D: Data) -> np.ndarray:
    """C[a, w]: pencere w başından önce (1998'den beri) en yakın atomu a olan M≥Mc olay sayısı (kümülatif)."""
    fa = D.feat_atom
    tj = D.trig.t.to_numpy()
    n = len(D.atoms)
    C = np.zeros((n, len(D.win)), np.float32)
    ok = fa >= 0
    for w, t0 in enumerate(D.win.t0):
        m = ok & (tj < t0)
        C[:, w] = np.bincount(fa[m], minlength=n)
    return C


def smooth_background(D: Data, h: float = 5.0) -> np.ndarray:
    """R0: önceki tüm M≥Mc olaylar 5 km Gauss çekirdekle atomlara (kutu içi atomlar üzerinde 1'e normalize)."""
    A = cKDTree(D.atoms[["x", "y"]].to_numpy())
    T = cKDTree(D.trig[["x", "y"]].to_numpy())
    M = A.sparse_distance_matrix(T, 4 * h, output_type="coo_matrix")
    K = sparse.coo_matrix((np.exp(-0.5 * (M.data / h) ** 2), (M.row, M.col)), shape=M.shape).tocsr()
    # zero distances are dropped by sparse_distance_matrix; add exact overlaps
    tj = D.trig.t.to_numpy()
    U = np.zeros((len(D.atoms), len(D.win)))
    hi = np.searchsorted(tj, D.win.t0.to_numpy())
    ind = np.zeros(len(tj))
    for w in range(len(D.win)):
        ind[:] = 0
        ind[:hi[w]] = 1
        U[:, w] = K @ ind
    return _norm_inside(D, U + 1e-6)


def piece_background(D: Data, pieces: np.ndarray, C: np.ndarray) -> np.ndarray:
    npc = pieces.max() + 1
    lens = np.bincount(pieces, minlength=npc).astype(float)
    U = np.zeros_like(C, dtype=float)
    Ltot = lens.sum()
    for w in range(C.shape[1]):
        n = np.bincount(pieces, weights=C[:, w], minlength=npc)
        N = n.sum()
        val = (n + 0.5 * lens / Ltot * max(N, 1.0)) / lens
        U[:, w] = val[pieces]
    return _norm_inside(D, U)


def _norm_inside(D: Data, U: np.ndarray) -> np.ndarray:
    s = U[D.ins].sum(0, keepdims=True)
    return U / s


# --------------------------------------------------------------------------------------------
# Uydurma ve puan
# --------------------------------------------------------------------------------------------

def win_days(D: Data) -> np.ndarray:
    return (D.win.t1 - D.win.t0).to_numpy()


def fit_model(comps, D: Data, wmask, Z=None, prior=1.0):
    """Λ = (Σ_k θ_k C_k) · exp(β·Z); θ_k > 0 (log), β ~ N(0, prior²). Eğitim pencerelerinde en çok olabilirlik.

    comps: (atom, pencere) dizileri listesi. Dönen: (parametreler, eğitim LL).
    """
    from scipy.optimize import minimize
    ins = D.ins
    nc = len(comps)
    Ci = np.array([c[ins][:, wmask] for c in comps])
    ev_m = wmask[D.tgt_win]
    widx = np.cumsum(wmask) - 1
    ai = np.searchsorted(ins, D.tgt_atom[ev_m])
    wi = widx[D.tgt_win[ev_m]]
    ce = Ci[:, ai, wi]
    csum = Ci.sum((1, 2))
    nz = 0 if Z is None else len(Z)
    if nz:
        Zi = np.array([z[ins][:, wmask] for z in Z])
        ze = Zi[:, ai, wi]
    n_ev = len(ai)

    def nll(th):
        a = np.exp(th[:nc])
        if nz:
            beta = th[nc:]
            e = np.exp(np.tensordot(beta, Zi, 1))
            lam_e = (a @ ce) * np.exp(beta @ ze)
            integ = (a[:, None, None] * Ci * e[None]).sum()
            pen = 0.5 * (beta ** 2).sum() / prior ** 2
            g_a = -(a[:, None] * ce / np.maximum(a @ ce, 1e-300) * 1).sum(1) + a * (Ci * e[None]).sum((1, 2))
            lam_tot = (a[:, None, None] * Ci).sum(0) * e
            g_b = -ze.sum(1) + np.tensordot(Zi, lam_tot, ((1, 2), (0, 1))) + beta / prior ** 2
            return -(np.log(lam_e + 1e-300).sum() - integ) + pen, np.r_[g_a, g_b]
        base = a @ ce
        lam_e = base
        integ = a @ csum
        g_a = -(a[:, None] * ce / np.maximum(base, 1e-300)).sum(1) + a * csum
        return -(np.log(lam_e + 1e-300).sum() - integ), g_a

    th0 = np.r_[np.log(max(n_ev, 1) / nc / np.maximum(csum, 1e-12)), np.zeros(nz)]
    r = minimize(nll, th0, jac=True, method="L-BFGS-B", bounds=[(-60, 30)] * nc + [(-10, 10)] * nz)
    return r.x, -r.fun


def predict(comps, th, Z=None):
    nc = len(comps)
    L = sum(np.exp(th[k]) * comps[k] for k in range(nc))
    if Z is not None and len(Z):
        L = L * np.exp(np.tensordot(th[nc:], np.array(Z), 1))
    return L


def score_by_year(Lam: np.ndarray, D: Data, wmask: np.ndarray) -> pd.DataFrame:
    """Sınama pencerelerinde yıl yıl: olay sayısı, Σ log Λ (olay), ∫Λ."""
    ins = D.ins
    years = D.win.yil.to_numpy()
    rows = []
    for y in np.unique(years[wmask]):
        wm = wmask & (years == y)
        em = wm[D.tgt_win]
        le = np.log(Lam[D.tgt_atom[em], D.tgt_win[em]] + 1e-300).sum()
        integ = Lam[ins][:, wm].sum()
        # bileşenler: zaman (pencere toplam sayısı) + yer (pencere içi dağılım)
        tot = Lam[ins][:, wm].sum(0)
        nw = np.bincount(D.tgt_win[em] - np.flatnonzero(wm)[0], minlength=wm.sum()) if em.any() else np.zeros(wm.sum())
        ll_time = (nw * np.log(tot + 1e-300)).sum() - tot.sum()
        rows.append({"yil": y, "n": int(em.sum()), "ll": le - integ, "ll_zaman": ll_time, "ll_yer": le - integ - ll_time})
    return pd.DataFrame(rows)


def bootstrap_gain(sa: pd.DataFrame, sb: pd.DataFrame, n_boot: int = 10000, seed: int = 0, q=(0.005, 0.995)):
    d = (sa.ll - sb.ll).to_numpy()
    n = sa.n.to_numpy()
    g = d.sum() / n.sum()
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(d), (n_boot, len(d)))
    gb = d[idx].sum(1) / np.maximum(n[idx].sum(1), 1)
    return g, np.quantile(gb, q[0]), np.quantile(gb, q[1])


# --------------------------------------------------------------------------------------------
# Hipotez özellikleri (H2-H5)
# --------------------------------------------------------------------------------------------

def along_fault_dist(D: Data, straight: sparse.csr_matrix, snap_km: float = 5.0) -> sparse.csr_matrix:
    """H2: tetikleyiciden atomlara fay ağı boyunca uzaklık; straight ile aynı seyreklik deseni.

    d_eff = sqrt(d_ağ² + d_kayma²) (d_kayma: tetikleyicinin ağa uzaklığı). Ağa > snap_km olan
    tetikleyiciler ve ağ üzerinden ulaşılamayan atomlar için +inf (çekirdek 0).
    """
    tree = cKDTree(D.atoms[["x", "y"]].to_numpy())
    off, src = tree.query(D.trig[["x", "y"]].to_numpy())
    S = straight.tocsc()
    out = S.copy().astype(float)
    out.data[:] = np.inf
    ok = off <= snap_km
    uniq = np.unique(src[ok])
    dist = dijkstra(D.G, directed=False, indices=uniq, limit=100.0)
    pos = {a: i for i, a in enumerate(uniq)}
    for j in np.flatnonzero(ok):
        lo, hi = S.indptr[j], S.indptr[j + 1]
        rows = S.indices[lo:hi]
        da = dist[pos[src[j]], rows]
        out.data[lo:hi] = np.sqrt(da ** 2 + off[j] ** 2)
    return out.tocsr()


def kernel_from_dist(dist: sparse.csr_matrix, d0: float) -> sparse.csr_matrix:
    F = dist.copy()
    with np.errstate(over="ignore", invalid="ignore"):
        v = (Q - 1) / (np.pi * d0 ** 2) * (1 + F.data ** 2 / d0 ** 2) ** (-Q)
    F.data = np.where(np.isfinite(F.data), v, 0.0)
    return F


def shuffle_stretch(straight: sparse.csr_matrix, along: sparse.csr_matrix, rng) -> sparse.csr_matrix:
    """H2 karıştırma: her tetikleyicinin atomları arasında 'fay boyu / düz uzaklık' oranlarını karıştır."""
    S = straight.tocsc()
    A = along.tocsc()
    out = A.copy()
    for j in range(S.shape[1]):
        lo, hi = S.indptr[j], S.indptr[j + 1]
        if hi - lo < 2:
            continue
        r = A.data[lo:hi] / S.data[lo:hi]
        out.data[lo:hi] = S.data[lo:hi] * rng.permutation(r)
    return out.tocsr()


def quiescence(D: Data, pieces: np.ndarray, days: float = 365.0) -> np.ndarray:
    """H3: z = log((n_son+1)/(e+1)), parça düzeyinde, atomlara yayılmış."""
    fa = D.feat_atom
    tj = D.trig.t.to_numpy()
    ok = fa >= 0
    t_first = tj.min()
    npc = pieces.max() + 1
    Z = np.zeros((len(D.atoms), len(D.win)))
    pa = np.where(ok, pieces[np.maximum(fa, 0)], -1)
    for w, t0 in enumerate(D.win.t0):
        rec = ok & (tj >= t0 - days) & (tj < t0)
        old = ok & (tj < t0 - days)
        n = np.bincount(pa[rec], minlength=npc)
        span = max(t0 - days - t_first, days)
        e = np.bincount(pa[old], minlength=npc) * days / span
        Z[:, w] = np.log((n + 1) / (e + 1))[pieces]
    return Z


def bvalue_z(D: Data, radius: float = 15.0, years: float = 5.0, nmin: int = 30, dm: float = 0.1) -> np.ndarray:
    """H4: z = (b_bölge − b)/σ_b; atom çevresi ±15 km, son 5 yıl, M≥Mc; yetersizse 0."""
    A = cKDTree(D.atoms[["x", "y"]].to_numpy())
    T = cKDTree(D.trig[["x", "y"]].to_numpy())
    M = A.sparse_distance_matrix(T, radius, output_type="coo_matrix")
    # sıfır uzaklıklı (aynı nokta) çiftleri de ekle
    adj = sparse.csr_matrix((np.ones_like(M.data), (M.row, M.col)), shape=M.shape)
    same = A.query_ball_point(D.trig[["x", "y"]].to_numpy(), 1e-3)
    r0 = [a for lst in same for a in lst]
    c0 = [j for j, lst in enumerate(same) for _ in lst]
    if r0:
        adj = adj + sparse.csr_matrix((np.ones(len(r0)), (r0, c0)), shape=M.shape)
        adj.data[:] = 1.0
    m = np.round(D.trig.m.to_numpy() / dm) * dm
    tj = D.trig.t.to_numpy()
    mc = D.mc
    use = m >= mc - dm / 2
    nW = len(D.win)
    I = np.zeros((len(tj), nW))
    for w, t0 in enumerate(D.win.t0):
        I[:, w] = use & (tj >= t0 - years * 365.25) & (tj < t0)
    N = adj @ I
    S1 = adj @ (I * m[:, None])
    S2 = adj @ (I * (m ** 2)[:, None])
    with np.errstate(divide="ignore", invalid="ignore"):
        mean = S1 / N
        b = np.log10(np.e) / (mean - (mc - dm / 2))
        var = (S2 - N * mean ** 2) / (N * (N - 1))
        sig = 2.3 * b ** 2 * np.sqrt(np.maximum(var, 0))
    # bölge b (kutu içi tüm olaylar, aynı zaman penceresi)
    inbox = D.trig.ic.to_numpy() & use
    Nr = (I * inbox[:, None]).sum(0)
    mr = (I * (inbox * m)[:, None]).sum(0) / np.maximum(Nr, 1)
    br = np.log10(np.e) / (mr - (mc - dm / 2))
    Z = (br[None, :] - b) / sig
    Z[(N < nmin) | ~np.isfinite(Z)] = 0.0
    return np.clip(Z, -5, 5)


def wc_length_km(m):
    """Wells & Coppersmith (1994) doğrultu atımlı yeraltı kırık boyu."""
    return 10 ** (-2.57 + 0.62 * np.asarray(m))


def load_deficit(D: Data, mmin: float = 5.5, t_start: str = "1900-01-01", snap_km: float = 20.0) -> np.ndarray:
    """H5: z = standartlaştırılmış log(1 + kayma_hızı × son kırılmadan beri geçen süre [mm])."""
    big = D.ev[D.ev.m >= mmin]
    t_start_d = (pd.Timestamp(t_start, tz="UTC") - pd.Timestamp("2000-01-01", tz="UTC")).total_seconds() / DAY
    big = big[big.t >= t_start_d]
    tree = cKDTree(D.atoms[["x", "y"]].to_numpy())
    off, src = tree.query(big[["x", "y"]].to_numpy())
    last = np.full((len(D.atoms),), t_start_d)
    events = []
    for (t, m), o, s in zip(big[["t", "m"]].to_numpy(), off, src):
        if o > snap_km:
            continue
        d = dijkstra(D.G, directed=False, indices=[s], limit=wc_length_km(m) / 2)[0]
        events.append((t, np.flatnonzero(np.isfinite(d))))
    sr = D.atoms.kayma_hizi.to_numpy()
    Z = np.zeros((len(D.atoms), len(D.win)))
    for w, t0 in enumerate(D.win.t0):
        lt = last.copy()
        for t, atoms in events:
            if t < t0:
                lt[atoms] = np.maximum(lt[atoms], t)
        v = np.log1p(sr * (t0 - lt) / 365.25)
        vi = v[D.ins]
        Z[:, w] = (v - vi.mean()) / (vi.std() + 1e-12)
    return Z
