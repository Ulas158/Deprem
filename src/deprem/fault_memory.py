"""Belirsiz hafızalı fay parçaları: yenilenme modeli + olasılıksal başlangıç durumu.

Ön kayıt: ``docs/onkayit_fay_hafizasi.md`` (sonuçlardan önce donduruldu).

Önceki fay enerjisi çalışmasının (``fault_energy``) zayıflığı, her parçanın yükünü tek sayı
olarak hesaplamasıydı: 1700'de sıfırdan başlayan saat ve tek tahminli kırık boyları. Burada

* her ~10 km parçanın uzun dönem tekrar süresi μ = D / v belirsizdir (kayma hızı, karakteristik
  kayma, bölgesel çarpan ε_g, düzensizlik α),
* 1500'deki "son kırılmadan beri geçen süre" e0, durağan BPT yenilenme sürecinin ileri-bekleme
  dağılımından çekilir,
* tarihsel ve aletsel kırıkların büyüklüğü, yeri ve boyu her örnekte yeniden çekilir (1900 sonrası
  için MTA Diri Fay Haritası 2026'daki "son deprem tarihi" izleri gerçek kırık yeri olarak alınır),
* gözlenen geçmiş her örneğe olabilirlik ağırlığı verir (parça başına parçacık süzgeci; α, ε_g
  için ızgara üzerinde Bayesçi güncelleme), yalnız tahmin yılından önceki depremlerle.

Çıktı yük değil, olasılıktır: p_R(s, Y) = parça s'nin Y yılında kırılma olasılığı.
Hafızasız eş p_P aynı ağırlıklar ve aynı μ'lerle Poisson olasılığıdır.
"""

from __future__ import annotations

import json
import logging
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components, dijkstra
from scipy.spatial import cKDTree
from scipy.special import log_ndtr, logsumexp

from .faults import gem
from .geo import haversine_km, point_to_polyline_km
from .region import TURKEY

log = logging.getLogger(__name__)

# ------------------------------------------------------------------ dondurulmuş ayarlar
SEC_KM = 10.0
MIN_SLIP = 1.0
MIN_LEN = 10.0
LINK_KM = 5.0
T_C = 1500.0
ALPHAS = np.array([0.3, 0.45, 0.6, 0.75, 0.9])
EPS_G = np.array([-0.8, -0.4, 0.0, 0.4, 0.8])
EPS_G_SD = 0.5
EPS_S_SD = 0.3
K_DRAWS = 200
SEED_KM = 20.0
TAU = 0.2
FLOOR = 0.1
TDFH_KM = 3.0
M_TARGET = 6.5
MAX_DEPTH = 40.0

LAT0, LON0 = 39.0, 35.0
KX = 111.195 * np.cos(np.radians(LAT0))


def xy(lat, lon):
    return (np.asarray(lon, float) - LON0) * KX, (np.asarray(lat, float) - LAT0) * 111.195


# ------------------------------------------------------------------ ampirik ilişkiler (W&C 1994, tüm türler)
def m_from_srl(L):
    return 5.08 + 1.16 * np.log10(L)


def srl_from_m(m):
    return 10 ** (-3.22 + 0.69 * m)


def ad_from_m(m):
    return 10 ** (-4.80 + 0.69 * m)


# ------------------------------------------------------------------ BPT
def bpt_logS(t, mu, a):
    """log sağkalım, BPT(μ, α). t > 0."""
    t = np.maximum(t, 1e-6)
    r = np.sqrt(t / mu)
    u1 = (r - 1 / r) / a
    u2 = (r + 1 / r) / a
    l1 = log_ndtr(-u1)
    l2 = 2 / a ** 2 + log_ndtr(-u2)
    d = np.minimum(l2 - l1, -1e-12)
    return l1 + np.log1p(-np.exp(d))


def bpt_logpdf(t, mu, a):
    t = np.maximum(t, 1e-6)
    return 0.5 * np.log(mu / (2 * np.pi * a ** 2 * t ** 3)) - (t - mu) ** 2 / (2 * mu * a ** 2 * t)


def bpt_year_prob(t, mu, a):
    """[t, t+1) yılında kırılma olasılığı, t'ye kadar kırılmadığı bilinirken."""
    return -np.expm1(bpt_logS(t + 1.0, mu, a) - bpt_logS(t, mu, a))


def forward_recurrence_table(a, n=4000, xmax=12.0):
    """x = e0/μ için ileri-bekleme dağılımının CDF tablosu: G(x) = ∫0^x S(u) du (ortalama 1)."""
    x = np.linspace(1e-6, xmax, n)
    S = np.exp(bpt_logS(x, 1.0, a))
    G = np.concatenate([[0.0], np.cumsum((S[1:] + S[:-1]) / 2 * np.diff(x))])
    G /= G[-1]
    return x, G


# ------------------------------------------------------------------ parçalar
@dataclass
class Sections:
    df: pd.DataFrame                 # parça tablosu
    coords: list                     # parça başına [(lon, lat), ...]
    dist: np.ndarray                 # grafik mesafeleri (km), 200 km'de kesik (inf)


def _split_polyline(c: np.ndarray, n: int):
    seg = haversine_km(c[:-1, 1], c[:-1, 0], c[1:, 1], c[1:, 0])
    cum = np.concatenate([[0], np.cumsum(seg)])
    L = cum[-1]
    cuts = np.linspace(0, L, n + 1)
    lon = np.interp(cuts, cum, c[:, 0])
    lat = np.interp(cuts, cum, c[:, 1])
    out = []
    for i in range(n):
        inner = (cum > cuts[i]) & (cum < cuts[i + 1])
        pts = [(lon[i], lat[i])] + [tuple(p) for p in c[inner]] + [(lon[i + 1], lat[i + 1])]
        out.append(pts)
    return out, L


def build_sections(gem_path: Path, region=TURKEY) -> Sections:
    f = gem.load_faults(gem_path, region)
    f = f[(f["slip_rate_mm_yr"] >= MIN_SLIP) & (f["length_km"] >= MIN_LEN)].reset_index(drop=True)
    rows, coords = [], []
    for si, r in f.iterrows():
        c = np.asarray(r["coords"], float)
        n = max(1, int(round(r["length_km"] / SEC_KM)))
        parts, L = _split_polyline(c, n)
        for j, p in enumerate(parts):
            pa = np.asarray(p)
            mid = pa[len(pa) // 2] if len(pa) > 2 else pa.mean(0)
            rows.append({"seg": si, "fault_id": r["fault_id"], "name": r["name"], "pos": j, "n_in_seg": n,
                         "len_km": L / n, "mid_lon": mid[0], "mid_lat": mid[1],
                         "v": r["slip_rate_mm_yr"], "v_min": r["slip_rate_min"], "v_max": r["slip_rate_max"],
                         "lon0": pa[0, 0], "lat0": pa[0, 1], "lon1": pa[-1, 0], "lat1": pa[-1, 1]})
            coords.append(p)
    df = pd.DataFrame(rows)
    S = len(df)
    # grafik: segment içi ardışık + uçları LINK_KM içinde olan farklı segment uç parçaları
    I, J, W = [], [], []
    for s in range(S - 1):
        if df.at[s, "seg"] == df.at[s + 1, "seg"]:
            I.append(s), J.append(s + 1), W.append((df.at[s, "len_km"] + df.at[s + 1, "len_km"]) / 2)
    ends = df[(df["pos"] == 0) | (df["pos"] == df["n_in_seg"] - 1)]
    pts, idx = [], []
    for s, r in ends.iterrows():
        if r["pos"] == 0:
            pts.append(xy(r["lat0"], r["lon0"])), idx.append(s)
        if r["pos"] == r["n_in_seg"] - 1:
            pts.append(xy(r["lat1"], r["lon1"])), idx.append(s)
    pts = np.array(pts, float)
    idx = np.array(idx)
    tree = cKDTree(pts)
    for a, b in tree.query_pairs(LINK_KM):
        sa, sb = idx[a], idx[b]
        if df.at[sa, "seg"] != df.at[sb, "seg"]:
            I.append(sa), J.append(sb), W.append((df.at[sa, "len_km"] + df.at[sb, "len_km"]) / 2)
    A = coo_matrix((W + W, (I + J, J + I)), shape=(S, S)).tocsr()
    ncomp, lab = connected_components(A, directed=False)
    comp_len = np.bincount(lab, weights=df["len_km"].to_numpy())
    df["net_km"] = comp_len[lab]
    df["L_net"] = np.clip(df["net_km"], 15.0, 150.0)
    df["M_kar"] = m_from_srl(df["L_net"])
    df["L_kar"] = np.maximum(srl_from_m(df["M_kar"]), df["len_km"])
    df["AD_kar"] = ad_from_m(df["M_kar"])
    dist = dijkstra(A, directed=False, limit=200.0)
    log.info("%d segment -> %d parça, %d bağlı ağ", len(f), S, ncomp)
    return Sections(df, coords, dist)


def section_distance(sec: Sections, lat, lon) -> np.ndarray:
    """(nokta, parça) uzaklık matrisi, km."""
    lat = np.atleast_1d(lat)
    lon = np.atleast_1d(lon)
    out = np.empty((len(lat), len(sec.coords)))
    for s, c in enumerate(sec.coords):
        out[:, s] = point_to_polyline_km(lat, lon, c)
    return out


# ------------------------------------------------------------------ depremler
def load_events(root: Path) -> pd.DataFrame:
    """Kırık geçmişi için depremler (ön kayıttaki seçimle)."""
    h = pd.read_csv(Path(root) / "tarihsel" / "data" / "tarihsel_katalog.csv")
    h = h[h["is_preferred"].astype(bool) & h["mag"].notna() & ~h["suspect"].astype(bool)]
    h = h[TURKEY.contains(h)]
    yr = h["decimal_year"]
    # çekilen büyüklük eşiğin altına düşebilir; aday listesine 0,5 alt pay ile alınır
    h = h[((yr >= T_C) & (yr < 1700) & (h["mag"] >= 7.0 - 0.5))
          | ((yr >= 1700) & (yr < 1900) & (h["mag"] >= M_TARGET - 0.5))].copy()
    h["thr"] = np.where(h["decimal_year"] < 1700, 7.0, M_TARGET)
    h["mag_err"] = h["mag_err"].fillna(0.3)
    h["horiz_err_km"] = h["horiz_err_km"].fillna(30.0)
    h["year"] = h["decimal_year"]
    h["src"] = "tarihsel"
    h["time"] = pd.NaT
    inst = load_instrumental(root)
    inst = inst[inst["mw"] >= M_TARGET - 0.5].copy()
    inst["thr"] = M_TARGET
    inst["mag"] = inst["mw"]
    inst["mag_err"] = np.where(inst["mag_err"].fillna(0) > 0, inst["mag_err"].fillna(0.1), 0.1).clip(0.05, 0.3)
    inst["horiz_err_km"] = inst["horiz_err_km"].fillna(10.0).clip(5, 30)
    inst["src"] = "aletsel"
    cols = ["year", "time", "latitude", "longitude", "mag", "mag_err", "horiz_err_km", "thr", "src"]
    ev = pd.concat([h[cols], inst[cols]], ignore_index=True).sort_values("year").reset_index(drop=True)
    return ev


def load_instrumental(root: Path) -> pd.DataFrame:
    c = pd.read_csv(Path(root) / "data" / "processed" / "turkey_catalog.csv.gz")
    c["time"] = pd.to_datetime(c["time"], utc=True, format="ISO8601")
    c["mw"] = c["mw_best"].fillna(c["mag"])
    c = c[(c["time"].dt.year >= 1900) & (c["depth_km"].fillna(10) <= MAX_DEPTH) & TURKEY.contains(c)].copy()
    c["year"] = c["time"].dt.year + (c["time"].dt.dayofyear - 0.5) / 365.25
    return c.sort_values("time").reset_index(drop=True)


def tdfh_ruptures(tdfh_path: Path, sec: Sections, events: pd.DataFrame) -> dict:
    """Aletsel olay indeksi -> Diri Fay Haritası'nda o tarihi taşıyan izlere 3 km içindeki parçalar."""
    d = json.loads(Path(tdfh_path).read_text())
    by_date: dict = {}
    for f in d["features"]:
        p = f["properties"]
        t, m = p.get("SON_DEPREM_TARIHI"), p.get("SON_DEPREM_BUYUKLUGU")
        if not t or t in ("<Null>",) or "/" in t or " - " in t:
            continue
        try:
            dt = pd.Timestamp(pd.to_datetime(t, format="%d.%m.%Y"))
            mm = float(m)
        except (ValueError, TypeError):
            continue
        g = f["geometry"]
        if not g:
            continue
        lines = [g["coordinates"]] if g["type"] == "LineString" else g["coordinates"]
        for ln in lines:
            by_date.setdefault((dt.date(), mm), []).append(np.asarray(ln, float)[:, :2])
    # parça orta noktaları ve uçları
    sx, sy = [], []
    owner = []
    for s, c in enumerate(sec.coords):
        c = np.asarray(c)
        # parçayı ~1 km aralıklı noktalarla temsil et
        n = max(2, int(sec.df.at[s, "len_km"]) + 1)
        tt = np.linspace(0, 1, n)
        seg = np.r_[0, np.cumsum(np.hypot(*np.diff(np.column_stack(xy(c[:, 1], c[:, 0])), axis=0).T))]
        if seg[-1] == 0:
            continue
        lon = np.interp(tt * seg[-1], seg, c[:, 0])
        lat = np.interp(tt * seg[-1], seg, c[:, 1])
        x, y = xy(lat, lon)
        sx.append(x), sy.append(y), owner.append(np.full(n, s))
    P = np.column_stack([np.concatenate(sx), np.concatenate(sy)])
    owner = np.concatenate(owner)
    tree = cKDTree(P)
    out = {}
    inst = events[events["src"] == "aletsel"].copy()
    inst["date"] = pd.to_datetime(inst["time"], utc=True).dt.tz_localize(None).dt.normalize()
    for (date, mm), lines in by_date.items():
        if mm < M_TARGET - 0.3:
            continue
        dd = pd.Timestamp(date)
        cand = inst[inst["date"].between(dd - pd.Timedelta(days=1), dd + pd.Timedelta(days=1))]
        if cand.empty:
            continue
        i = (cand["mag"] - mm).abs().idxmin()
        cnt: dict = {}
        for ln in lines:
            # izi ~0,5 km aralıkla sıklaştır
            x, y = xy(ln[:, 1], ln[:, 0])
            L = np.r_[0, np.cumsum(np.hypot(np.diff(x), np.diff(y)))]
            if L[-1] == 0:
                continue
            tt = np.linspace(0, L[-1], max(2, int(L[-1] / 0.5) + 1))
            q = np.column_stack([np.interp(tt, L, x), np.interp(tt, L, y)])
            dq, _ = cKDTree(q).query(P, distance_upper_bound=TDFH_KM)
            near = np.isfinite(dq)
            hit_pts = np.flatnonzero(near)
            for o in np.unique(owner[hit_pts]):
                cnt[o] = cnt.get(o, set()) | set(hit_pts[owner[hit_pts] == o].tolist())
        # parçanın noktalarının en az yarısı izlere 3 km içinde olmalı
        n_pts = np.bincount(owner, minlength=len(sec.coords))
        hits = {o for o, pts in cnt.items() if len(pts) >= 0.5 * n_pts[o]}
        if hits:
            out.setdefault(i, set()).update(hits)
    cover = {i: np.array(sorted(hs)) for i, hs in out.items()}
    return cover


# ------------------------------------------------------------------ kırık geçmişi örnekleri
def sample_ruptures(sec: Sections, ev: pd.DataFrame, tdfh: dict, K: int, rng) -> list:
    """Her olay için K örnekte kırılan parça dizileri: liste[olay] = liste[k] = np.ndarray."""
    df = sec.df
    S = len(df)
    mx, my = xy(df["mid_lat"].to_numpy(), df["mid_lon"].to_numpy())
    tree = cKDTree(np.column_stack([mx, my]))
    out = []
    for i, e in ev.iterrows():
        mags = e["mag"] + rng.normal(0, e["mag_err"], K)
        ex, ey = xy(e["latitude"], e["longitude"])
        dx = rng.normal(0, e["horiz_err_km"] / np.sqrt(2), (K, 2))
        Lr = 10 ** (-3.22 + 0.69 * mags + rng.normal(0, 0.22, K))
        per = []
        fixed = tdfh.get(i)
        for k in range(K):
            if mags[k] < e["thr"]:
                per.append(np.empty(0, int))
                continue
            if fixed is not None and len(fixed):
                per.append(fixed)
                continue
            px, py = ex + dx[k, 0], ey + dx[k, 1]
            cand = tree.query_ball_point([px, py], SEED_KM + SEC_KM)
            if not cand:
                per.append(np.empty(0, int))
                continue
            cand = np.array(cand)
            d = np.array([point_to_polyline_km(
                (py / 111.195 + LAT0), (px / KX + LON0), sec.coords[c])[0] for c in cand])
            if d.min() > SEED_KM:
                per.append(np.empty(0, int))
                continue
            seed = cand[np.argmin(d)]
            half = Lr[k] / 2
            near = np.flatnonzero(sec.dist[seed] <= half)
            w = df["len_km"].to_numpy()[near]
            centre = rng.choice(near, p=w / w.sum())
            per.append(np.flatnonzero(sec.dist[centre] <= half))
        out.append(per)
    return out


# ------------------------------------------------------------------ parçacık durumu
@dataclass
class State:
    mu: np.ndarray        # (G, S, K)
    alpha: np.ndarray     # (G,)
    last: np.ndarray      # (G, S, K) son kırılma yılı
    ll: np.ndarray        # (G, S, K) birikmiş olabilirlik (olay terimleri − log S(e0))
    logprior_g: np.ndarray
    grid: list = field(default_factory=list)
    ev_acc: np.ndarray | None = None   # (G,) ortak ağırlıklandırılmış kümelerin birikmiş log kanıtı
    ess: list = field(default_factory=list)  # (yıl, ortalama etkin örnek oranı) kayıtları
    ref_rate: np.ndarray | None = None  # (S,) sabit başvuru hızı: öncül ortalaması E[1/μ] (ızgara ve örnekten bağımsız)


def init_state(sec: Sections, K: int, rng) -> State:
    df = sec.df
    S = len(df)
    v = df["v"].to_numpy()
    vmin, vmax = df["v_min"].to_numpy(), df["v_max"].to_numpy()
    has = np.isfinite(vmin) & np.isfinite(vmax) & (vmax > vmin)
    u = rng.random((S, K))
    vs = np.where(has[:, None], vmin[:, None] + u * (vmax - vmin)[:, None],
                  v[:, None] * np.exp(rng.normal(0, 0.3, (S, K))))
    vs = np.maximum(vs, 0.1)
    eps_s = rng.normal(0, EPS_S_SD, (S, K))
    ad = df["AD_kar"].to_numpy()[:, None]
    grid = [(a, eg) for a in ALPHAS for eg in EPS_G]
    G = len(grid)
    mu = np.empty((G, S, K))
    alpha = np.empty(G)
    last = np.empty((G, S, K))
    ll = np.empty((G, S, K))
    ufw = rng.random((S, K))
    tables = {a: forward_recurrence_table(a) for a in ALPHAS}
    logprior = np.empty(G)
    for g, (a, eg) in enumerate(grid):
        mu[g] = ad * np.exp(eg + eps_s) / (vs * 1e-3)
        alpha[g] = a
        x, Gc = tables[a]
        e0 = np.interp(ufw, Gc, x) * mu[g]
        last[g] = T_C - e0
        ll[g] = -bpt_logS(e0, mu[g], a)
        logprior[g] = -0.5 * (eg / EPS_G_SD) ** 2
    logprior -= logsumexp(logprior)
    ref = np.einsum("g,gsk->s", np.exp(logprior), 1.0 / mu) / K
    return State(mu, alpha, last, ll, logprior, grid, ev_acc=np.zeros(G), ref_rate=ref)


def apply_event(st: State, year: float, rupt_k: list):
    """Bir olayın örnek başına kırılan parçalarını işle (yalnız olay olduktan sonra)."""
    a = st.alpha[:, None]
    for k, ss in enumerate(rupt_k):
        if len(ss) == 0:
            continue
        dt = year - st.last[:, ss, k]
        st.ll[:, ss, k] += bpt_logpdf(np.maximum(dt, 0.05), st.mu[:, ss, k], a)
        st.last[:, ss, k] = year


def _systematic(logw: np.ndarray, rng) -> np.ndarray:
    """(G, K) log ağırlıklardan satır başına sistematik yeniden örnekleme indeksleri."""
    G, K = logw.shape
    w = np.exp(logw - logsumexp(logw, axis=1, keepdims=True))
    c = np.cumsum(w, axis=1)
    c[:, -1] = 1.0
    u = (rng.random((G, 1)) + np.arange(K)[None, :]) / K
    return np.stack([np.searchsorted(c[g], u[g]) for g in range(G)]).clip(0, K - 1)


def apply_event_fixed(st: State, year: float, rupt_k: list, rng, joint: bool = True, norm: str = "ref"):
    """Düzeltilmiş olay güncellemesi (docs/onkayit_fay_hafizasi_duzeltme.md, bölüm 2 ve sapma 1).

    norm: kırılan örneğin olay teriminin ölçeği.
      "ref": f(Δt) / r_s, r_s = parçanın sabit başvuru hızı (öncül ortalaması E[1/μ]); geçerli önem
             ağırlığı, μ'ye yanlılık getirmez (sapma 1, sentetik doğrulamadan sonra).
      "mu":  f(Δt)·μ (ön kayıttaki ilk düzeltme; μ'yü uzun tarafa iter, sentetik dünyada yanlı çıktı).
      "none": f(Δt) (PR #24).
    joint: depremin dokunduğu parça kümesi A ortak ağırlıkla yeniden örneklenir (Boyen-Koller).
    joint=False ve norm="none" PR #24'teki (hatalı) güncellemeyle aynıdır.
    """
    K = len(rupt_k)
    nonempty = [ss for ss in rupt_k if len(ss)]
    if not nonempty:
        return
    A = np.unique(np.concatenate(nonempty))
    pos = {s: j for j, s in enumerate(A)}
    R = np.zeros((len(A), K), bool)
    for k, ss in enumerate(rupt_k):
        if len(ss):
            R[[pos[s] for s in ss], k] = True
    a = st.alpha[:, None, None]
    last = st.last[:, A, :]
    mu = st.mu[:, A, :]
    ll = st.ll[:, A, :]
    dt = year - last
    ev_term = bpt_logpdf(np.maximum(dt, 0.05), mu, a)
    if norm == "mu":
        ev_term = ev_term + np.log(mu)
    elif norm == "ref":
        ev_term = ev_term - np.log(st.ref_rate[A])[None, :, None]
    Rb = R[None]
    if not joint:
        st.ll[:, A, :] = np.where(Rb, ll + ev_term, ll)
        st.last[:, A, :] = np.where(Rb, year, last)
        return
    logS = bpt_logS(np.maximum(dt, 1e-6), mu, a)
    full = ll + np.where(Rb, ev_term, logS)            # (G, |A|, K)
    W = full.sum(1)                                    # (G, K) ortak log ağırlık
    st.ev_acc += logsumexp(W, axis=1) - np.log(K)
    wn = np.exp(W - logsumexp(W, axis=1, keepdims=True))
    st.ess.append((year, float((1.0 / (wn ** 2).sum(1)).mean() / K)))
    idx = _systematic(W, rng)                          # (G, K)
    new_last = np.where(Rb, year, last)
    gi = np.arange(len(st.alpha))[:, None, None]
    ai = np.arange(len(A))[None, :, None]
    new_last = new_last[gi, ai, idx[:, None, :]]
    new_mu = mu[gi, ai, idx[:, None, :]]
    st.last[:, A, :] = new_last
    st.mu[:, A, :] = new_mu
    # eşit ağırlık: y anındaki tam ağırlık (ll + log S(y − son)) sıfır
    st.ll[:, A, :] = -bpt_logS(np.maximum(year - new_last, 1e-6), new_mu, a)


def forecast_year(st: State, Y: float) -> dict:
    """Y yılı için parça başına kırılma olasılıkları.

    Dönen: pR (ağırlıklı, birincil), pR0 (yalnız öncül, ağırlıksız), pP (hafızasız, ağırlıklı ızgara),
    pP0 (hafızasız, öncül ızgara), wg (ızgara ağırlıkları).
    """
    G, S, K = st.mu.shape
    pR_g = np.empty((G, S))
    pR0_g = np.empty((G, S))
    pP_g = np.empty((G, S))
    m_gs = np.empty((G, S))
    for g in range(G):
        a = st.alpha[g]
        t = np.maximum(Y - st.last[g], 1e-3)
        logS = bpt_logS(t, st.mu[g], a)
        h = -np.expm1(bpt_logS(t + 1.0, st.mu[g], a) - logS)
        lw = st.ll[g] + logS
        lse = logsumexp(lw, axis=1, keepdims=True)
        m_gs[g] = lse[:, 0] - np.log(K)
        w = np.exp(lw - lse)
        pR_g[g] = (w * h).sum(1)
        pR0_g[g] = h.mean(1)
        pP_g[g] = (-np.expm1(-1.0 / st.mu[g])).mean(1)
    acc = st.ev_acc if st.ev_acc is not None else 0.0
    lg = st.logprior_g + TAU * (m_gs.sum(1) + acc)
    wg = np.exp(lg - logsumexp(lg))
    w0 = np.exp(st.logprior_g)
    return {"pR": wg @ pR_g, "pR0": w0 @ pR0_g, "pP": wg @ pP_g, "pP0": w0 @ pP_g, "wg": wg}


def multi_year_prob(st: State, Y: float, H: float, weighted: bool = True):
    """[Y, Y+H) içinde parçanın kırılma olasılığı (koşullu BPT), ızgara ve örnek ağırlıklı."""
    G, S, K = st.mu.shape
    out = np.empty((G, S))
    m_gs = np.empty((G, S))
    for g in range(G):
        a = st.alpha[g]
        t = np.maximum(Y - st.last[g], 1e-3)
        logS = bpt_logS(t, st.mu[g], a)
        pH = -np.expm1(bpt_logS(t + H, st.mu[g], a) - logS)
        lw = st.ll[g] + logS
        m_gs[g] = logsumexp(lw, axis=1) - np.log(K)
        w = np.exp(lw - logsumexp(lw, axis=1, keepdims=True)) if weighted else np.full((S, K), 1.0 / K)
        out[g] = (w * pH).sum(1)
    acc = st.ev_acc if st.ev_acc is not None else 0.0
    lg = st.logprior_g + (TAU * (m_gs.sum(1) + acc) if weighted else 0)
    wg = np.exp(lg - logsumexp(lg))
    poisson = np.stack([(-np.expm1(-H / st.mu[g])).mean(1) for g in range(G)])
    return wg @ out, wg @ poisson, wg
