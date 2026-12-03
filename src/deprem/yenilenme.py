"""Marmara için kesim bazlı yenilenme ("biriken gerilim") modelleri.

Ön kayıt: ``docs/onkayit_yenilenme.md`` (sonuçlardan önce işlendi). Rapor: ``reports/yenilenme.md``.

Bir fay kesimi büyük bir depremde kırılır, sonra plaka hareketiyle yük yeniden birikir; bir sonraki
kırılmaya kadar geçen süre ortalaması μ, düzensizliği α (değişim katsayısı) olan bir dağılımdan gelir.
Son kırılmadan beri geçen süre biliniyorsa önümüzdeki Δ yıl içinde kırılma olasılığı

    P = 1 − S(e + Δ) / S(e)

olur. Dağılımlar: BPT (ters Gauss), lognormal, Weibull ve karşılaştırma için Poisson (hafızasız).
Hepsi μ ile ölçeklendiği için normalize zaman x = t/μ üzerinde çalışılır.

Kesimler ve tarihsel kırılma senaryoları PR #27'den (``marmara_kirilmalar``) gelir.
"""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import brentq
from scipy.special import gamma as G_fn

from . import marmara_kirilmalar as mk

# ------------------------------------------------------------------ dondurulmuş ayarlar (ön kayıt)
KESIMLER = ("SAR", "GAN", "TEK", "BYK", "OYK", "ADA", "CGN", "IZM", "IZD")
KS = {k: i for i, k in enumerate(KESIMLER)}
DOGRULTU = np.array([k != "CGN" for k in KESIMLER])
T_BASLA = 1500
T_SON = 2025                      # geriye dönük sınamanın son yılı (dahil)
YILLAR = np.arange(T_BASLA, T_SON + 1)
OLAYLAR_DISI = ("1343",)           # kayıt başlangıcından eski

HEDEFLER = {
    "T1_istanbul_cekirdek": ("OYK", "ADA"),
    "T2_istanbul_genis": ("BYK", "OYK", "ADA", "CGN"),
    "T3_ana_fay": ("SAR", "GAN", "TEK", "BYK", "OYK", "ADA", "IZM", "IZD"),
    "T4_marmara_denizi": ("SAR", "GAN", "TEK", "BYK", "OYK", "ADA", "CGN"),
}

V_SS = (15.0, 25.0)       # mm/yıl, doğrultu atımlı kesimler (örnek başına ortak)
D_SS = (2.5, 4.5)         # m, kesim başına
V_CGN = (2.0, 8.0)
D_CGN = (1.0, 2.5)
DSIGMA = (2.0, 5.0)       # MPa, log-tekdüze (saat kayması)

AGAC = {
    "model": {"poisson": 0.25, "bpt": 0.35, "lognormal": 0.20, "weibull": 0.20},
    "alfa": {0.3: 0.15, 0.5: 0.40, 0.7: 0.30, 0.9: 0.15},
    "mu_kaynak": {"kayma": 0.5, "tarihsel": 0.5},
    "gerilme": {"var": 0.5, "yok": 0.5},
    "silivri2025": {"etkisiz": 0.5, "geri_al": 0.5},
    "bagimlilik": {"olay_duzeltmeli": 0.7, "tam": 0.3},
}
# hedefte deprem başına ortalama kesim sayısı (tablo ağırlıklarıyla; ön kayıt sapma 2)
OLAY_K = {"T1_istanbul_cekirdek": 1.442, "T2_istanbul_genis": 1.471, "T3_ana_fay": 2.03, "T4_marmara_denizi": 2.032}
MODELLER = ("poisson", "bpt", "lognormal", "weibull")


# ------------------------------------------------------------------ dağılımlar (normalize zaman)
@lru_cache(maxsize=None)
def weibull_k(alfa: float) -> float:
    """Değişim katsayısı alfa olan Weibull'un biçim parametresi."""
    f = lambda k: G_fn(1 + 2 / k) / G_fn(1 + 1 / k) ** 2 - 1 - alfa ** 2
    return brentq(f, 0.2, 50.0)


def _dist(model: str, alfa: float):
    """Ortalaması 1, değişim katsayısı alfa olan dağılım (scipy dondurulmuş)."""
    if model == "bpt":
        return stats.invgauss(mu=alfa ** 2, scale=1.0 / alfa ** 2)
    if model == "lognormal":
        s = np.sqrt(np.log1p(alfa ** 2))
        return stats.lognorm(s=s, scale=np.exp(-s ** 2 / 2))
    if model == "weibull":
        k = weibull_k(float(alfa))
        return stats.weibull_min(c=k, scale=1.0 / G_fn(1 + 1 / k))
    if model == "poisson":
        return stats.expon(scale=1.0)
    raise ValueError(model)


def logS(model: str, alfa: float, x) -> np.ndarray:
    """ln S(x), x = t/μ."""
    x = np.maximum(np.asarray(x, float), 0.0)
    if model == "poisson":
        return -x
    return _dist(model, alfa).logsf(x)


_XG = np.linspace(0.0, 25.0, 50_001)


@lru_cache(maxsize=None)
def _logG_tablo(model: str, alfa: float):
    """ln G(x), G(x) = ∫_x^∞ S(u) du (ortalama 1 olduğundan G(0) = 1). Kuyruk asimptotik tehlikeyle."""
    ls = logS(model, alfa, _XG)
    s = np.exp(ls)
    dx = _XG[1] - _XG[0]
    # sondaki kuyruk: S(x) ~ S(x_son) exp(-h∞ (x - x_son)); h∞ son aralıktaki tehlike
    h_inf = max((ls[-2] - ls[-1]) / dx, 1e-6)
    tail = s[-1] / h_inf
    cum = np.concatenate([np.cumsum(((s[1:] + s[:-1]) / 2 * dx)[::-1])[::-1], [0.0]]) + tail
    return np.log(np.maximum(cum, 1e-300)), h_inf


def logG(model: str, alfa: float, x) -> np.ndarray:
    x = np.maximum(np.asarray(x, float), 0.0)
    if model == "poisson":
        return -x
    lg, h_inf = _logG_tablo(model, float(alfa))
    xm = _XG[-1]
    out = np.interp(np.minimum(x, xm), _XG, lg)
    return np.where(x > xm, lg[-1] - h_inf * (x - xm), out)


def kosullu(model: str, alfa: float, e, dt, mu, acik=None) -> np.ndarray:
    """Önümüzdeki dt yılda kırılma olasılığı.

    e: son kırılmadan (ya da, ``acik`` doğruysa, kayıt başlangıcından) beri geçen yıl; mu: ortalama tekrar.
    ``acik``: son kırılma kayıt başlangıcından önce, bilinmiyor (durağan sürecin açık aralığı).
    """
    e = np.asarray(e, float)
    mu = np.asarray(mu, float)
    x0, x1 = e / mu, (e + dt) / mu
    if model == "poisson":
        return -np.expm1(-dt / mu) * np.ones_like(x0)
    r = logS(model, alfa, x1) - logS(model, alfa, x0)
    if acik is not None and np.any(acik):
        ra = logG(model, alfa, x1) - logG(model, alfa, x0)
        r = np.where(acik, ra, r)
    return -np.expm1(np.minimum(r, 0.0))


# ------------------------------------------------------------------ tarihsel geçmiş örnekleme
@dataclass
class Gecmis:
    """J örnek × 9 kesim: kırılma yılları listesi yerine yıl dizini matrisi."""
    R: np.ndarray            # (J, S, Y) bool, Y = YILLAR
    secim: pd.DataFrame      # örnek başına olay -> senaryo

    @property
    def J(self):
        return self.R.shape[0]

    def son_kirilma(self, t: float) -> np.ndarray:
        """t'den (hariç) önceki son kırılma yılı; yoksa nan."""
        idx = YILLAR < t
        R = self.R[:, :, idx]
        Y = YILLAR[idx]
        var = R.any(-1)
        last = np.where(var, Y[R.shape[-1] - 1 - np.argmax(R[:, :, ::-1], -1)], np.nan)
        return last

    def sayi(self) -> np.ndarray:
        return self.R.sum(-1)


def senaryolar(tur: str = "karma") -> pd.DataFrame:
    if tur == "karma":
        s = mk.load_senaryolar().copy()
    else:
        from .fay_senaryo import senaryo_tablosu
        s = senaryo_tablosu(tur)
    s = s[~s["olay_id"].isin(OLAYLAR_DISI)].copy()
    s["yil"] = s["tarih"].str[:4].astype(int)
    return s


def gecmis_ornekle(J: int, rng: np.random.Generator, tur: str = "karma") -> Gecmis:
    s = senaryolar(tur)
    R = np.zeros((J, len(KESIMLER), len(YILLAR)), bool)
    secim = {}
    for oid, g in s.groupby("olay_id", sort=False):
        w = g["agirlik"].to_numpy(float)
        w = w / w.sum()
        ch = rng.choice(len(g), size=J, p=w)
        secim[oid] = g["senaryo"].to_numpy()[ch]
        yi = int(g["yil"].iloc[0]) - T_BASLA
        for c in range(len(g)):
            m = ch == c
            for p in g["parca_listesi"].iloc[c]:
                R[m, KS[p], yi] = True
    return Gecmis(R, pd.DataFrame(secim))


# ------------------------------------------------------------------ tekrar süresi
def mu_kayma(J: int, rng) -> np.ndarray:
    V = rng.uniform(*V_SS, size=(J, 1))
    D = rng.uniform(*D_SS, size=(J, len(KESIMLER)))
    mu = D / V * 1000.0
    c = KS["CGN"]
    mu[:, c] = rng.uniform(*D_CGN, size=J) / rng.uniform(*V_CGN, size=J) * 1000.0
    return mu


def mu_tarihsel(gec: Gecmis, rng) -> np.ndarray:
    n = gec.sayi()
    lam = rng.gamma(n + 0.5, 1.0 / len(YILLAR))
    return 1.0 / lam


# ------------------------------------------------------------------ geriye dönük puan
def geriye_donuk_LL(gec: Gecmis, mu: np.ndarray, model: str, alfa: float,
                     kesim_maske: np.ndarray | None = None, yil_kaydet: bool = False):
    """1500-2025 yıllık 1 yıllık olasılıklarla log olabilirlik, örnek başına (J,).

    Her yıl y için yalnız y'den önceki kırılmalar bilinir; kırılma yoksa açık aralık (1500'den beri).
    """
    _, S, Y = gec.R.shape
    J = max(gec.R.shape[0], mu.shape[0])
    last = np.full((J, S), np.nan)
    LL = np.zeros(J)
    km = np.ones(S, bool) if kesim_maske is None else kesim_maske
    yil_katki = np.zeros((J, Y)) if yil_kaydet else None
    for yi, y in enumerate(YILLAR):
        acik = np.isnan(last)
        e = np.where(acik, y - T_BASLA, y - last)
        h = kosullu(model, alfa, e, 1.0, mu, acik=acik)
        h = np.clip(h, 1e-12, 1 - 1e-12)
        x = gec.R[:, :, yi]
        ll = np.where(x, np.log(h), np.log1p(-h))
        katki = (ll * km).sum(1)
        LL += katki
        if yil_kaydet:
            yil_katki[:, yi] = katki
        last = np.where(x, y, last)
    return (LL, yil_katki) if yil_kaydet else LL


def logmeanexp(a, axis=None):
    a = np.asarray(a, float)
    m = np.max(a, axis=axis, keepdims=True)
    out = m + np.log(np.mean(np.exp(a - m), axis=axis, keepdims=True))
    return np.squeeze(out, axis=axis) if axis is not None else float(out.squeeze())


# ------------------------------------------------------------------ yapay geçmiş (güç analizi)
def yapay_gecmis(mu: np.ndarray, model: str, alfa: float, rng, t0: float = 0.0) -> np.ndarray:
    """Her kesim bağımsız yenilenme süreci (t0'dan başlar); 1500-2025 yıllık kırılma matrisi (S, Y)."""
    S = len(mu)
    R = np.zeros((S, len(YILLAR)), bool)
    for s in range(S):
        if model == "poisson":
            d = stats.expon(scale=1.0)
        else:
            d = _dist(model, alfa)
        t = t0
        # ilk aralık da aynı dağılımdan: 0. yılda kırılma varsayımı, 1500'e kadar 1500 yıl yanma süresi
        while True:
            t += float(d.rvs(random_state=rng)) * mu[s]
            if t >= T_SON + 1:
                break
            if t >= T_BASLA:
                R[s, int(np.floor(t)) - T_BASLA] = True
    return R


# ------------------------------------------------------------------ büyüklük ölçeklemesi
def mw_uzunluk(L_km):
    """Wells ve Coppersmith (1994), doğrultu atımlı, yüzey kırığı uzunluğu."""
    return 5.16 + 1.12 * np.log10(L_km)


def m0(mw):
    return 10 ** (1.5 * np.asarray(mw) + 9.1)


# ------------------------------------------------------------------ gerilme saati (1912, 1999)
GERILME_KAYNAKLARI = {
    # olay: (kesim izleri [(lon0, lat0, lon1, lat1)], genişlik km, kayma m)
    "1999": ([(29.05, 40.745, 29.15, 40.72), "IZM", "IZD"], 18.0, 3.5),
    "1912": (["SAR", "GAN", "TEK"], 15.0, 4.0),
}
MU_EFF = 0.4
KIRPMA_MPA = 1.0


def _iz(p, P):
    if isinstance(p, str):
        r = P.set_index("parca").loc[p]
        return float(r.lon0), float(r.lat0), float(r.lon1), float(r.lat1)
    return p


def _dogrultu(lon0, lat0, lon1, lat1):
    dx = (lon1 - lon0) * np.cos(np.radians((lat0 + lat1) / 2))
    dy = lat1 - lat0
    return float(np.degrees(np.arctan2(dx, dy)) % 360)


def kesim_dcff(adim_km: float = 5.0, derinlik_km: float = 10.0) -> pd.DataFrame:
    """1912 ve 1999 kaynaklarının her kesimde (5 km aralıklı, 10 km derinlik) ortalama ΔCFF'si (MPa)."""
    from .faults import coulomb as cb
    from .geo import haversine_km

    P = mk.load_parcalar()
    src_rows = {}
    for olay, (izler, W, slip) in GERILME_KAYNAKLARI.items():
        rows = []
        for p in izler:
            lon0, lat0, lon1, lat1 = _iz(p, P)
            L = float(haversine_km(lat0, lon0, lat1, lon1))
            x, y, z = cb.to_local_m((lat0 + lat1) / 2, (lon0 + lon1) / 2, W / 2)[0]
            rows.append(dict(x_m=float(x), y_m=float(y), z_m=float(z), strike=_dogrultu(lon0, lat0, lon1, lat1),
                             dip=90.0, rake=180.0, L_m=L * 1000, W_m=W * 1000, slip_m=slip))
        src_rows[olay] = pd.DataFrame(rows)
    out = []
    for _, r in P.iterrows():
        L = float(haversine_km(r.lat0, r.lon0, r.lat1, r.lon1))
        n = max(2, int(round(L / adim_km)) + 1)
        f = np.linspace(0, 1, n)
        lon = r.lon0 + f * (r.lon1 - r.lon0)
        lat = r.lat0 + f * (r.lat1 - r.lat0)
        obs = cb.to_local_m(lat, lon, np.full(n, derinlik_km))
        stk = _dogrultu(r.lon0, r.lat0, r.lon1, r.lat1)
        rec = dict(parca=r.parca)
        for olay, src in src_rows.items():
            st = cb.stress_from_sources(obs, src)
            d, _, _ = cb.coulomb_on_receivers(st, np.full(n, stk), np.full(n, 90.0), np.full(n, 180.0), MU_EFF)
            d = np.clip(d / 1e6, -KIRPMA_MPA, KIRPMA_MPA)
            rec[f"dcff_{olay}"] = float(d.mean())
        out.append(rec)
    return pd.DataFrame(out)
