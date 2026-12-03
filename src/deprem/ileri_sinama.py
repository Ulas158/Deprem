"""Marmara'da üç modelin ileriye doğru (adım adım) sınanması, 1500-2025.

Ön kayıt: ``docs/onkayit_ileri_sinama.md`` (sonuçlardan önce işlendi). Rapor: ``reports/ileri_sinama.md``.

Her yıl başında model yalnız o yıla kadarki depremleri bilir; parametre ağırlıkları (μ, α, geçmiş
senaryosu) o yıla kadarki kesim düzeyi log olabilirlikle güncellenir. Bu, sıralı Bayesçi tahmindir:
her yılın tahmini, önceki yılların verisiyle güncellenmiş sonsal üzerinden ortalamadır.
"""

from __future__ import annotations

from functools import lru_cache

import numpy as np
from scipy.special import logsumexp

from . import yenilenme as yn

ALFALAR = (0.3, 0.5, 0.7, 0.9)
ALFA_ONSEL = np.array([0.15, 0.40, 0.30, 0.15])
KIRP = 1e-6
ESIK_LL = 2.3


def bolge_sonucu(R: np.ndarray) -> np.ndarray:
    """(S, Y) ya da (J, S, Y) kırılma matrisinden yıllık 'en az bir kesim kırıldı' (Y,)."""
    if R.ndim == 3:
        R = R[0]
    return R.any(0)


_XT = np.linspace(0.0, 25.0, 250_001)


@lru_cache(maxsize=None)
def _logS_tablo(model: str, alfa: float):
    ls = yn.logS(model, alfa, _XT)
    h_inf = max((ls[-2] - ls[-1]) / (_XT[1] - _XT[0]), 1e-6)
    return ls, h_inf


def _esit_interp(x, grid, tab):
    """Eşit aralıklı ızgarada doğrusal ara değer (np.interp'ten hızlı)."""
    dx = grid[1] - grid[0]
    u = np.clip(x, grid[0], grid[-1]) / dx
    i = np.minimum(u.astype(np.int64), len(grid) - 2)
    f = u - i
    return tab[i] * (1 - f) + tab[i + 1] * f


def _logS_hizli(model: str, alfa: float, x):
    ls, h_inf = _logS_tablo(model, float(alfa))
    xm = _XT[-1]
    return np.where(x > xm, ls[-1] - h_inf * (x - xm), _esit_interp(x, _XT, ls))


def _logG_hizli(model: str, alfa: float, x):
    lg, h_inf = yn._logG_tablo(model, float(alfa))
    xm = yn._XG[-1]
    x = np.maximum(x, 0.0)
    return np.where(x > xm, lg[-1] - h_inf * (x - xm), _esit_interp(x, yn._XG, lg))


def yillik_h(model: str, alfa: float, last: np.ndarray, y: int, mu: np.ndarray, hizli: bool = True) -> np.ndarray:
    """1 yıllık koşullu kırılma olasılığı (yenilenme.kosullu ile aynı; BPT için tablo ile hızlı)."""
    acik = np.isnan(last)
    e = np.where(acik, y - yn.T_BASLA, y - last)
    if model == "poisson" or not hizli:
        h = yn.kosullu(model, alfa, e, 1.0, mu, acik=acik)
    else:
        x0, x1 = e / mu, (e + 1.0) / mu
        r = _logS_hizli(model, alfa, x1) - _logS_hizli(model, alfa, x0)
        if np.any(acik):
            ra = _logG_hizli(model, alfa, x1) - _logG_hizli(model, alfa, x0)
            r = np.where(acik, ra, r)
        h = -np.expm1(np.minimum(r, 0.0))
    return np.clip(h, 1e-12, 1 - 1e-12)


def sirali(R: np.ndarray, mu: np.ndarray, model: str, alfalar=(None,), alfa_onsel=None):
    """Sıralı (ileriye doğru) tahmin.

    R: (J, S, Y) kırılma geçmişi örnekleri (ya da (1, S, Y) tek geçmiş, J örneğe yayınlanır).
    mu: (J, S).
    Dönen: dict(p_bolge (Y,), ll_kesim_yil (Y,), alfa_agirlik (Y, A)).
      p_bolge[t]: t yılı için, yalnız < t bilgisiyle bölge olasılığı.
      ll_kesim_yil[t]: kesim düzeyi sıralı tahmin log puanı (t yılı katkısı).
    """
    J, S = mu.shape
    Y = R.shape[-1]
    A = len(alfalar)
    if alfa_onsel is None:
        alfa_onsel = np.full(A, 1.0 / A)
    logw = np.tile(np.log(alfa_onsel)[:, None] - np.log(J), (1, J))  # (A, J)
    last = np.full((A, J, S), np.nan)
    p_bolge = np.empty(Y)
    ll_kesim = np.empty(Y)
    aw = np.empty((Y, A))
    Rj = np.broadcast_to(R, (J,) + R.shape[1:]) if R.shape[0] == 1 else R
    for yi, y in enumerate(yn.YILLAR[:Y]):
        H = np.empty((A, J, S))
        for a, al in enumerate(alfalar):
            H[a] = yillik_h(model, al if al is not None else 0.5, last[a], y, mu)
        wn = np.exp(logw - logsumexp(logw))
        aw[yi] = wn.sum(1)
        pj = -np.expm1(np.log1p(-H).sum(-1))                     # (A, J)
        p_bolge[yi] = float((wn * pj).sum())
        x = Rj[:, :, yi]                                          # (J, S)
        ll = np.where(x[None], np.log(H), np.log1p(-H)).sum(-1)    # (A, J)
        ll_kesim[yi] = float(logsumexp(logw + ll) - logsumexp(logw))
        logw = logw + ll
        last = np.where(x[None], y, last)
    return {"p_bolge": p_bolge, "ll_kesim_yil": ll_kesim, "alfa_agirlik": aw}


def bern_ll(p: np.ndarray, y: np.ndarray) -> np.ndarray:
    p = np.clip(p, KIRP, 1 - KIRP)
    return np.where(y, np.log(p), np.log1p(-p))


def modelleri_calistir(R: np.ndarray, mu: np.ndarray) -> dict:
    """P, R (α öğrenilen) ve R0,5 için sıralı sonuçlar."""
    return {
        "P": sirali(R, mu, "poisson"),
        "R": sirali(R, mu, "bpt", ALFALAR, ALFA_ONSEL),
        "R05": sirali(R, mu, "bpt", (0.5,)),
    }


# ------------------------------------------------------------------ yapay geçmişler
def yapay_dunya(tur: str, rng, mu_onsel_J: int = 1) -> tuple[np.ndarray, float | None]:
    """P ya da R dünyasında tek bir 1500-2025 kesim geçmişi (S, Y)."""
    mu = yn.mu_kayma(1, rng)[0]
    if tur == "P":
        return yn.yapay_gecmis(mu, "poisson", 0.5, rng), None
    a = float(rng.choice(ALFALAR, p=ALFA_ONSEL))
    return yn.yapay_gecmis(mu, "bpt", a, rng), a


def binom_tek_yonlu(k: int, n: int) -> float:
    from scipy.stats import binom
    return float(binom.sf(k - 1, n, 0.5))
