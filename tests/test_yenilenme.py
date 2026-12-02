import numpy as np
import pytest

from deprem import yenilenme as yn


@pytest.mark.parametrize("model", ["bpt", "lognormal", "weibull"])
@pytest.mark.parametrize("alfa", [0.3, 0.5, 0.9])
def test_dagilim_ortalama_ve_cov(model, alfa):
    d = yn._dist(model, alfa)
    assert d.mean() == pytest.approx(1.0, rel=1e-3)
    assert d.std() == pytest.approx(alfa, rel=1e-2)


@pytest.mark.parametrize("model", ["bpt", "lognormal", "weibull"])
def test_G_sifirda_bir(model):
    assert np.exp(yn.logG(model, 0.5, 0.0)) == pytest.approx(1.0, rel=1e-3)


def test_poisson_hafizasiz():
    p1 = yn.kosullu("poisson", 0.5, np.array([10.0, 500.0]), 30.0, np.array([200.0, 200.0]))
    assert np.allclose(p1, 1 - np.exp(-30 / 200))


def test_bpt_hafizali_artar():
    e = np.array([20.0, 150.0, 300.0])
    p = yn.kosullu("bpt", 0.5, e, 30.0, np.full(3, 200.0))
    assert p[0] < p[1] < p[2]


def test_acik_aralik_poisson_ile_ayni_uzun_vadede():
    # durağan süreçte açık aralık, ilk yıl için ortalama hıza yakın
    p = yn.kosullu("bpt", 0.5, np.array([0.0]), 1.0, np.array([200.0]), acik=np.array([True]))
    assert p[0] == pytest.approx(1 / 200, rel=0.05)


def test_gecmis_ve_son_kirilma():
    rng = np.random.default_rng(0)
    g = yn.gecmis_ornekle(500, rng)
    son = g.son_kirilma(2026.0)
    assert np.all(son[:, yn.KS["IZM"]] == 1999)
    assert np.all(son[:, yn.KS["OYK"]] >= 1766)
    assert np.all(np.isnan(g.son_kirilma(1600.0)[:, yn.KS["IZD"]]))


def test_geriye_donuk_ll_sonlu():
    rng = np.random.default_rng(1)
    g = yn.gecmis_ornekle(20, rng)
    mu = yn.mu_kayma(20, rng)
    for m in ("poisson", "bpt"):
        assert np.all(np.isfinite(yn.geriye_donuk_LL(g, mu, m, 0.5)))
