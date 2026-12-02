import numpy as np

from deprem import ileri_sinama as isn
from deprem import yenilenme as yn


def test_hizli_h_dogru():
    rng = np.random.default_rng(0)
    mu = yn.mu_kayma(300, rng)
    last = np.where(rng.random(mu.shape) < 0.3, np.nan, rng.uniform(1500, 1990, mu.shape))
    for a in isn.ALFALAR:
        h1 = isn.yillik_h("bpt", a, last, 2000, mu)
        h0 = isn.yillik_h("bpt", a, last, 2000, mu, hizli=False)
        assert np.max(np.abs(np.log(h1) - np.log(h0))) < 1e-3


def test_yalniz_gecmis_kullanilir():
    """t yılının tahmini t ve sonrasındaki depremlerden etkilenmemeli."""
    rng = np.random.default_rng(1)
    mu = yn.mu_kayma(200, rng)
    R = np.zeros((1, len(yn.KESIMLER), len(yn.YILLAR)), bool)
    R[0, 4, 100] = True
    R2 = R.copy()
    R2[0, 2, 300] = True
    a = isn.sirali(R, mu, "bpt", isn.ALFALAR, isn.ALFA_ONSEL)
    b = isn.sirali(R2, mu, "bpt", isn.ALFALAR, isn.ALFA_ONSEL)
    assert np.allclose(a["p_bolge"][:301], b["p_bolge"][:301])
    assert not np.allclose(a["p_bolge"][301:], b["p_bolge"][301:])


def test_sirali_puan_marjinal_olabilirlik():
    """Kesim düzeyi sıralı puanların toplamı = ln Z (zincir kuralı)."""
    rng = np.random.default_rng(2)
    g = yn.gecmis_ornekle(300, rng)
    mu = yn.mu_kayma(300, rng)
    o = isn.sirali(g.R, mu, "bpt", (0.5,))
    lz = yn.logmeanexp(yn.geriye_donuk_LL(g, mu, "bpt", 0.5))
    assert abs(o["ll_kesim_yil"].sum() - lz) < 0.05


def test_poisson_bolge_sabit_mu_ile():
    mu = np.full((1, len(yn.KESIMLER)), 300.0)
    R = np.zeros((1, len(yn.KESIMLER), len(yn.YILLAR)), bool)
    o = isn.sirali(R, mu, "poisson")
    beklenen = 1 - np.exp(-len(yn.KESIMLER) / 300.0)
    assert np.allclose(o["p_bolge"], beklenen, rtol=1e-6)


def test_binom():
    assert abs(isn.binom_tek_yonlu(8, 8) - 1 / 256) < 1e-12
    assert abs(isn.binom_tek_yonlu(0, 8) - 1.0) < 1e-12
