import numpy as np
from scipy import integrate

from deprem import fault_memory as fm


def test_bpt_cdf_matches_pdf_integral():
    mu, a = 250.0, 0.5
    for t in (50.0, 250.0, 600.0):
        F = 1 - np.exp(fm.bpt_logS(t, mu, a))
        I = integrate.quad(lambda s: np.exp(fm.bpt_logpdf(s, mu, a)), 0, t)[0]
        assert abs(F - I) < 1e-6


def test_bpt_hazard_limit():
    mu, a = 200.0, 0.5
    h = fm.bpt_year_prob(5000.0, mu, a)
    assert abs(h - 1 / (2 * a ** 2 * mu)) < 1e-3


def test_forward_recurrence_mean():
    # ileri-bekleme dağılımının ortalaması: E[T²]/(2E[T]) = (1 + α²)/2 (μ = 1)
    a = 0.5
    x, G = fm.forward_recurrence_table(a)
    m = np.trapezoid(1 - G, x)
    assert abs(m - (1 + a ** 2) / 2) < 0.02


def test_wells_coppersmith():
    assert abs(fm.m_from_srl(100.0) - 7.40) < 0.01
    assert 40 < fm.srl_from_m(7.0) < 50
