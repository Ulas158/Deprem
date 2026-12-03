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


def _toy_state(K=4, last=1900.0, mu=100.0, a=0.5):
    G, S = 1, 2
    return fm.State(mu=np.full((G, S, K), mu), alpha=np.array([a]), last=np.full((G, S, K), last),
                    ll=np.zeros((G, S, K)), logprior_g=np.zeros(G), grid=[(a, 0.0)], ev_acc=np.zeros(G),
                    ref_rate=np.full(S, 1.0 / mu))


def test_fixed_event_joint_weights_and_evidence():
    from scipy.special import logsumexp
    st = _toy_state()
    rupt = [np.array([0, 1]), np.array([0, 1]), np.empty(0, int), np.empty(0, int)]
    y, mu, a = 2000.0, 100.0, 0.5
    f = fm.bpt_logpdf(100.0, mu, a) + np.log(mu)
    s = fm.bpt_logS(100.0, mu, a)
    W = np.array([2 * f, 2 * f, 2 * s, 2 * s])
    fm.apply_event_fixed(st, y, rupt, np.random.default_rng(0))
    assert abs(st.ev_acc[0] - (logsumexp(W) - np.log(4))) < 1e-9
    # yeniden örnekleme sonrası y anında tam ağırlıklar eşit (sıfır)
    full = st.ll[0] + fm.bpt_logS(np.maximum(y - st.last[0], 1e-6), st.mu[0], a)
    assert np.allclose(full, 0.0, atol=1e-6)
    # iki parça birlikte kopyalanır: aynı örnekte ikisi de kırıldı ya da ikisi de kırılmadı
    assert np.array_equal(st.last[0, 0] == y, st.last[0, 1] == y)


def test_fix_keeps_ruptured_samples():
    # PR #24 hatası: kırıldı diyen örnekler ≈ 1/μ ağırlık alıyordu; düzeltmede hafızasız eşe yakın pay
    a, mu, y = 0.9, 150.0, 2000.0
    K = 2000
    rupt = [np.array([0]) if k % 2 == 0 else np.empty(0, int) for k in range(K)]

    def share(method_fixed):
        st = _toy_state(K=K, last=1800.0, mu=mu, a=a)
        if method_fixed:
            fm.apply_event_fixed(st, y, rupt, np.random.default_rng(1))
        else:
            fm.apply_event(st, y, rupt)
        t = np.maximum(y + 0.5 - st.last[0, 0], 1e-3)
        lw = st.ll[0, 0] + fm.bpt_logS(t, st.mu[0, 0], a)
        w = np.exp(lw - lw.max())
        return w[st.last[0, 0] == y].sum() / w.sum()

    assert share(False) < 0.02
    assert 0.3 < share(True) < 0.7


def test_ref_norm_does_not_favour_long_mu():
    # sabit başvuru hızı: aynı olayda kırılan iki örnekten μ'sü uzun olan ödüllendirilmez (ön kayıttaki μ ölçeği öyle yapıyordu)
    a, y = 0.5, 2000.0
    st = _toy_state(K=2, last=1900.0, mu=100.0, a=a)
    st.mu[0, :, 1] = 400.0
    rupt = [np.array([0, 1]), np.array([0, 1])]
    W = {}
    for norm in ("mu", "ref"):
        s2 = _toy_state(K=2, last=1900.0, mu=100.0, a=a)
        s2.mu[0, :, 1] = 400.0
        ev = s2.ev_acc.copy()
        fm.apply_event_fixed(s2, y, rupt, np.random.default_rng(0), norm=norm)
        W[norm] = s2.ev_acc[0] - ev[0]
    f100 = fm.bpt_logpdf(100.0, 100.0, a)
    f400 = fm.bpt_logpdf(100.0, 400.0, a)
    from scipy.special import logsumexp
    assert abs(W["ref"] - (logsumexp([2 * (f100 + np.log(100)), 2 * (f400 + np.log(100))]) - np.log(2))) < 1e-9
    assert abs(W["mu"] - (logsumexp([2 * (f100 + np.log(100)), 2 * (f400 + np.log(400))]) - np.log(2))) < 1e-9
