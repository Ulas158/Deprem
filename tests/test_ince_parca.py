import numpy as np
import pandas as pd

from deprem import ince_parca as ip


def _line_atoms(n=60):
    x = np.arange(n, dtype=float)
    a = pd.DataFrame({"x": x, "y": np.zeros(n), "lat": 40.5 + 0 * x, "lon": 28 + x / 85, "ad": "f", "ic": True,
                      "kayma_hizi": 10.0})
    return a


def test_pieces_sizes():
    a = _line_atoms(60)
    _, comp = ip.atom_graph(a)
    assert comp.max() == 0
    for L, k in ((1, 60), (5, 12), (20, 3), ("bilesen", 1)):
        p = ip.make_pieces(a, comp, L)
        assert p.max() + 1 == k
        if L != 1 and L != "bilesen":
            # tek eksenli fayda her parça ardışık atomlardan oluşmalı
            for q in np.unique(p):
                xs = a.x[p == q]
                assert xs.max() - xs.min() + 1 == len(xs)


def test_omori_window_integral():
    from scipy.integrate import quad
    for p in (1.0, 1.2):
        v = ip.omori_window(10.0, 20.0, 3.0, 0.1, p)
        ref = quad(lambda t: (0.1 + t - 3.0) ** -p, 10, 20)[0]
        assert abs(v - ref) < 1e-6


def test_fit_model_recovers_beta():
    """Yapay veri: Λ = μ B exp(β z); fit_model β'yı bulmalı."""
    rng = np.random.default_rng(0)
    nA, nW = 300, 40
    a = pd.DataFrame({"x": np.arange(nA, dtype=float), "y": 0.0, "ic": True})
    B = np.full((nA, nW), 0.02)
    Z = rng.normal(size=(nA, nW))
    lam = B * 3.0 * np.exp(0.7 * Z)
    N = rng.poisson(lam)
    ai, wi = np.nonzero(N)
    ai = np.repeat(ai, N[ai, wi]); wi = np.repeat(wi, N[np.nonzero(N)])

    class Dd:  # asgari Data
        pass
    D = Dd()
    D.ins = np.arange(nA)
    D.tgt_atom = ai
    D.tgt_win = wi
    th, _ = ip.fit_model([B], D, np.ones(nW, bool), Z=[Z], prior=10.0)
    assert abs(th[-1] - 0.7) < 0.1
    assert abs(np.exp(th[0]) - 3.0) < 0.4


def test_bootstrap_gain_sign():
    a = pd.DataFrame({"n": [10] * 8, "ll": np.arange(8.0) + 5})
    b = pd.DataFrame({"n": [10] * 8, "ll": np.arange(8.0)})
    g, lo, hi = ip.bootstrap_gain(a, b, n_boot=500)
    assert abs(g - 0.5) < 1e-12 and lo == hi == 0.5
