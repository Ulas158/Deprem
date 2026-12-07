import numpy as np

from deprem import gps_zaman as gz


def test_trailing_slope_uses_only_past():
    r = np.full(200, np.nan)
    r[:100] = np.arange(100) / 365.25  # 1 mm/yıl
    r[100:] = 1000.0                   # t=100 ve sonrası büyük sıçrama
    s = gz.trailing_slope(r)
    assert np.isclose(s[100], 1.0)     # t=100 değeri yalnız 40..99 günlerini görür


def test_causal_z_reference_excludes_recent():
    rng = np.random.default_rng(0)
    v = rng.normal(0, 1, 2000)
    v[1500:] += 50
    z = gz.causal_z(v)
    assert z[1500] > 20  # referans [t-1095, t-61] sıçramayı içermez


def test_rank_and_shift_null():
    rng = np.random.default_rng(1)
    series = [rng.normal(size=3000) for _ in range(40)]
    days = rng.integers(100, 2900, 40)
    r = gz.shift_test(series, days, 0, 2999, n_perm=200)
    assert r["n"] == 40 and 0 <= r["p_kaydirma"] <= 1
