import numpy as np

from deprem import insar_zaman as iz


def test_window_velocity_only_inside_and_past():
    # 12 günlük zincir, 10 mm/yıl sabit hız; t=400'den sonra büyük sıçrama
    t1 = np.arange(0, 600, 12)
    t2 = t1 + 12
    d = (t2 - t1)[:, None] / 365.25 * 10.0
    d[t2 > 400] += 500.0
    fr = iz.Frame("x", d.astype(float), t1, t2, np.zeros(1), np.zeros(1))
    v, n, _ = iz.window_velocity(fr, np.array([400]), 60, 1)
    assert np.isclose(v[0, 0], 10.0) and n[0, 0] >= 3   # sıçrama görülmez
