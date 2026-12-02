import numpy as np

from deprem import marmara_yillik as my


def test_rs_gain_steady_state():
    g = my.rs_gain(np.zeros((1, 3)), np.array([1990.5]), np.arange(1991, 1995))
    assert np.allclose(g, 1.0)


def test_rs_gain_step_decays():
    d = np.array([[0.1, -0.1]])
    g = my.rs_gain(d, np.array([2000.5]), np.arange(2000, 2030))
    assert np.allclose(g[0], 1.0)                 # adım tahmin yılından sonra: etkisiz
    assert g[1, 0] > 1.5 and g[1, 1] < 0.5        # artış hızı yükseltir, azalış düşürür
    assert abs(g[-1, 0] - 1) < 0.01               # artış t_a ölçeğinde söner
    assert g[-1, 1] < 1                           # gölge daha uzun sürer (ΔCFF/τ̇ = 10 yıl)


def test_cells_cover_box():
    c = my.make_cells(my.BOX_TEST)
    assert len(c) == 20 * 55
    i = my.cell_index([40.75], [29.97], c)
    assert i[0] >= 0 and abs(c.loc[i[0], "lat"] - 40.75) < 0.05
