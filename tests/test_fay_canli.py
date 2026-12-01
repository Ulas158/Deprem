import numpy as np
import pandas as pd

from deprem import fay_canli as fc


def test_pencereler():
    w = fc.month_windows(n=3)
    assert w[0] == (pd.Timestamp("2026-12-02", tz="UTC"), pd.Timestamp("2027-01-01", tz="UTC"))
    assert w[1] == (pd.Timestamp("2027-01-01", tz="UTC"), pd.Timestamp("2027-02-01", tz="UTC"))
    # 1 Aralık 2026 akşamı verilen tahmin ilk pencere içindir; ay içinde verilen bir sonraki ay içindir
    assert fc.window_for(pd.Timestamp("2026-12-01T21:00", tz="UTC"))[0] == w[0][0]
    assert fc.window_for(pd.Timestamp("2026-12-20T05:00", tz="UTC"))[0] == w[1][0]


def _ag(src, rows):
    return pd.DataFrame([{"time": pd.Timestamp(t, tz="UTC"), "latitude": la, "longitude": lo, "depth_km": 10.0,
                          "mag": m, "mag_type": "mw", "source": src} for t, la, lo, m in rows])


def test_capraz_kontrol():
    fr = {"afad": _ag("afad", [("2027-01-05T10:00:00", 40.8, 29.0, 6.6), ("2027-02-01T00:00:00", 38.0, 40.0, 5.1)]),
          "emsc": _ag("emsc", [("2027-01-05T10:00:04", 40.85, 29.05, 6.7)]),
          "usgs": _ag("usgs", [("2027-01-05T10:00:02", 40.7, 29.1, 6.8)])}
    c = fc.cross_check(fr, 5.0)
    assert len(c) == 2
    big = c.iloc[0]
    assert big["kurum_sayisi"] == 3 and abs(big["mag"] - 6.7) < 1e-9 and big["latitude"] == 40.8
    assert c.iloc[1]["kurum_sayisi"] == 1          # tek kurum: değerlendirmede sayılmaz


def test_benzetim_p_degeri():
    rng = np.random.default_rng(0)
    le = rng.uniform(0.001, 0.01, 500)
    lm = le * 1.0
    n0 = np.zeros(500)
    n0[[3, 70]] = 1
    # özdeş modeller: p ≈ 1; olay yoksa p tanımsız
    assert fc.sim_p_value(lm, le, n0, n_sim=500) > 0.9
    assert np.isnan(fc.sim_p_value(lm, le, np.zeros(500)))
    # model olayların olduğu birimlerde 20 kat yüksek: küçük p
    lm = le.copy()
    lm[:5] *= 20
    n = np.zeros(500)
    n[:5] = 1
    llr = fc.pois_llr(n, lm, le)
    assert llr > 0 and fc.sim_p_value(lm, le, n, n_sim=2000) < 0.01


def test_karar():
    assert fc.decide(0.1, 0.01, 3).startswith("kararsız")
    assert fc.decide(-0.1, 0.9, 6) == "desteklenmedi"
    assert fc.decide(0.1, 0.01, 6) == "destekleniyor"
    assert fc.decide(0.1, 0.2, 6) == "kararsız"


def test_hucre():
    cells = fc.make_cells()
    i = fc.cell_of(cells["lat"].to_numpy(), cells["lon"].to_numpy())
    assert (i == np.arange(len(cells))).all()
    assert fc.cell_of([39.0], [28.0])[0] == -1
