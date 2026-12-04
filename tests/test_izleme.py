import numpy as np
import pandas as pd

from deprem import izleme as iz


def _kat(rows):
    return pd.DataFrame(rows, columns=["evid", "time", "latitude", "longitude", "depth_km", "mag", "author"]).assign(
        time=lambda d: pd.to_datetime(d.time, utc=True))


def test_yinelenen_farkli_ajans():
    k = _kat([["1", "2020-01-01 00:00:00", 40.9, 28.2, 10, 2.0, "AFAD"],
              ["2", "2020-01-01 00:00:05", 40.91, 28.21, 10, 2.1, "ISK"],
              ["3", "2020-01-01 00:00:08", 40.9, 28.2, 10, 1.9, "ISK"],
              ["4", "2020-01-01 00:01:00", 40.9, 28.2, 10, 2.0, "AFAD"]])
    d = iz.yinelenen_ayikla(k)
    assert list(d.evid) == ["2", "3", "4"]


def test_b_ml_gr():
    rng = np.random.default_rng(0)
    m = 2.0 - 0.05 + rng.exponential(1 / (1.0 * np.log(10)), 20000)
    m = np.round(m, 1)
    assert abs(iz.b_ml(m, 2.0) - 1.0) < 0.05


def test_gk_artci():
    k = _kat([["1", "2020-01-01", 40.9, 28.2, 10, 5.5, "ISK"],
              ["2", "2020-01-05", 40.92, 28.22, 10, 3.0, "ISK"],
              ["3", "2021-06-01", 40.92, 28.22, 10, 3.0, "ISK"]])
    assert list(iz.gk_artci(k)) == [False, True, False]


def test_gosterge_gelecege_bakmaz():
    rng = np.random.default_rng(1)
    t = pd.to_datetime("2010-01-01", utc=True) + pd.to_timedelta(np.sort(rng.uniform(0, 3000, 3000)), unit="D")
    k = pd.DataFrame(dict(evid=[str(i) for i in range(3000)], time=t, latitude=40.9 + rng.uniform(0, .1, 3000),
                          longitude=28.2 + rng.uniform(0, .1, 3000), depth_km=10.0,
                          mag=np.round(2.0 + rng.exponential(0.43, 3000), 1), author="ISK"))
    gun = pd.Timestamp("2015-06-01", tz="UTC")
    g1 = iz.gostergeler(k, k.iloc[:0], 2.0, pd.DatetimeIndex([gun]))
    # günden sonraki olayları değiştirmek sonucu değiştirmemeli
    k2 = k.copy()
    k2.loc[k2.time >= gun, "mag"] = 6.0
    g2 = iz.gostergeler(k2, k2.iloc[:0], 2.0, pd.DatetimeIndex([gun]))
    pd.testing.assert_frame_equal(g1, g2)


def test_degerlendir():
    gun = pd.date_range("2020-01-01", periods=100, freq="D", tz="UTC")
    a = pd.DataFrame({c: False for c in ["I1", "I2", "I3", "birlesik"]}, index=gun)
    a.loc[gun[10], "birlesik"] = True
    hed = pd.DataFrame(dict(time=[gun[10] + pd.Timedelta(hours=5)]))
    r = iz.degerlendir(a, hed, gun[0], gun[-1] + pd.Timedelta(days=1))
    assert r["birlesik"]["h"] == 1 and abs(r["birlesik"]["kazanc"] - 100) < 1e-9
