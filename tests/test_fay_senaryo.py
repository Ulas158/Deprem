import numpy as np
import pandas as pd

from deprem import fay_senaryo as fsn


def _sahte_parcalar():
    lon = np.arange(26.05, 30.65, 0.1)
    fid = np.where(lon < 28.05, "ME_TRCS996", np.where(lon < 29.25, "ME_TRCS013", "ME_TRCS012"))
    return pd.DataFrame({"fault_id": fid, "v": 20.0, "mid_lon": lon, "mid_lat": 40.8, "len_km": 8.5})


def test_istanbul_senaryolari_agirlik():
    a = fsn.senaryo_tablosu("istanbul_1766")
    b = fsn.senaryo_tablosu("istanbul_1894")
    for s in (a, b, fsn.senaryo_tablosu("karma")):
        assert np.allclose(s.groupby("olay_id")["agirlik"].sum(), 1.0)
    a94 = a[a["olay_id"] == "1894"].set_index("senaryo")["agirlik"]
    b94 = b[b["olay_id"] == "1894"].set_index("senaryo")["agirlik"]
    assert a94["B"] == 0 and b94["B"] == 1


def test_kirik_ornekleri_kesim_icinde():
    df = _sahte_parcalar()
    kod = fsn.ana_fay_parcalari(df)
    assert set(kod.unique()) == {"SAR", "GAN", "TEK", "BYK", "OYK", "ADA", "IZM", "IZD"}
    s = fsn.senaryo_tablosu("istanbul_1894")
    out, kayit = fsn.senaryo_kiriklari(df, s, 50, np.random.default_rng(0))
    oyk = set(kod.index[kod == "OYK"])
    ada_oyk = set(kod.index[kod.isin(["ADA", "OYK"])])
    for ss in out["1894"]:
        assert len(ss) and set(ss) <= ada_oyk
    # 1766'dan beri senaryosunda 1894 OYK'ye hiç dokunmaz
    out2, _ = fsn.senaryo_kiriklari(df, fsn.senaryo_tablosu("istanbul_1766"), 200, np.random.default_rng(1))
    assert all(not (set(ss) & oyk) for ss in out2["1894"])
    # CGN seçen örnekler boş
    assert any(len(ss) == 0 for ss in out2["1894"])
