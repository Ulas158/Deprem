import numpy as np

from deprem.marmara_kirilmalar import load_parcalar, load_senaryolar, ornekle


def test_veri_tutarli():
    p = load_parcalar()
    s = load_senaryolar()
    assert p["parca"].is_unique
    assert ((p["uzunluk_km"] > 20) & (p["uzunluk_km"] < 80)).all()
    for parcalar in s["parca_listesi"]:
        assert set(parcalar) <= set(p["parca"])
    w = s.groupby("olay_id")["agirlik"].sum()
    assert np.allclose(w, 1.0)
    assert (s["uzunluk_km_min"] <= s["uzunluk_km_max"]).all()
    assert set(s["kanit_gucu"]) <= {"guclu", "orta", "zayif"}
    kaynak = set(__import__("pandas").read_csv(
        __import__("deprem.marmara_kirilmalar", fromlist=["DATA_DIR"]).DATA_DIR / "kaynaklar.csv")["kisa_ad"])
    for k in s["kaynaklar"]:
        assert set(k.split(";")) <= kaynak


def test_ornekle():
    s = load_senaryolar()
    o = ornekle(s, np.random.default_rng(0))
    assert len(o) == s["olay_id"].nunique()
