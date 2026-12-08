"""Haftalık öncü modelinin Türkiye canlı (ileriye dönük) kaydı.

Ön kayıt: docs/onkayit/2026-12-07_haftalik_canli.md. Kayıt: forecasts/haftalik/.

    python scripts/haftalik_canli.py dondur        # (bir kez) model, eşikler, atomlar, katalog geçmişi
    python scripts/haftalik_canli.py tahmin        # sıradaki 7 günlük pencere için alarm listesi
    python scripts/haftalik_canli.py degerlendir   # biten pencereleri puanla
    python scripts/haftalik_canli.py dondur_mekanik   # (bir kez) gölge model: O2 + mekanik gerilme (tur 13)
    python scripts/haftalik_canli.py tahmin_mekanik   # gölge modelin sıradaki pencere tahmini

Model, Kaliforniya sınavını geçen O2'dir (Türkiye'nin yedi bölgesiyle 2003-2025 eğitilmiş); dondurulduktan sonra
değiştirilmez. Alarm: modelin skoru, 2010-2025 Türkiye parça-haftalarında %1 alarm payı veren eşiği aşarsa.
Karşılaştırma: aynı yolla dondurulmuş sabit harita eşiği.
"""

from __future__ import annotations

import argparse
import json
import pickle
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
warnings.filterwarnings("ignore")

from deprem import ince_parca as ip  # noqa: E402
from deprem import iterasyon as it  # noqa: E402
from deprem.catalog.clean import basic_clean, merge_sources, moment_magnitude  # noqa: E402
from deprem.catalog.sources import FetchSpec, fetch  # noqa: E402
from deprem.region import TURKEY  # noqa: E402

KAYIT = ROOT / "forecasts" / "haftalik"
T0 = pd.Timestamp("2003-01-01", tz="UTC")
BOLGELER = ["marmara", "kaf_orta", "bati_anadolu", "orta_anadolu", "akdeniz", "dogu_anadolu", "dogu"]
KAT_MIN_M = 3.0


def regions():
    import oncul
    return {r: oncul.REG[r] for r in BOLGELER}


def static_score(p):
    return p.kendi_uzun.to_numpy() + 0.01 * p.komsu_uzun.to_numpy()


def dondur():
    import oncul
    KAYIT.mkdir(parents=True, exist_ok=True)
    p = oncul.load(BOLGELER)
    cols = oncul.base_short(p)
    from sklearn.ensemble import HistGradientBoostingRegressor
    kw = dict(max_depth=2, learning_rate=0.03, max_iter=150, min_samples_leaf=2000, l2_regularization=1.0)
    model = HistGradientBoostingRegressor(loss="poisson", random_state=0, **kw).fit(p[cols], p["y_ana"])
    q = p[p.yil >= 2010]
    sc = model.predict(q[cols])
    esik = float(np.quantile(sc, 0.99))
    esik_s = float(np.quantile(static_score(q), 0.99))
    pickle.dump({"model": model, "cols": cols, "esik": esik, "esik_sabit": esik_s}, open(KAYIT / "model.pkl", "wb"))
    # fay atomları (TDFH 2026, depoda olmadığı için atom tablosu saklanır)
    from deprem.faults.gem import load_faults
    from deprem.region import Region
    for r, reg in regions().items():
        pad = Region("p", reg.min_lat - 0.4, reg.max_lat + 0.4, reg.min_lon - 0.5, reg.max_lon + 0.5)
        gem = load_faults(ROOT / "data/raw/gem/gem_active_faults_harmonized.geojson", pad)
        a = ip.load_atoms(it.TDFH, gem, region=reg)
        (KAYIT / "atomlar").mkdir(exist_ok=True)
        a.to_csv(KAYIT / "atomlar" / f"{r}.csv.gz", index=False)
    ev = pd.read_csv(ROOT / "data/processed/turkey_catalog.csv.gz", low_memory=False)
    m_ = ev["mw_best"].fillna(ev["mag"])
    ev[m_ >= KAT_MIN_M].to_csv(KAYIT / "katalog_tarihce.csv.gz", index=False)
    json.dump({"esik": esik, "esik_sabit": esik_s, "ozellikler": cols,
               "dondurma": pd.Timestamp.now(tz="UTC").isoformat()}, open(KAYIT / "model.json", "w"), indent=1,
              ensure_ascii=False)
    print("donduruldu", esik, esik_s)


def guncel_katalog(gun: int = 60) -> Path:
    """Geçmiş + son `gun` günün EMSC ve AFAD kayıtları (M≥3,0), birleşik."""
    hist = pd.read_csv(KAYIT / "katalog_tarihce.csv.gz", low_memory=False)
    hist["time"] = pd.to_datetime(hist["time"], utc=True, format="ISO8601")
    end = pd.Timestamp.now(tz="UTC").ceil("D")
    start = end - pd.Timedelta(days=gun)
    raw = ROOT / "data" / "raw_canli"
    frames = [hist[hist.time < start]]
    yeni = []
    for src, chunk in (("emsc", "10D"), ("afad", "1D")):
        try:
            f = fetch(src, FetchSpec(TURKEY, start if src == "emsc" else end - pd.Timedelta(days=14), end, 2.0 if src == "emsc" else 0.0, chunk=chunk), raw)
            yeni.append(basic_clean(f, TURKEY))
        except Exception as e:  # ağ hatası: eldekiyle devam
            print("uyarı:", src, e)
    if yeni:
        mg = merge_sources(yeni, priority=("afad", "emsc"))
        mg["mw_best"] = moment_magnitude(mg)
        frames.append(mg[mg["mw_best"].fillna(mg["mag"]) >= KAT_MIN_M])
    cat = pd.concat(frames, ignore_index=True)
    out = raw / "katalog_guncel.csv.gz"
    out.parent.mkdir(parents=True, exist_ok=True)
    cat.to_csv(out, index=False)
    return out


def sonraki_pencere(simdi: pd.Timestamp) -> pd.Timestamp:
    k = int(np.ceil((simdi - T0) / pd.Timedelta(days=7)))
    return T0 + pd.Timedelta(days=7 * k)


def tahmin():
    M = pickle.load(open(KAYIT / "model.pkl", "rb"))
    bas = sonraki_pencere(pd.Timestamp.now(tz="UTC"))
    dosya = KAYIT / "tahmin" / f"{bas.date()}.csv"
    if dosya.exists():
        print("bu pencere zaten yazılmış:", dosya)
        return
    kat = guncel_katalog()
    rows = []
    for r, reg in regions().items():
        a = pd.read_csv(KAYIT / "atomlar" / f"{r}.csv.gz")
        p, _ = it.build_panel(reg, start=str(T0.date()), end=str((bas + pd.Timedelta(days=7)).date()), mc=3.1,
                              freq="7D", scales=(1, 3, 7, 30, 365), catalog_path=kat, atoms=a)
        q = p[p.pencere == p.pencere.max()].copy()
        for s in (1, 3, 7):
            q[f"hizlanma{s}"] = q[f"komsu_son{s}"] - q["komsu_son30"] * s / 30
        q["skor"] = M["model"].predict(q[M["cols"]])
        q["alarm"] = q.skor >= M["esik"]
        q["sabit_alarm"] = static_score(q) >= M["esik_sabit"]
        q["bolge"] = r
        rows.append(q[["bolge", "parca", "lat", "lon", "skor", "alarm", "sabit_alarm"]])
    out = pd.concat(rows, ignore_index=True)
    out.insert(0, "pencere_bas", str(bas.date()))
    dosya.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(dosya, index=False, float_format="%.6g")
    print(dosya, "alarmlı parça:", int(out.alarm.sum()), "sabit:", int(out.sabit_alarm.sum()), "toplam:", len(out))


MEK_DIR = KAYIT / "mekanik"


def dondur_mekanik():
    """Tur 13 gölge modeli (docs/onkayit_mekanik_haftalik.md): O2 + cfs_uzun + cfs_kisa + yuk, 2003-2025 tüm veri."""
    import mekanik_haftalik as mh
    import oncul
    from sklearn.ensemble import HistGradientBoostingRegressor
    MEK_DIR.mkdir(parents=True, exist_ok=True)
    p = mh.yukle(ornek_oncesi=None)
    cols = oncul.base_short(p) + mh.MEK
    kw = dict(max_depth=2, learning_rate=0.03, max_iter=150, min_samples_leaf=2000, l2_regularization=1.0)
    model = HistGradientBoostingRegressor(loss="poisson", random_state=0, **kw).fit(p[cols], p["y_ana"])
    sc = model.predict(p.loc[p.yil >= 2010, cols])
    esik = float(np.quantile(sc, 0.99))
    pickle.dump({"model": model, "cols": cols, "esik": esik}, open(MEK_DIR / "model.pkl", "wb"))
    for r in BOLGELER:
        pd.read_csv(mh.OUT / f"geo_{r}.csv").to_csv(MEK_DIR / f"geo_{r}.csv", index=False)
    gem = mh.gem_all()
    g = gem[["fault_id", "dip", "rake", "upper_depth_km", "lower_depth_km"]].copy()
    g["coords"] = [np.asarray(c).round(5).tolist() for c in gem.coords]
    g.to_json(MEK_DIR / "gem_faylar.json", orient="records")
    json.dump({"esik": esik, "ozellikler": cols, "dondurma": pd.Timestamp.now(tz="UTC").isoformat(),
               "kaynak": "GEM Global Active Faults (CC BY-SA 4.0), Türkiye ve çevresi"},
              open(MEK_DIR / "model.json", "w"), indent=1, ensure_ascii=False)
    print("gölge model donduruldu", esik)


def mekanik_girdi(kat: pd.DataFrame, geo: pd.DataFrame, gem: pd.DataFrame, bas: pd.Timestamp) -> pd.DataFrame:
    """Pencere başında (bas) parça başına cfs_uzun, cfs_kisa (ön kayıttaki tanımlar)."""
    import mekanik_haftalik as mh
    from deprem.faults import coulomb as cb
    e = kat[kat.time < bas].copy()
    e["mw_best"] = e["mw_best"].fillna(e["mag"])
    su = cb.build_sources(e[e.mw_best >= 5.5], gem, min_mw=5.5)
    sk = cb.build_sources(e[(e.mw_best >= 4.0) & (e.time >= pd.Timestamp("2000-01-01", tz="UTC"))], gem, min_mw=4.0)
    U = mh.kaynak_gerilme(geo, su).sum(0)
    age = ((bas - sk.time).dt.total_seconds() / 86400).to_numpy()
    K = (np.exp(-age / mh.TAU_GUN)[:, None] * mh.kaynak_gerilme(geo, sk)).sum(0)
    return pd.DataFrame({"parca": geo.parca, "cfs_uzun": np.arcsinh(U / 0.1), "cfs_kisa": np.arcsinh(K / 0.1)})


def tahmin_mekanik():
    M = pickle.load(open(MEK_DIR / "model.pkl", "rb"))
    bas = sonraki_pencere(pd.Timestamp.now(tz="UTC"))
    dosya = KAYIT / "tahmin_mekanik" / f"{bas.date()}.csv"
    if dosya.exists():
        print("bu pencere zaten yazılmış:", dosya)
        return
    kat_yol = guncel_katalog()
    kat = pd.read_csv(kat_yol, low_memory=False)
    kat["time"] = pd.to_datetime(kat["time"], utc=True, format="ISO8601")
    gem = pd.read_json(MEK_DIR / "gem_faylar.json", orient="records")
    gem["coords"] = [np.asarray(c) for c in gem.coords]
    rows = []
    for r, reg in regions().items():
        a = pd.read_csv(KAYIT / "atomlar" / f"{r}.csv.gz")
        p, _ = it.build_panel(reg, start=str(T0.date()), end=str((bas + pd.Timedelta(days=7)).date()), mc=3.1,
                              freq="7D", scales=(1, 3, 7, 30, 365), catalog_path=kat_yol, atoms=a)
        q = p[p.pencere == p.pencere.max()].copy()
        for s in (1, 3, 7):
            q[f"hizlanma{s}"] = q[f"komsu_son{s}"] - q["komsu_son30"] * s / 30
        geo = pd.read_csv(MEK_DIR / f"geo_{r}.csv")
        n = len(q)
        q = q.merge(mekanik_girdi(kat, geo, gem, bas), on="parca", how="left")
        assert len(q) == n and q.cfs_uzun.notna().all()
        q["skor"] = M["model"].predict(q[M["cols"]])
        q["alarm"] = q.skor >= M["esik"]
        q["bolge"] = r
        rows.append(q[["bolge", "parca", "lat", "lon", "skor", "alarm", "cfs_uzun", "cfs_kisa", "yuk"]])
    out = pd.concat(rows, ignore_index=True)
    out.insert(0, "pencere_bas", str(bas.date()))
    dosya.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(dosya, index=False, float_format="%.6g")
    print(dosya, "gölge modelin alarmlı parçası:", int(out.alarm.sum()), "toplam:", len(out))


def degerlendir():
    """Bitmiş pencerelerde M≥4 ana şokların alarmlı parçaya düşüp düşmediği (en yakın parça merkezi ≤ 10 km)."""
    from scipy.spatial import cKDTree
    from deprem.catalog.clean import decluster_gardner_knopoff
    kat = pd.read_csv(guncel_katalog(), low_memory=False)
    kat["time"] = pd.to_datetime(kat["time"], utc=True, format="ISO8601")
    kat["m"] = kat["mw_best"].fillna(kat["mag"])
    kat["ana"] = decluster_gardner_knopoff(kat.assign(mag=kat.m)).to_numpy()
    rows = []
    simdi = pd.Timestamp.now(tz="UTC")
    for f in sorted((KAYIT / "tahmin").glob("*.csv")):
        t = pd.read_csv(f)
        bas = pd.Timestamp(t.pencere_bas.iloc[0], tz="UTC")
        son = bas + pd.Timedelta(days=7)
        if son > simdi - pd.Timedelta(days=3):  # kataloğun oturması için 3 gün bekle
            continue
        e = kat[(kat.time >= bas) & (kat.time < son) & (kat.m >= 4.0) & kat.ana & (kat.depth_km.fillna(10) <= 40)]
        xy = np.c_[t.lon * 85.0, t.lat * 111.19]
        d, j = cKDTree(xy).query(np.c_[e.longitude * 85.0, e.latitude * 111.19]) if len(e) else (np.array([]), np.array([], int))
        ok = d <= 10.0
        fm = KAYIT / "tahmin_mekanik" / f.name
        mek = np.nan
        if fm.exists():
            tm = t[["bolge", "parca"]].merge(pd.read_csv(fm)[["bolge", "parca", "alarm"]], on=["bolge", "parca"], how="left")
            am = tm.alarm.fillna(False).to_numpy(bool)
            mek = int(am[j[ok]].sum()) if ok.any() else 0
        rows.append({"pencere_bas": str(bas.date()), "ana_sok": int(ok.sum()),
                     "model_tuttu": int(t.alarm.to_numpy()[j[ok]].sum()) if ok.any() else 0,
                     "sabit_tuttu": int(t.sabit_alarm.to_numpy()[j[ok]].sum()) if ok.any() else 0,
                     "alarm_payi": float(t.alarm.mean()), "sabit_alarm_payi": float(t.sabit_alarm.mean()),
                     "mekanik_tuttu": mek})
    R = pd.DataFrame(rows)
    R.to_csv(KAYIT / "degerlendirme.csv", index=False)
    print(R.tail(10).to_string() if len(R) else "henüz biten pencere yok")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("adim", choices=["dondur", "tahmin", "degerlendir", "dondur_mekanik", "tahmin_mekanik"])
    {"dondur": dondur, "tahmin": tahmin, "degerlendir": degerlendir, "dondur_mekanik": dondur_mekanik,
     "tahmin_mekanik": tahmin_mekanik}[ap.parse_args().adim]()
