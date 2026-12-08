"""Tur 13: haftalık modele mekanik (Coulomb gerilme) girdileri. Ön kayıt: docs/onkayit_mekanik_haftalik.md.

    python scripts/mekanik_haftalik.py ozellik      # parça × hafta ΔCFF girdileri (runs/mekanik/)
    python scripts/mekanik_haftalik.py sinav        # eğitim 2003-2016, sınav 2017-2025: A, B, B'
"""
from __future__ import annotations

import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "src"))
warnings.filterwarnings("ignore")

from deprem import ince_parca as ip  # noqa: E402
from deprem import iterasyon as it  # noqa: E402
from deprem.faults import coulomb as cb  # noqa: E402
from deprem.faults.gem import load_faults  # noqa: E402
from deprem.geo import point_to_polyline_km  # noqa: E402
from deprem.region import TURKEY  # noqa: E402

OUT = ROOT / "runs" / "mekanik"
BOLGELER = ["marmara", "kaf_orta", "bati_anadolu", "orta_anadolu", "akdeniz", "dogu_anadolu", "dogu"]
MEK = ["cfs_uzun", "cfs_kisa", "yuk"]
TAU_GUN = 365.0
MU = 0.4


def gem_all():
    from deprem.region import Region
    pad = Region("p", TURKEY.min_lat - 1, TURKEY.max_lat + 1, TURKEY.min_lon - 1, TURKEY.max_lon + 1)
    return load_faults(ROOT / "data/raw/gem/gem_active_faults_harmonized.geojson", pad)


def _strike_of(coords, lat, lon):
    c = np.asarray(coords)
    seg = np.argmin(np.hypot(c[:-1, 0] - lon, c[:-1, 1] - lat))
    dx = (c[seg + 1, 0] - c[seg, 0]) * np.cos(np.radians(lat))
    dy = c[seg + 1, 1] - c[seg, 1]
    return (np.degrees(np.arctan2(dx, dy)) + 360) % 360


def parca_geometri(atoms: pd.DataFrame, gem: pd.DataFrame) -> pd.DataFrame:
    """Canlı kayıttaki parça numaralarıyla aynı parçalar: merkez, doğrultu, eğim, rake."""
    _, comp = ip.atom_graph(atoms)
    pieces = ip.make_pieces(atoms, comp, it.PIECE_KM)
    rows = []
    for q in range(pieces.max() + 1):
        a = atoms[pieces == q]
        lat, lon = a.lat.mean(), a.lon.mean()
        if len(a) >= 2:
            p = a[["x", "y"]].to_numpy() - a[["x", "y"]].to_numpy().mean(0)
            u = np.linalg.svd(p, full_matrices=False)[2][0]
            strike = (np.degrees(np.arctan2(u[0], u[1])) + 360) % 360
        else:
            strike = np.nan
        d = np.array([point_to_polyline_km(np.array([lat]), np.array([lon]), c)[0] for c in gem.coords])
        j = int(np.argmin(d))
        if d[j] <= 20.0:
            g = gem.iloc[j]
            gs = _strike_of(g.coords, lat, lon)
            dip, rake = float(g.dip), float(g.rake) if pd.notna(g.rake) else 180.0
            if np.isnan(strike):
                strike = gs
            elif np.cos(np.radians(strike - gs)) < 0:  # yönü GEM izine hizala (eğim yönü için)
                strike = (strike + 180) % 360
        else:
            dip, rake = 90.0, 180.0
            strike = 90.0 if np.isnan(strike) else strike
        rows.append({"parca": q, "lat": lat, "lon": lon, "strike": strike, "dip": dip, "rake": rake})
    return pd.DataFrame(rows)


def kaynak_gerilme(geo: pd.DataFrame, src: pd.DataFrame) -> np.ndarray:
    """Kaynak × parça ΔCFF (bar), her kaynak tek tek (±50 bar kırpılmış)."""
    obs = cb.to_local_m(geo.lat, geo.lon, np.full(len(geo), 10.0))
    S = np.zeros((len(src), len(geo)), np.float32)
    for i in range(len(src)):
        st = cb.stress_from_sources(obs, src.iloc[[i]])
        d, _, _ = cb.coulomb_on_receivers(st, geo.strike.to_numpy(), geo.dip.to_numpy(), geo.rake.to_numpy(), MU)
        S[i] = np.clip(d / 1e5, -50, 50)
    return S


def ozellik():
    OUT.mkdir(parents=True, exist_ok=True)
    gem = gem_all()
    ev = pd.read_csv(ROOT / "data/processed/turkey_catalog.csv.gz", low_memory=False)
    ev["time"] = pd.to_datetime(ev["time"], utc=True, format="ISO8601")
    ev["mw_best"] = ev["mw_best"].fillna(ev["mag"])
    ev = ev[ev.time < pd.Timestamp("2026-01-01", tz="UTC")]
    uz = ev[ev.mw_best >= 5.5]
    ks = ev[(ev.mw_best >= 4.0) & (ev.time >= pd.Timestamp("2000-01-01", tz="UTC"))]
    src_u = cb.build_sources(uz, gem, min_mw=5.5)
    src_k = cb.build_sources(ks, gem, min_mw=4.0)
    print("kaynak:", len(src_u), len(src_k), flush=True)
    win = ip.windows("2003-01-01", "2026-01-01", 1, freq="7D")
    t0 = pd.Timestamp("2000-01-01", tz="UTC")
    tw = win.t0.to_numpy()
    tu = ((src_u.time - t0).dt.total_seconds() / 86400).to_numpy()
    tk = ((src_k.time - t0).dt.total_seconds() / 86400).to_numpy()
    for r in BOLGELER:
        atoms = pd.read_csv(ROOT / "forecasts/haftalik/atomlar" / f"{r}.csv.gz")
        geo = parca_geometri(atoms, gem)
        Su = kaynak_gerilme(geo, src_u)
        Sk = kaynak_gerilme(geo, src_k)
        # cfs_uzun: t < hafta başı olan M≥5,5 kaynakların toplamı
        Mu = (tu[None, :] < tw[:, None]).astype(np.float32)  # hafta × kaynak
        U = Mu @ Su  # hafta × parça
        dt = tw[:, None] - tk[None, :]
        Wk = np.where(dt > 0, np.exp(-np.clip(dt, 0, None) / TAU_GUN), 0).astype(np.float32)
        K = Wk @ Sk
        nW, nP = U.shape
        f = pd.DataFrame({"parca": np.tile(np.arange(nP), nW), "pencere": np.repeat(np.arange(nW), nP),
                          "cfs_uzun": np.arcsinh(U.ravel() / 0.1), "cfs_kisa": np.arcsinh(K.ravel() / 0.1)})
        f.to_pickle(OUT / f"mek_{r}.pkl")
        geo.to_csv(OUT / f"geo_{r}.csv", index=False)
        p = pd.read_pickle(ROOT / "runs/oncul" / f"panel_{r}.pkl")[["parca", "lat", "lon"]].drop_duplicates("parca")
        m = p.merge(geo, on="parca", suffixes=("", "_g"))
        print(r, nP, "parça; panelle konum farkı (en büyük, derece):",
              float(np.abs(m.lat - m.lat_g).max()), float(np.abs(m.lon - m.lon_g).max()),
              "cfs_uzun>0:", float((U[-1] > 0).mean()), flush=True)


def yukle(ornek_oncesi=2017):
    import oncul
    p = oncul.load(BOLGELER, ornek_oncesi=ornek_oncesi)
    ms = []
    for i, r in enumerate(BOLGELER):
        f = pd.read_pickle(OUT / f"mek_{r}.pkl")
        f["parca"] = f.parca + 100000 * i
        ms.append(f)
    f = pd.concat(ms, ignore_index=True)
    f[["cfs_uzun", "cfs_kisa"]] = f[["cfs_uzun", "cfs_kisa"]].astype(np.float32)
    n = len(p)
    p = p.merge(f, on=["parca", "pencere"], how="left")
    assert len(p) == n and p.cfs_uzun.notna().all()
    return p


def karistir(p: pd.DataFrame, cols, seed=0) -> pd.DataFrame:
    """Her hafta içinde mekanik girdileri parçalar arasında karıştır (denetim B')."""
    q = p.copy()
    rng = np.random.default_rng(seed)
    pen = q.pencere.to_numpy()
    o = np.lexsort((rng.random(len(q)), pen))  # hafta içinde rastgele sıra
    for c in cols:
        v = q[c].to_numpy()
        newv = np.empty_like(v)
        # aynı hafta bloğu içinde o sırasını kaydırarak eşle
        srt = np.argsort(pen, kind="stable")
        newv[srt] = v[o]
        q[c] = newv
    return q


def sinav():
    import oncul
    from scipy.stats import binomtest
    from sklearn.ensemble import HistGradientBoostingRegressor
    p = yukle()
    base = oncul.base_short(p)
    kw = dict(max_depth=2, learning_rate=0.03, max_iter=150, min_samples_leaf=2000, l2_regularization=1.0)
    tr, te = p[p.yil < 2017], p[p.yil >= 2017]
    shuf = karistir(p, MEK)
    tr_s, te_s = shuf[shuf.yil < 2017], shuf[shuf.yil >= 2017]
    sets = {"A_O2": (base, tr, te), "B_O2_mekanik": (base + MEK, tr, te), "Bk_karistirilmis": (base + MEK, tr_s, te_s)}
    y = te.y_ana.to_numpy()
    sc, hits, ll = {}, {}, {}
    for k, (cols, a, b) in sets.items():
        m = HistGradientBoostingRegressor(loss="poisson", random_state=0, **kw).fit(a[cols], a["y_ana"])
        s = m.predict(b[cols])
        r = oncul._rank(s)
        al = r >= it.threshold(r, oncul.ALARM)
        sc[k], hits[k] = al, al & (y > 0)
        # Poisson log-olabilirlik (sınav, ölçek eğitimde kalibre)
        ll[k] = float((y * np.log(s + 1e-12) - s).sum(dtype=np.float64))
        print(k, "alarm payı", round(al.mean(), 4), "yakalanan ana şok", int((y * al).sum()), "/", int(y.sum()), flush=True)
    ss = oncul._rank(oncul.static_score(te), 1)
    sa = ss >= it.threshold(ss, oncul.ALARM)

    def mcn(a, b):
        ya, yb = int((y * (a & ~b)).sum()), int((y * (b & ~a)).sum())
        p_ = float(binomtest(ya, ya + yb, 0.5, alternative="greater").pvalue) if ya + yb else 1.0
        return {"yalniz_ilk": ya, "yalniz_ikinci": yb, "p": p_}

    res = {"olay": int(y.sum()),
           "yakalanan": {k: int((y * v).sum()) for k, v in sc.items()} | {"sabit_harita": int((y * sa).sum())},
           "B_vs_A": mcn(sc["B_O2_mekanik"], sc["A_O2"]),
           "B_vs_Bkaristirilmis": mcn(sc["B_O2_mekanik"], sc["Bk_karistirilmis"]),
           "A_vs_sabit": mcn(sc["A_O2"], sa), "B_vs_sabit": mcn(sc["B_O2_mekanik"], sa),
           "LL_B_eksi_A_olay_basina": float((ll["B_O2_mekanik"] - ll["A_O2"]) / max(y.sum(), 1)),
           "LL_Bk_eksi_A_olay_basina": float((ll["Bk_karistirilmis"] - ll["A_O2"]) / max(y.sum(), 1))}
    gec = res["B_vs_A"]["p"] < 0.01 and res["yakalanan"]["B_O2_mekanik"] > res["yakalanan"]["Bk_karistirilmis"]
    res["gecti"] = bool(gec)
    print(json.dumps(res, indent=1, ensure_ascii=False))
    (ROOT / "reports/tables").mkdir(parents=True, exist_ok=True)
    json.dump(res, open(ROOT / "reports/tables/mekanik_haftalik.json", "w"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    {"ozellik": ozellik, "sinav": sinav}[sys.argv[1]]()
