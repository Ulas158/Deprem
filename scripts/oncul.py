"""Tur 5: haftalık alarm ve öncü örüntüsü. Ön kayıt: docs/onkayit_oncul.md.

    python scripts/oncul.py panel marmara kaf_orta bati_anadolu
    python scripts/oncul.py iterasyon
    python scripts/oncul.py sinav <model>
"""
import json, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from iterasyon import glm, hgb, static_score  # noqa
from deprem import iterasyon as it
from deprem.region import SUBREGIONS, Region

warnings.filterwarnings("ignore")
OUT = Path("runs/oncul"); OUT.mkdir(parents=True, exist_ok=True)
REG = dict(SUBREGIONS, orta_anadolu=Region("Orta Anadolu", 37.0, 40.0, 30.5, 35.8),
           akdeniz=Region("Akdeniz-Güneybatı", 35.5, 37.0, 27.0, 36.0),
           karadeniz=Region("Karadeniz", 41.2, 42.5, 26.0, 42.0))
DEV = ["marmara", "kaf_orta", "bati_anadolu"]
EXAM_MAIN = ["orta_anadolu"]
EXAM_2 = ["dogu_anadolu", "dogu"]
EXAM_3 = ["akdeniz", "karadeniz"]
ALARM = 0.01
META = ("parca", "pencere", "yil", "y_ana", "y_tum", "y_yalniz", "lat", "lon", "bolge")


def panel(regs):
    for r in regs:
        p, meta = it.build_panel(REG[r], mc=3.1, freq="7D", scales=(1, 3, 7, 30, 365))
        p.to_pickle(OUT / f"panel_{r}.pkl")
        print(r, meta, p.shape, flush=True)


def load(regs, y0=2003, ornek_oncesi=None, oran=0.15):
    """ornek_oncesi: bu yıldan önceki (eğitim) satırlarda hedefi sıfır olanların yalnız `oran` kadarı tutulur (bellek)."""
    ps = []
    for i, r in enumerate(regs):
        p = pd.read_pickle(OUT / f"panel_{r}.pkl")
        p["parca"] = p.parca + 100000 * i
        p["bolge"] = r
        p = p[p.yil >= y0]
        if ornek_oncesi is not None:
            rng = np.random.default_rng(i)
            keep = (p.yil >= ornek_oncesi) | (p.y_ana > 0) | (rng.random(len(p)) < oran)
            p = p[keep.to_numpy()]
        p = p.drop(columns=["y_tum"], errors="ignore") if ornek_oncesi is not None else p
        fc = p.select_dtypes("float64").columns
        p[fc] = p[fc].astype(np.float32)
        ps.append(p)
    p = pd.concat(ps, ignore_index=True)
    for s in (1, 3, 7):
        p[f"hizlanma{s}"] = p[f"komsu_son{s}"] - p["komsu_son30"] * s / 30
    return p


def feats(p):
    return [c for c in p.columns if c not in META]


def models(p):
    F = feats(p)
    short = ["kendi_uzun", "komsu_uzun", "uzunluk", "etas"] + [c for c in F if any(k in c for k in ("son1", "son3", "son7", "oran1", "oran3", "oran7", "maxM30", "sonM4", "hizlanma"))]
    kw = dict(max_depth=2, learning_rate=0.03, max_iter=150, min_samples_leaf=2000, l2_regularization=1.0)
    return {
        "O1_etas_artı_sabit": glm(["kendi_uzun", "komsu_uzun", "etas"]),
        "O2_kisa_sureli_agac": hgb(short, **kw),
        "O3_tum_agac": hgb(F, **kw),
        "O4_kisa_sureli_dogrusal": glm(short),
        "O5_tum_agac_tumM4": hgb(F, target="y_tum", **kw),
        "O6_kisa_agac_derin": hgb(short, max_depth=3, learning_rate=0.05, max_iter=200, min_samples_leaf=1000),
    }


def _rank(x, seed=0):
    """Eşitlikleri rastgele bozan sıra (sabit tahmin eden model şans düzeyinde alarm verir)."""
    r = np.random.default_rng(seed).random(len(x))
    o = np.lexsort((r, np.asarray(x)))
    out = np.empty(len(x)); out[o] = np.arange(len(x))
    return out


def ev(f, q):
    sc, ss = _rank(f(q)), _rank(static_score(q), 1)
    return {t: it.evaluate(sc, ss, q[t].to_numpy(), it.threshold(sc, ALARM), it.threshold(ss, ALARM))
            for t in ("y_ana", "y_tum")}


def iterate():
    p = load(DEV)
    tr, va = p[p.yil <= 2019], p[p.yil >= 2020]
    rows = []
    for n, fit in models(p).items():
        e = ev(fit(tr), va); a = e["y_ana"]
        r = {"iterasyon": n, **{k: a[k] for k in ("olay", "tut", "sabit_tut", "yalniz_model", "yalniz_sabit", "p_mcnemar")},
             "tum_tut": e["y_tum"]["tut"], "tum_sabit": e["y_tum"]["sabit_tut"], "tum_olay": e["y_tum"]["olay"]}
        rows.append(r); print(r, flush=True)
        if a["p_mcnemar"] < 0.05:
            print("doğrulamada ölçüt sağlandı:", n); break
    pd.DataFrame(rows).to_csv(OUT / "iterasyonlar.csv", index=False)


def exam(name, tekrar=False):
    p = load(DEV)
    f = models(p)[name](p)
    res = {}
    regs = EXAM_3 if tekrar else EXAM_MAIN + EXAM_2
    for r in regs:
        q = load([r], y0=2010 if r in EXAM_2 else 2005)
        res[r] = ev(f, q)
        print(r, json.dumps(res[r]["y_ana"]), "| tüm M4:", res[r]["y_tum"]["tut"], res[r]["y_tum"]["sabit_tut"], res[r]["y_tum"]["olay"])
    json.dump(res, open(OUT / f"sinav_{name}{'_tekrar' if tekrar else ''}.json", "w"), indent=1)


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "panel":
        panel(sys.argv[2:])
    elif cmd == "iterasyon":
        iterate()
    elif cmd in ("dis_panel", "dis_sinav", "iterasyon8", "sinav8", "panel8", "sinav10", "sinav11", "panel11", "sinav12"):
        pass
    elif cmd == "tekrar":
        exam(sys.argv[2], tekrar=True)
    else:
        exam(sys.argv[2])


# ---------------------------------------------------------------- tur 6: dış sınav
TR_ALL = ["marmara", "kaf_orta", "bati_anadolu", "orta_anadolu", "akdeniz", "dogu_anadolu", "dogu"]
DIS = {"kaliforniya": Region("Kaliforniya", 32.0, 42.0, -125.0, -114.0), "yunanistan": Region("Yunanistan", 34.5, 41.8, 19.0, 25.5), "italya": Region("İtalya", 36.0, 47.2, 6.5, 18.6)}
GEM = Path("data/raw/gem/gem_active_faults_harmonized.geojson")


def dis_panel(names):
    import numpy as _np
    from deprem import ince_parca as ip
    for n in names:
        if n == "kaliforniya":  # yerel izdüşüm
            ip.LAT0, ip.LON0 = 37.0, -119.5
            ip.KM_LON = 111.19 * _np.cos(_np.radians(ip.LAT0))
        p, meta = it.build_panel(DIS[n], mc=3.1, freq="7D", scales=(1, 3, 7, 30, 365), fault_path=GEM,
                                 catalog_path=Path(f"data/processed/{n}_catalog.csv.gz"))
        p.to_pickle(OUT / f"panel_{n}.pkl")
        print(n, meta, p.shape, flush=True)


def dis_sinav(name="O2_kisa_sureli_agac", sinav_list=None):
    p = load(TR_ALL)
    f = models(p)[name](p)
    res, b, c = {}, 0, 0
    for n in (sinav_list or ["yunanistan", "italya"]):
        q = load([n], y0=2010)
        res[n] = ev(f, q)
        a = res[n]["y_ana"]; b += a["yalniz_model"]; c += a["yalniz_sabit"]
        print(n, json.dumps(a), "| tüm M4:", res[n]["y_tum"]["tut"], res[n]["y_tum"]["sabit_tut"], res[n]["y_tum"]["olay"])
    from scipy.stats import binom
    res["birlesik"] = {"yalniz_model": b, "yalniz_sabit": c, "p_mcnemar": float(binom.sf(b - 1, b + c, 0.5)) if b + c else 1.0}
    print(res["birlesik"])
    json.dump(res, open(OUT / f"dis_sinav_{name}{'_' + '_'.join(sinav_list) if sinav_list else ''}.json", "w"), indent=1)


if __name__ == "__main__" and sys.argv[1] in ("dis_panel", "dis_sinav"):
    dis_panel(sys.argv[2:]) if sys.argv[1] == "dis_panel" else dis_sinav(sinav_list=sys.argv[2:] or None)


# ---------------------------------------------------------------- tur 8: yalnız ana şoklar
YEREL = {"kaliforniya": (37.0, -119.5), "intermountain": (41.5, -111.0), "alaska": (60.5, -147.5)}
DIS.update({"intermountain": Region("Intermountain", 37.0, 46.0, -114.0, -108.0),
            "alaska": Region("Alaska güney-orta", 58.0, 63.0, -155.0, -140.0)})
GELISTIRME = TR_ALL + ["yunanistan", "italya", "kaliforniya"]
SINAV8 = ["intermountain", "alaska"]


def yalniz(q):
    return q.y_ana.to_numpy() * (q.komsu_sonM4_gun.to_numpy() > np.log1p(365))


def models8(p):
    F = feats(p)
    longc = ["kendi_uzun", "komsu_uzun", "uzunluk", "bdeger", "yuk", "etas"] + [c for c in F if any(k in c for k in ("son30", "son365", "oran30", "oran365", "sonM4"))]
    kw = dict(max_depth=2, learning_rate=0.03, max_iter=150, min_samples_leaf=2000, l2_regularization=1.0)
    base = models(p)
    return {
        "Y1_O2_aynen": base["O2_kisa_sureli_agac"],
        "Y2_O2_yalniz_hedef": hgb(base_short(p), target="y_yalniz", **kw),
        "Y3_uzun_olcek_agac": hgb(longc, target="y_yalniz", **kw),
        "Y4_dogrusal_yalniz": glm(F, target="y_yalniz"),
        "Y5_tum_agac_yalniz": hgb(F, target="y_yalniz", **kw),
    }


def base_short(p):
    F = feats(p)
    return ["kendi_uzun", "komsu_uzun", "uzunluk", "etas"] + [c for c in F if any(k in c for k in ("son1", "son3", "son7", "oran1", "oran3", "oran7", "maxM30", "sonM4", "hizlanma"))]


def ev8(f, q):
    """Yalnız hedef için yalnız uygun birimler (son 365 günde 20 km'de M≥4 yok) alarm alabilir; iki model için de."""
    ok = q.komsu_sonM4_gun.to_numpy() > np.log1p(365)
    qq = q[ok]
    sc, ss = _rank(f(qq)), _rank(static_score(qq), 1)
    a, b = np.quantile(sc, 1 - ALARM), np.quantile(ss, 1 - ALARM)
    out = {"yalniz": it.evaluate(sc, ss, yalniz(qq), a, b)}
    sc2, ss2 = _rank(f(q)), _rank(static_score(q), 1)
    out["ana"] = it.evaluate(sc2, ss2, q.y_ana.to_numpy(), np.quantile(sc2, 1 - ALARM), np.quantile(ss2, 1 - ALARM))
    return out


def load8(regs, y0, ornek_oncesi=None):
    q = load(regs, y0, ornek_oncesi)
    q["y_yalniz"] = yalniz(q)
    q = q.drop(columns=[c for c in q.columns if c.startswith("y_tum")])
    return q


def iterate8():
    p = load8(GELISTIRME, 2003, ornek_oncesi=2020)
    tr, va = p[p.yil <= 2019], p[p.yil >= 2020]
    rows = []
    for n, fit in models8(p).items():
        e = ev8(fit(tr), va)["yalniz"]
        r = {"iterasyon": n, **{k: e[k] for k in ("olay", "tut", "sabit_tut", "yalniz_model", "yalniz_sabit", "p_mcnemar")}}
        rows.append(r); print(r, flush=True)
    pd.DataFrame(rows).to_csv(OUT / "iterasyonlar_yalniz.csv", index=False)


def exam8(name):
    p = load8(GELISTIRME, 2003, ornek_oncesi=2100)
    f = models8(p)[name](p)
    res, b, c = {}, 0, 0
    for n in SINAV8:
        q = load8([n], 2010)
        res[n] = ev8(f, q)
        a = res[n]["yalniz"]; b += a["yalniz_model"]; c += a["yalniz_sabit"]
        print(n, json.dumps(res[n]))
    from scipy.stats import binom
    res["birlesik_yalniz"] = {"yalniz_model": b, "yalniz_sabit": c, "p_mcnemar": float(binom.sf(b - 1, b + c, 0.5)) if b + c else 1.0}
    print(res["birlesik_yalniz"])
    json.dump(res, open(OUT / f"sinav8_{name}.json", "w"), indent=1)


def dis_panel8(names):
    for n in names:
        ip_ = __import__("deprem.ince_parca", fromlist=["x"])
        ip_.LAT0, ip_.LON0 = YEREL[n]
        ip_.KM_LON = 111.19 * np.cos(np.radians(ip_.LAT0))
        q, meta = it.build_panel(DIS[n], mc=3.1, freq="7D", scales=(1, 3, 7, 30, 365), fault_path=GEM,
                                 catalog_path=Path(f"data/processed/{n}_catalog.csv.gz"))
        q.to_pickle(OUT / f"panel_{n}.pkl")
        print(n, meta, q.shape, flush=True)


if __name__ == "__main__" and sys.argv[1] in ("iterasyon8", "sinav8"):
    {"iterasyon8": lambda: iterate8(), "sinav8": lambda: exam8(sys.argv[2]),
     "panel8": lambda: dis_panel8(sys.argv[2:])}[sys.argv[1]]()


# ---------------------------------------------------------------- tur 10: havuzlanmış eğitim
YEREL.update({"iran": (32.0, 53.5), "kafkasya": (43.0, 45.0), "balkanlar": (44.0, 23.5)})
DIS.update({"iran": Region("İran", 25.0, 39.5, 44.0, 63.0), "kafkasya": Region("Kafkasya", 41.5, 44.5, 40.0, 50.0),
            "balkanlar": Region("Balkanlar", 41.8, 46.5, 19.0, 28.0)})
SINAV10 = ["iran", "kafkasya", "balkanlar"]
HAVUZ = TR_ALL + ["yunanistan", "italya", "kaliforniya"]


def exam10():
    from scipy.stats import binom
    kw = dict(max_depth=2, learning_rate=0.03, max_iter=150, min_samples_leaf=2000, l2_regularization=1.0)
    p_tr = load(TR_ALL)
    cols = base_short(p_tr)
    f_tr = hgb(cols, **kw)(p_tr); del p_tr
    p_hv = load(HAVUZ, ornek_oncesi=2100)
    f_hv = hgb(cols, **kw)(p_hv); del p_hv
    res, tot = {}, {"hv": [0, 0], "tr": [0, 0], "hv_tr": [0, 0]}
    for n in SINAV10:
        q = load([n], y0=2010)
        y = q.y_ana.to_numpy()
        sh, st, ss = _rank(f_hv(q)), _rank(f_tr(q)), _rank(static_score(q), 1)
        ah, at, as_ = (x >= np.quantile(x, 1 - ALARM) for x in (sh, st, ss))
        r = {"olay": int(y.sum()), "havuz": int((y * ah).sum()), "turkiye": int((y * at).sum()), "sabit": int((y * as_).sum())}
        for k, a, b in (("hv", ah, as_), ("tr", at, as_), ("hv_tr", ah, at)):
            tot[k][0] += int((y * (a & ~b)).sum()); tot[k][1] += int((y * (~a & b)).sum())
        res[n] = r; print(n, r, flush=True)
    res["mcnemar"] = {k: {"yalniz_ilk": v[0], "yalniz_ikinci": v[1],
                          "p": float(binom.sf(v[0] - 1, v[0] + v[1], 0.5)) if sum(v) else 1.0} for k, v in tot.items()}
    print(res["mcnemar"])
    json.dump(res, open(OUT / "sinav10.json", "w"), indent=1)


if __name__ == "__main__" and sys.argv[1] in ("sinav10", "panel8"):
    exam10() if sys.argv[1] == "sinav10" else dis_panel8(sys.argv[2:])


# ---------------------------------------------------------------- tur 11: göreli büyüklük
YEREL.update({"japonya": (38.0, 137.5), "sili": (-31.0, -71.0), "meksika": (23.5, -102.0), "tayvan": (23.5, 121.0)})
DIS.update({"japonya": Region("Japonya", 30.0, 46.0, 129.0, 146.0), "sili": Region("Şili", -45.0, -17.0, -76.0, -66.0),
            "meksika": Region("Meksika", 14.0, 33.0, -118.0, -86.0), "tayvan": Region("Tayvan", 21.5, 25.5, 119.5, 122.5)})
SINAV11 = ["japonya", "sili", "meksika", "tayvan"]


def panel11(names):
    for n in names:
        ip_ = __import__("deprem.ince_parca", fromlist=["x"])
        ip_.LAT0, ip_.LON0 = YEREL[n]
        ip_.KM_LON = 111.19 * np.cos(np.radians(ip_.LAT0))
        for tur, mc in (("goreli", "goreli"), ("mutlak", 3.1)):
            q, meta = it.build_panel(DIS[n], mc=mc, freq="7D", scales=(1, 3, 7, 30, 365), fault_path=GEM,
                                     catalog_path=Path(f"data/processed/{n}_catalog.csv.gz"))
            q.to_pickle(OUT / f"panel_{n}_{tur}.pkl")
            print(n, tur, meta, q.shape, flush=True)


def exam11():
    from scipy.stats import binom
    kw = dict(max_depth=2, learning_rate=0.03, max_iter=150, min_samples_leaf=2000, l2_regularization=1.0)
    p_tr = load(TR_ALL)
    cols = base_short(p_tr)
    f = hgb(cols, **kw)(p_tr); del p_tr
    res = {}
    for tur in ("goreli", "mutlak"):
        b = c = 0
        for n in SINAV11:
            q = load([f"{n}_{tur}"], y0=2010)
            y = q.y_ana.to_numpy()
            sm, ss = _rank(f(q)), _rank(static_score(q), 1)
            am, as_ = sm >= np.quantile(sm, 1 - ALARM), ss >= np.quantile(ss, 1 - ALARM)
            r = {"olay": int(y.sum()), "model": int((y * am).sum()), "sabit": int((y * as_).sum()),
                 "yalniz_model": int((y * (am & ~as_)).sum()), "yalniz_sabit": int((y * (~am & as_)).sum())}
            b += r["yalniz_model"]; c += r["yalniz_sabit"]
            res[f"{n}_{tur}"] = r; print(tur, n, r, flush=True)
        res[f"birlesik_{tur}"] = {"yalniz_model": b, "yalniz_sabit": c, "p": float(binom.sf(b - 1, b + c, 0.5)) if b + c else 1.0}
        print(tur, res[f"birlesik_{tur}"])
    json.dump(res, open(OUT / "sinav11.json", "w"), indent=1)


if __name__ == "__main__" and sys.argv[1] in ("sinav11", "panel11"):
    exam11() if sys.argv[1] == "sinav11" else panel11(sys.argv[2:])


# ---------------------------------------------------------------- tur 12: yoğun ağlar
YEREL.update({"kb_pasifik": (45.5, -120.5), "porto_riko": (18.25, -66.0)})
DIS.update({"kb_pasifik": Region("Kuzeybatı Pasifik", 42.0, 49.0, -125.0, -116.0),
            "porto_riko": Region("Porto Riko", 17.0, 19.5, -68.0, -64.0)})


def exam12():
    from scipy.stats import binom
    kw = dict(max_depth=2, learning_rate=0.03, max_iter=150, min_samples_leaf=2000, l2_regularization=1.0)
    p_tr = load(TR_ALL); cols = base_short(p_tr); f = hgb(cols, **kw)(p_tr); del p_tr
    res, b, c = {}, 0, 0
    for n in ("kb_pasifik", "porto_riko"):
        q = load([n], y0=2010); y = q.y_ana.to_numpy()
        sm, ss = _rank(f(q)), _rank(static_score(q), 1)
        am, as_ = sm >= np.quantile(sm, 1 - ALARM), ss >= np.quantile(ss, 1 - ALARM)
        r = {"olay": int(y.sum()), "model": int((y * am).sum()), "sabit": int((y * as_).sum()),
             "yalniz_model": int((y * (am & ~as_)).sum()), "yalniz_sabit": int((y * (~am & as_)).sum())}
        b += r["yalniz_model"]; c += r["yalniz_sabit"]; res[n] = r; print(n, r, flush=True)
    res["birlesik"] = {"yalniz_model": b, "yalniz_sabit": c, "p": float(binom.sf(b - 1, b + c, 0.5)) if b + c else 1.0}
    print(res["birlesik"]); json.dump(res, open(OUT / "sinav12.json", "w"), indent=1)


if __name__ == "__main__" and sys.argv[1] in ("sinav12",):
    exam12()
