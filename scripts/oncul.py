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
META = ("parca", "pencere", "yil", "y_ana", "y_tum", "lat", "lon", "bolge")


def panel(regs):
    for r in regs:
        p, meta = it.build_panel(REG[r], mc=3.1, freq="7D", scales=(1, 3, 7, 30, 365))
        p.to_pickle(OUT / f"panel_{r}.pkl")
        print(r, meta, p.shape, flush=True)


def load(regs, y0=2003):
    ps = []
    for i, r in enumerate(regs):
        p = pd.read_pickle(OUT / f"panel_{r}.pkl")
        p["parca"] = p.parca + 100000 * i
        p["bolge"] = r
        ps.append(p[p.yil >= y0])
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
    elif cmd in ("dis_panel", "dis_sinav"):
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
