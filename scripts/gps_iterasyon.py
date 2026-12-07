"""GPS turu: geliştirme (Marmara, KAF orta, Ege; 2012-2019 eğitim, 2020-2025 doğrulama), --sinav ile kilitli bölgeler."""
import argparse, json, sys, warnings
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
from iterasyon import glm, hgb, static_score  # noqa
from deprem import iterasyon as it

warnings.filterwarnings("ignore")
OUT = Path("runs/gps")
DEV = ["marmara", "kaf_orta", "bati_anadolu"]
EXAM = ["dogu_anadolu", "dogu"]
META = ("parca", "pencere", "yil", "y_ana", "y_tum", "lat", "lon")


def load(regs):
    ps = []
    for i, r in enumerate(regs):
        p = pd.read_pickle(OUT / f"panel_{r}.pkl")
        p["parca"] = p.parca + 100000 * i
        p["bolge"] = r
        ps.append(p[p.yil >= 2012])
    p = pd.concat(ps, ignore_index=True)
    gps = [c for c in p.columns if c.startswith("gps_")]
    for c in gps:
        p[c + "_yok"] = p[c].isna().astype(float)
    return p


def cols(p):
    base = [c for c in p.columns if c not in META and c != "bolge" and not c.startswith("gps_")]
    gps = [c for c in p.columns if c.startswith("gps_") and not c.endswith("_yok")]
    return base, gps


class Filled:
    """GLM için NaN → 0 (eksiklik göstergesi ayrı sütunda)."""


def glm_f(c, target="y_ana"):
    f = glm(c, target)
    def fit(tr):
        g = f(tr.fillna(0.0))
        return lambda p: g(p.fillna(0.0))
    return fit


def models(p):
    base, gps = cols(p)
    miss = [c + "_yok" for c in gps]
    tr_ = [c for c in gps if c in ("gps_trz_max", "gps_tr_hiz", "gps_gerinim_degisim")]
    kw = dict(max_depth=2, learning_rate=0.03, max_iter=150, min_samples_leaf=500, l2_regularization=1.0)
    return {
        "G0_gpssiz": hgb(base, **kw),
        "G1_agac_gps": hgb(base + gps, **kw),
        "G2_dogrusal_gps": glm_f(base + gps + miss),
        "G3_sabit_artı_gps": hgb(["kendi_uzun", "komsu_uzun", "uzunluk"] + gps, **kw),
        "G4_agac_gps_tumM4": hgb(base + gps, target="y_tum", **kw),
        "G5_gecici_gps": hgb(base + tr_, **kw),
    }


def ev(f, q, ref=None):
    sc, ss = f(q), static_score(q)
    out = {t: it.evaluate(sc, ss, q[t].to_numpy(), it.threshold(sc), it.threshold(ss)) for t in ("y_ana", "y_tum")}
    if ref is not None:
        sr = ref(q)
        out["gpssize_karsi"] = it.evaluate(sc, sr, q["y_ana"].to_numpy(), it.threshold(sc), it.threshold(sr))
    return out


def iterate():
    p = load(DEV)
    tr, va = p[p.yil <= 2019], p[p.yil >= 2020]
    M = models(p)
    f0 = M["G0_gpssiz"](tr)
    rows = []
    for n, fit in M.items():
        f = f0 if n == "G0_gpssiz" else fit(tr)
        e = ev(f, va, None if n == "G0_gpssiz" else f0)
        a = e["y_ana"]
        r = {"iterasyon": n, "olay": a["olay"], "tut": a["tut"], "sabit_tut": a["sabit_tut"],
             "yalniz_model": a["yalniz_model"], "yalniz_sabit": a["yalniz_sabit"], "p_mcnemar": a["p_mcnemar"],
             "tum_tut": e["y_tum"]["tut"], "tum_sabit": e["y_tum"]["sabit_tut"], "tum_olay": e["y_tum"]["olay"]}
        if "gpssize_karsi" in e:
            r["gpssiz_tut"] = e["gpssize_karsi"]["sabit_tut"]
            r["p_gpssize_karsi"] = e["gpssize_karsi"]["p_mcnemar"]
        rows.append(r); print(r)
        if n != "G0_gpssiz" and a["p_mcnemar"] < 0.05:
            print("doğrulamada ölçüt sağlandı:", n); break
    pd.DataFrame(rows).to_csv(OUT / "iterasyonlar.csv", index=False)


def exam(name):
    p = load(DEV)
    M = models(p)
    f = M[name](p); f0 = M["G0_gpssiz"](p)
    q = load(EXAM)
    res = {}
    for r in EXAM + ["toplam"]:
        qq = q if r == "toplam" else q[q.bolge == r]
        res[r] = ev(f, qq, f0)
        print(r, json.dumps(res[r]["y_ana"]), "GPS'siz:", res[r]["gpssize_karsi"]["sabit_tut"],
              "p(GPS>GPS'siz)", round(res[r]["gpssize_karsi"]["p_mcnemar"], 3))
    json.dump(res, open(OUT / f"sinav_{name}.json", "w"), indent=1)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--sinav"); a = ap.parse_args()
    exam(a.sinav) if a.sinav else iterate()
