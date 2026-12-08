"""İterasyon turu: Marmara eğitim (2003-2015) / doğrulama (2016-2025); kilitli bölgeler yalnız --sinav ile.

Ön kayıt: docs/onkayit_iterasyon.md.

    python scripts/iterasyon.py                 # iterasyonlar (yalnız Marmara)
    python scripts/iterasyon.py --sinav I3      # dondurulan modelle kilitli bölgeler (bir kez)
"""

from __future__ import annotations

import argparse
import json
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import PoissonRegressor
from sklearn.preprocessing import StandardScaler

from deprem import iterasyon as it
from deprem.region import SUBREGIONS

warnings.filterwarnings("ignore")
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "runs" / "iterasyon"
TRAIN_END = 2015
SINAV = ["bati_anadolu", "dogu_anadolu", "kaf_orta"]


def static_score(p):
    return p.kendi_uzun.to_numpy() + 0.01 * p.komsu_uzun.to_numpy()


ALL = None


def feats_all(p):
    return [c for c in p.columns if c not in ("parca", "pencere", "yil", "y_ana", "y_tum", "lat", "lon")]


def glm(cols, target="y_ana", alpha=1e-3):
    def fit(tr):
        sc = StandardScaler().fit(tr[cols])
        m = PoissonRegressor(alpha=alpha, max_iter=1000).fit(sc.transform(tr[cols]), tr[target])
        return lambda p: m.predict(sc.transform(p[cols]))
    return fit


def hgb(cols, target="y_ana", **kw):
    def fit(tr):
        m = HistGradientBoostingRegressor(loss="poisson", random_state=0, **kw).fit(tr[cols], tr[target])
        return lambda p: m.predict(p[cols])
    return fit


def rank_avg(*fits):
    def fit(tr):
        fs = [f(tr) for f in fits]

        def pred(p):
            from scipy.stats import rankdata
            return np.mean([rankdata(f(p)) / len(p) for f in fs], 0)
        return pred
    return fit


def iterations(p):
    F = feats_all(p)
    time_cols = [c for c in F if c not in it.FEATURES_STATIC]
    return {
        "I1_etas_artı_sabit": glm(["kendi_uzun", "komsu_uzun", "etas"]),
        "I2_dogrusal_tum": glm(F),
        "I3_agac_tum": hgb(F, max_depth=3, learning_rate=0.05, max_iter=200, min_samples_leaf=200),
        "I4_agac_tum_tum_M4_ile": hgb(F, target="y_tum", max_depth=3, learning_rate=0.05, max_iter=200,
                                       min_samples_leaf=200),
        "I5_dogrusal_tum_M4_ile": glm(F, target="y_tum"),
        "I6_agac_sig": hgb(F, max_depth=2, learning_rate=0.03, max_iter=150, min_samples_leaf=500,
                           l2_regularization=1.0),
        "I7_karma": rank_avg(glm(F, target="y_tum"), hgb(F, target="y_tum", max_depth=3, learning_rate=0.05,
                                                         max_iter=200, min_samples_leaf=200)),
        "I8_zaman_ozellikleri_artı_sabit": glm(["kendi_uzun", "komsu_uzun"] + [c for c in time_cols
                                                if "oran" in c or "son" in c or c == "etas"], target="y_tum"),
    }


def run_iterations():
    p = pd.read_pickle(OUT / "panel_marmara.pkl")
    tr = p[p.yil <= TRAIN_END]
    va = p[p.yil > TRAIN_END]
    th_s = it.threshold(static_score(tr))
    rows = []
    for name, fit in iterations(p).items():
        f = fit(tr)
        sv, ss = f(va), static_score(va)
        th, th_s = it.threshold(sv), it.threshold(ss)  # sapma 1: eşit alarm payı (dönemin kendi skorlarından)
        r = {"iterasyon": name}
        for tgt in ("y_ana", "y_tum"):
            e = it.evaluate(sv, ss, va[tgt].to_numpy(), th, th_s)
            r.update({f"{tgt}_{k}": v for k, v in e.items()})
        rows.append(r)
        print(name, {k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items() if k.startswith("y_ana")})
        if r["y_ana_p_mcnemar"] < 0.05:
            print("doğrulamada ölçüt sağlandı, duruluyor:", name)
            break
    R = pd.DataFrame(rows)
    R.to_csv(OUT / "iterasyonlar.csv", index=False)
    return R


def run_exam(name):
    p = pd.read_pickle(OUT / "panel_marmara.pkl")
    fit = iterations(p)[name]
    tr = p  # dondurma: Marmara 2003-2025 tamamıyla yeniden eğitilir
    f = fit(tr)
    th = it.threshold(f(tr))
    th_s = it.threshold(static_score(tr))
    res = {}
    for reg in SINAV:
        path = OUT / f"panel_{reg}.pkl"
        if not path.exists():
            q, meta = it.build_panel(SUBREGIONS[reg], mc=3.1)
            q.to_pickle(path)
        q = pd.read_pickle(path)
        q = q[q.yil >= 2010]
        # bölgeye özgü eşik: modelin ve sabit haritanın bölge 2003-2009 dağılımından değil, aynı %5 payından
        sc, ss = f(q), static_score(q)
        th_r, ths_r = np.quantile(sc, 0.95), np.quantile(ss, 0.95)
        res[reg] = {t: it.evaluate(sc, ss, q[t].to_numpy(), th_r, ths_r) for t in ("y_ana", "y_tum")}
        print(reg, res[reg])
    json.dump(res, open(OUT / f"sinav_{name}.json", "w"), indent=1, ensure_ascii=False)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--sinav", default=None)
    a = ap.parse_args()
    if a.sinav:
        run_exam(a.sinav)
    else:
        run_iterations()
