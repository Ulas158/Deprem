"""Yapay zekâ adımı, 4. kısım: gerçek sınav ve İstanbul tahmini.

Girdi: gecmis.py koşuları (5 ayar x 4 tohum; gerçek tarihle zorlanmış, yıllık doluluk) ve yapay_zeka.py modelleri
(yalnız sentetik katalogla eğitildi; gerçek veriyle hiç ayarlanmadı).
1) Gerçek sınav 1900-2026: her yıl ve kesim için modelin H yıllık olasılığı, gerçekte o kesimi kıran M6,8+ ile
   karşılaştırılır (1912 Mürefte-Şarköy, 1999 İzmit, 1999 Düzce). Kıyas: Poisson (1500-1895 eğitim sıklığı).
   Ayrıca 1999 İzmit öncesi (1999,0) kesim sıralaması ve 2019 / 2025 Silivri öncesi Kumburgaz-Orta Marmara durumu.
2) Bugün (2026,91) için kesim başına 1, 5, 10, 30 yıl olasılığı: 20 koşunun dağılımı (ortanca ve %10-%90 aralığı).
Kullanım: python scripts/tahmin.py [--esik 1] [--hepsi]  (esik: kabul için en çok sahte M6,8+ sayısı)
"""
from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from deprem.mekanik import ozumseme as oz  # noqa: E402
import yukleme as y  # noqa: E402
import yapay_zeka as yz  # noqa: E402
import gecmis  # noqa: E402

VERI = ROOT / "data" / "sentetik"
OUT = ROOT / "reports" / "tables"
POISSON_EGITIM = np.array([2, 3, 1, 3, 4, 4, 1]) / 395.0  # 1500-1895, kesim başına yıllık sıklık


def gercek_buyukler():
    ag, _, kn = y.ag_kur(np.ones(len(y.KESIMLER)))
    x = ag.cells.x_km.to_numpy()
    ol, _ = oz.cizelge(ag, ROOT, 1900, gecmis.SIMDI, 1895, 3.0, puan_tarihsel=(), sinav_tarihsel=())
    j0 = np.flatnonzero(kn >= 0)
    out = []
    for o in ol:
        if o.tip == "buyuk" and o.mw >= 6.8:
            out.append((o.t, o.mw, sorted({int(kn[i]) for i in j0 if o.x0 - 1 <= x[i] <= o.x1 + 1})))
    return out


def main():
    md = pickle.load(open(VERI / "yapay_zeka_modelleri.pkl", "rb"))
    modeller, girdi = md["modeller"], md["girdi"]
    gb = gercek_buyukler()
    print("gerçek M6,8+ 1900-2026:", [(round(t, 1), mw, k) for t, mw, k in gb], flush=True)
    tum = []
    for a in yz.AYARLAR:
        for s in range(1, 31):
            f, g = VERI / f"gecmis_doluluk_{a}_s{s}.parquet", VERI / f"gecmis_katalog_{a}_s{s}.parquet"
            if not (f.exists() and g.exists()):
                continue
            kat = pd.read_parquet(g)
            # gözlemle koşullama (yaklaşık Bayes, ret): 1900'den bu yana gerçekte olmamış kendiliğinden M6,8+
            # üreten koşu, gerçek geçmişle çelişir; tahmine yalnız çelişmeyen koşular girer
            sahte = int(((kat.mw >= 6.8) & ~kat.zorla & (kat.t >= 1900)).sum())
            d = yz.ornekler(pd.read_parquet(f), kat, isinma=0)
            d["sahte"] = sahte
            for H in yz.UFUK:
                d[f"p{H}"] = modeller[H].predict_proba(d[girdi])[:, 1]
            d["ayar"], d["tohum"] = a, s
            tum.append(d)
    d = pd.concat(tum, ignore_index=True)
    ks = d.groupby(["ayar", "tohum"]).sahte.first()
    print("koşu sayısı", len(ks), "kabul (1900 sonrası sahte M6,8+ yok)", int((ks == 0).sum()), flush=True)
    rapor_kosu = {f"{a}_s{s}": int(v) for (a, s), v in ks.items()}
    esik = int(sys.argv[sys.argv.index("--esik") + 1]) if "--esik" in sys.argv else 0
    if (ks <= esik).sum() >= 3 and "--hepsi" not in sys.argv:
        d = d[d.sahte <= esik]
    # gerçek hedef: t'den sonraki H yılda gerçekte kesimi kıran M6,8+
    for H in yz.UFUK:
        yv = np.zeros(len(d))
        for t0, _, ks in gb:
            yv[(d.kesim.isin(ks)) & (d.t < t0) & (d.t + H >= t0)] = 1
        d[f"g{H}"] = yv
        d.loc[d.t + H > gecmis.SIMDI, f"g{H}"] = np.nan
    rapor = {"kosu_sahte_1900": rapor_kosu, "kullanilan_kosu": int(d.groupby(["ayar", "tohum"]).ngroups),
             "gercek_buyukler": [(t, mw, k) for t, mw, k in gb], "sinav": [], "anlar": {}, "simdi": {}}
    for H in yz.UFUK:
        e = d.dropna(subset=[f"g{H}"])
        e = e[e.t < gecmis.SIMDI - 0.5]
        # topluluk ortalaması (koşular arası) -> (yıl, kesim) başına tek tahmin
        q = e.groupby(["t", "kesim"]).agg(p=(f"p{H}", "mean"), g=(f"g{H}", "first")).reset_index()
        p_poi = 1 - np.exp(-POISSON_EGITIM[q.kesim.to_numpy()] * H)
        bs, bp = float(np.mean((q.p - q.g) ** 2)), float(np.mean((p_poi - q.g) ** 2))
        # olay anlarındaki ortalama olasılık / olaysız anlardaki
        r = {"ufuk": H, "n": len(q), "olay_orani": float(q.g.mean()), "brier_yz": bs, "brier_poisson": bp,
             "beceri": 1 - bs / bp, "p_olay_once": float(q.p[q.g == 1].mean()), "p_olaysiz": float(q.p[q.g == 0].mean()),
             "poi_olay_once": float(p_poi[q.g == 1].mean()), "poi_olaysiz": float(p_poi[q.g == 0].mean())}
        rapor["sinav"].append(r)
        print("gerçek sınav", {k: round(v, 3) if isinstance(v, float) else v for k, v in r.items()}, flush=True)
    for t in (1912.0, 1999.0, 2019.0, 2025.0, gecmis.SIMDI):
        z = d[np.isclose(d.t, t)]
        tab = {}
        for k, ad in enumerate(yz.ADLAR):
            zk = z[z.kesim == k]
            tab[ad] = {"doluluk": float(zk.dol.median()), "doluluk_p90": float(zk.p90.median()),
                       **{f"p{H}": [float(np.percentile(zk[f"p{H}"], q)) for q in (10, 50, 90)] for H in yz.UFUK},
                       **{f"poisson{H}": float(1 - np.exp(-POISSON_EGITIM[k] * H)) for H in yz.UFUK}}
        rapor["anlar"][str(t)] = tab
        print(t, {ad: (round(v["doluluk"], 2), [round(x, 3) for x in v["p30"]]) for ad, v in tab.items()}, flush=True)
    (OUT / ("tahmin_yapay_zeka.json" if esik == 0 else f"tahmin_yapay_zeka_esik{esik}.json")).write_text(json.dumps(rapor, ensure_ascii=False, indent=1, default=float))
    if esik == 0:
        d.to_parquet(VERI / "tahmin_yillik.parquet")


if __name__ == "__main__":
    main()
