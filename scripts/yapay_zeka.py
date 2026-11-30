"""Yapay zekâ adımı, 2. kısım: "bu kesimde önümüzdeki H yılda büyük deprem (M6,8+) olur mu?" modeli.

Veri: sentetik.py'nin uzun serbest koşuları (istatistiksel ayarın en iyi 5 ayarı, oran_ayar.py), her biri
10.000 yıl. Her yıl ve her ana kesim (Ganos ... Düzce) bir örnek. Girdiler:
  * kesimin ve iki komşusunun ortalama doluluğu ve en dolu %10'luk diliminin doluluğu (fizik modelinin durumu);
  * kesimi kıran son büyük depremden bu yana geçen süre ve o depremin büyüklüğü;
  * son 10 yılda kesimdeki M6-6,8 sayısı ve son 1 yılda M5+ sayısı (öncü etkinlik).
Hedef: H = 1, 5, 10, 30 yıl içinde kesimi kıran M6,8+ olması. Model: gradyan artırmalı karar ağaçları.
Eğitim: her ayarın 1. tohumu; sınav: 2. tohumu (model hiç görmedi). Karşılaştırma ölçütleri:
  * Poisson: kesimin uzun dönem ortalama sıklığı (hafızasız tahmin);
  * yenilenme: yalnız "son depremden beri geçen süre" ile aynı model (doluluk bilgisi yok).
Olasılıklar izotonik yöntemle ayarlanır (ayarlara göre gruplu çapraz katlama). Puan: Brier beceri puanı (Poisson'a göre; 0 = Poisson kadar, > 0 daha iyi), ROC eğrisi altı alan.
Kullanım: python scripts/yapay_zeka.py
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.calibration import CalibratedClassifierCV
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.model_selection import GroupKFold
from sklearn.metrics import brier_score_loss, roc_auc_score

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import yukleme as y  # noqa: E402

VERI = ROOT / "data" / "sentetik"
AYARLAR = ["o2", "o16", "o9", "o7", "o19"]
UFUK = [1, 5, 10, 30]
ADLAR = [k[0] for k in y.KESIMLER]
ISINMA = 200  # her koşunun ilk 200 yılı atlanır
GIRDI = ["kesim", "dol", "p90", "dol_b", "p90_b", "dol_d", "p90_d", "gecen", "son_mw", "n_m6_10", "n_m5_1"]
YENILENME = ["kesim", "gecen"]


def ornekler(dol: pd.DataFrame, kat: pd.DataFrame, isinma: float = ISINMA) -> pd.DataFrame:
    """Yıllık doluluk tablosu + katalog -> (yıl, kesim) örnekleri (girdiler ve hedefler)."""
    t = dol.t.to_numpy()
    b = kat[kat.mw >= 6.8]
    kapsar = [[int(q) for q in str(s).split(",") if q not in ("", "-1")] for s in b.kesimler]
    out = []
    for k, ad in enumerate(ADLAR):
        if ad not in dol:
            continue
        tb = np.array([e for e, ks in zip(b.t, kapsar) if k in ks])
        mb = np.array([m for m, ks in zip(b.mw, kapsar) if k in ks])
        i = np.searchsorted(tb, t, side="right")  # t'ye kadar (dahil) olan büyük deprem sayısı
        gecen = np.where(i > 0, t - tb[np.maximum(i - 1, 0)], np.nan)
        son_mw = np.where(i > 0, mb[np.maximum(i - 1, 0)], np.nan)
        sonraki = np.where(i < len(tb), tb[np.minimum(i, len(tb) - 1)] - t, np.inf)
        k6 = np.sort(kat.t[(kat.kesim == k) & (kat.mw >= 6.0) & (kat.mw < 6.8)].to_numpy())
        k5 = np.sort(kat.t[(kat.kesim == k) & (kat.mw >= 5.0)].to_numpy())
        n6 = np.searchsorted(k6, t, side="right") - np.searchsorted(k6, t - 10, side="right")
        n5 = np.searchsorted(k5, t, side="right") - np.searchsorted(k5, t - 1, side="right")
        kb, kd = ADLAR[max(k - 1, 0)], ADLAR[min(k + 1, len(ADLAR) - 1)]
        d = pd.DataFrame({"t": t, "kesim": k, "dol": dol[ad], "p90": dol[ad + "_p90"],
                          "dol_b": dol[kb], "p90_b": dol[kb + "_p90"], "dol_d": dol[kd], "p90_d": dol[kd + "_p90"],
                          "gecen": gecen, "son_mw": son_mw, "n_m6_10": n6, "n_m5_1": n5, "sonraki": sonraki})
        out.append(d)
    d = pd.concat(out, ignore_index=True)
    son = t.max()
    for H in UFUK:
        d[f"y{H}"] = (d.sonraki <= H).astype(float)
        d.loc[(d.sonraki > H) & (d.t + H > son), f"y{H}"] = np.nan  # sansürlü
    return d[d.t > t.min() + isinma] if isinma > 0 else d


def veri(tohum):
    ds = []
    for a in AYARLAR:
        f, g = VERI / f"doluluk_{a}_s{tohum}.parquet", VERI / f"katalog_{a}_s{tohum}.parquet"
        if f.exists() and g.exists():
            d = ornekler(pd.read_parquet(f), pd.read_parquet(g))
            d["ayar"] = a
            ds.append(d)
    return pd.concat(ds, ignore_index=True)


def model():
    return HistGradientBoostingClassifier(max_iter=300, learning_rate=0.05, max_leaf_nodes=31,
                                          min_samples_leaf=200, l2_regularization=1.0, random_state=0,
                                          categorical_features=[0])


def main():
    egit, sinav = veri(1), veri(2)
    print("eğitim örnek", len(egit), "sınav örnek", len(sinav), "ayarlar", sorted(egit.ayar.unique()), flush=True)
    sonuc, modeller = [], {}
    for H in UFUK:
        e, s = egit.dropna(subset=[f"y{H}"]), sinav.dropna(subset=[f"y{H}"])
        # Poisson: kesim başına eğitimdeki sıklık
        oran = e.groupby("kesim")[f"y{H}"].mean()
        p_poi = s.kesim.map(oran).to_numpy()
        bs_poi = brier_score_loss(s[f"y{H}"], p_poi)
        sat = {"ufuk": H, "olay_orani_sinav": float(s[f"y{H}"].mean()), "brier_poisson": bs_poi}
        for ad, g in (("yenilenme", YENILENME), ("yapay_zeka", GIRDI)):
            # olasılık ayarı (izotonik): ayarlara göre gruplu çapraz katlama; komşu yıllar aynı katta kalır
            kat = list(GroupKFold(n_splits=e.ayar.nunique()).split(e[g], e[f"y{H}"], e.ayar))
            mdl = CalibratedClassifierCV(model(), method="isotonic", cv=kat).fit(e[g], e[f"y{H}"])
            p = mdl.predict_proba(s[g])[:, 1]
            bs = brier_score_loss(s[f"y{H}"], p)
            sat[f"brier_{ad}"] = bs
            sat[f"beceri_{ad}"] = 1 - bs / bs_poi
            sat[f"auc_{ad}"] = roc_auc_score(s[f"y{H}"], p)
            if ad == "yapay_zeka":
                modeller[H] = mdl
                # güvenilirlik: tahmin dilimlerine göre gerçekleşen oran
                q = pd.qcut(p, 10, duplicates="drop")
                sat["guvenilirlik"] = [(float(a), float(b)) for a, b in
                                       zip(pd.Series(p).groupby(q, observed=True).mean(),
                                           s[f"y{H}"].groupby(q, observed=True).mean().to_numpy())]
        sonuc.append(sat)
        print(H, "yıl:", {k: (round(v, 3) if isinstance(v, float) else v) for k, v in sat.items() if k != "guvenilirlik"},
              flush=True)
    (ROOT / "reports" / "tables" / "yapay_zeka_sentetik_sinav.json").write_text(
        json.dumps(sonuc, ensure_ascii=False, indent=1))
    import pickle
    with open(ROOT / "data" / "sentetik" / "yapay_zeka_modelleri.pkl", "wb") as g:
        pickle.dump({"modeller": modeller, "girdi": GIRDI}, g)


if __name__ == "__main__":
    main()
