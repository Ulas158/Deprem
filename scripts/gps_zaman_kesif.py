"""KEŞİF (karar vermez): farklı uyarı sürelerinde GPS S1 zaman isabeti.

Kilitli sınama sonucundan SONRA yapıldı; çok sayıda deneme olduğu için p değerleri düzeltmesiz
yorumlanmaz. Bir uyarı süresi burada iyi görünse bile yeni, görülmemiş veride ön kayıtla sınanmadan
doğru sayılmaz.

Uyarı süresi L: t günündeki indeks = son L gündeki en yüksek G1 (ya da ortalama).
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gps_zaman as G  # noqa: E402
from deprem import gps_zaman as gz  # noqa: E402

sig = G.load_signals()
tg = G.targets(G.load_catalog())
rows = []
for donem, per in (("2012-2016 (kilitli sınama)", gz.TEST), ("2009-2016 (tümü)", gz.INJ)):
    lo, hi = (int(gz.day_index(pd.Timestamp(p))) for p in per)
    ev = tg[(tg.day >= lo) & (tg.day <= hi)]
    base = [gz.g1_series(sig, r.latitude, r.longitude) for r in ev.itertuples()]
    for L in (1, 7, 14, 30, 60, 90):
        for how in ("max", "ort"):
            if L == 1 and how == "ort":
                continue
            ss = []
            for s in base:
                r = pd.Series(s).rolling(L, min_periods=1)
                x = (r.max() if how == "max" else r.mean()).to_numpy().copy()
                x[~np.isfinite(s)] = np.nan
                ss.append(x)
            res = gz.shift_test(ss, ev.day.to_numpy(), lo, hi)
            rows.append({"dönem": donem, "uyarı_süresi_gün": L, "özet": how, "n": res["n"], "k": res["k"],
                         "kazanç": round(res["kazanc"], 2), "p_kaydırma": round(res["p_kaydirma"], 3),
                         "ort_sıra": round(res["ort_u"], 3)})
df = pd.DataFrame(rows)
G.REP.mkdir(parents=True, exist_ok=True)
df.to_csv(G.REP / "kesif_uyari_suresi.csv", index=False)
print(df.to_string())
