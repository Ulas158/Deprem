import sys, json
sys.argv = ["x"]
sys.path.insert(0, "/home/user/Deprem/src"); sys.path.insert(0, "/home/user/Deprem/scripts")
import numpy as np, pandas as pd
import ileri_geri as I
from deprem.mekanik import ozumseme as oz
M = I.M
out = []
for ag in ("d0_173", "d0_196", "d0_227"):
    son = json.loads((oz.KALICI / f"ileri_geri_{ag}_anlamli.jsonl").read_text().splitlines()[-1])
    th = {**oz.baslangic_theta(), "zayif": 0.0, **oz.birim_to_theta(np.array(son["u"]), I.PAR)}
    r = M.degerlendir("kucuk", ag, th, 1, sinav=True)
    d = pd.DataFrame(r["kayit"]); d = d[d.tip == "kucuk"].copy()
    d["ag"] = ag
    out.append(d[["ag", "t", "mw", "puan", "zaman_hata", "dT"]])
    print(ag, len(d), flush=True)
d = pd.concat(out)
d.to_csv("/home/user/Deprem/reports/tables/ileri_geri_buyukluk_kayit.csv", index=False)
d["mut"] = np.where(d.zaman_hata < 3, d.zaman_hata * d.dT, np.inf)
d["dT"] = d.dT.fillna(0)
rows = []
for puan in ("ayar", "sinav"):
    for lo, hi in ((2.0, 3.0), (3.0, 4.0), (4.0, 9.0)):
        for etik, w in (("1yil", 1.0), ("1ay", 1 / 12)):
            x = d[(d.puan == puan) & (d.mw >= lo) & (d.mw < hi) & (d.dT > 2 * w)]
            if len(x) == 0:
                rows.append(dict(donem=puan, M=f"{lo}-{hi}", pay=etik, n=0)); continue
            rows.append(dict(donem=puan, M=f"{lo}-{hi}", pay=etik, n=len(x), model=round(float((x.mut <= w).mean()), 3),
                             sans=round(float(np.minimum(2 * w / x.dT, 1).mean()), 3)))
t = pd.DataFrame(rows); print(t.to_string())
t.to_csv("/home/user/Deprem/reports/tables/ileri_geri_buyukluk.csv", index=False)
