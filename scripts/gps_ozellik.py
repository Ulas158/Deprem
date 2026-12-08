"""Her GNSS istasyonu için aylık (ay başı) hız ve geçici sinyal özellikleri; yalnız geçmiş veri."""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd
from deprem.observations import gnss as g

RAW = Path("data/raw/gnss")
T0 = np.round(np.arange(2011.5, 2026.0, 1 / 12), 4)


def one(row):
    site, lat, lon = row
    p = RAW / "tenv3" / f"{site}.EU.tenv3"
    if not p.exists():
        return []
    try:
        ts = g.read_tenv3(p)
    except Exception:
        return []
    st = STEPS.get(site, np.array([]))
    out = []
    for t0 in T0:
        f = g.station_year_features(ts, st, float(t0))
        if f:
            out.append({"site": site, "lat": lat, "lon": lon, "t0": t0, **f})
    return out


steps = g.read_steps(RAW / "steps.txt")
STEPS = {s: q["t"].to_numpy() for s, q in steps.groupby("site")}
if __name__ == "__main__":
    s = pd.read_csv(RAW / "sites_turkey.csv")
    with ProcessPoolExecutor(4) as ex:
        res = list(ex.map(one, s[["site", "lat", "lon"]].itertuples(index=False, name=None), chunksize=4))
    df = pd.DataFrame([r for rr in res for r in rr])
    df.to_csv(RAW / "istasyon_aylik.csv.gz", index=False)
    print(df.shape, df.site.nunique())
