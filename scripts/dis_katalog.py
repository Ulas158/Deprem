"""Yunanistan ve İtalya kataloğu (EMSC M≥2, 2003-2025 + USGS M≥4, 1900-2025), Türkiye ile aynı biçim."""
import logging, sys
from pathlib import Path
import pandas as pd
from deprem.catalog.clean import basic_clean, merge_sources, moment_magnitude
from deprem.catalog.sources import FetchSpec, fetch
from deprem.region import Region

REG = {"kb_pasifik": Region("Kuzeybatı Pasifik", 42.0, 49.0, -125.0, -116.0), "porto_riko": Region("Porto Riko", 17.0, 19.5, -68.0, -64.0), "japonya": Region("Japonya", 30.0, 46.0, 129.0, 146.0), "sili": Region("Şili", -45.0, -17.0, -76.0, -66.0), "meksika": Region("Meksika", 14.0, 33.0, -118.0, -86.0), "tayvan": Region("Tayvan", 21.5, 25.5, 119.5, 122.5), "iran": Region("İran", 25.0, 39.5, 44.0, 63.0), "kafkasya": Region("Kafkasya", 41.5, 44.5, 40.0, 50.0), "balkanlar": Region("Balkanlar", 41.8, 46.5, 19.0, 28.0), "intermountain": Region("Intermountain", 37.0, 46.0, -114.0, -108.0), "alaska": Region("Alaska güney-orta", 58.0, 63.0, -155.0, -140.0), "kaliforniya": Region("Kaliforniya", 32.0, 42.0, -125.0, -114.0), "yunanistan": Region("Yunanistan", 34.5, 41.8, 19.0, 25.5), "italya": Region("İtalya", 36.0, 47.2, 6.5, 18.6)}
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
for name in sys.argv[1:]:
    r = REG[name]; raw = Path(f"data/raw_{name}")
    if name in ("kaliforniya", "intermountain", "alaska", "kb_pasifik", "porto_riko"):
        e = fetch("usgs", FetchSpec(r, pd.Timestamp("2003-01-01", tz="UTC"), pd.Timestamp("2026-01-01", tz="UTC"), 2.0, chunk="30D"), raw / "kucuk")
    else:
        e = fetch("emsc", FetchSpec(r, pd.Timestamp("2003-01-01", tz="UTC"), pd.Timestamp("2026-01-01", tz="UTC"), 2.5 if name in ("japonya", "sili", "meksika", "tayvan") else 2.0, chunk="30D"), raw)
    u = fetch("usgs", FetchSpec(r, pd.Timestamp("1900-01-01", tz="UTC"), pd.Timestamp("2026-01-01", tz="UTC"), 4.0, chunk="3650D"), raw)
    m = merge_sources([basic_clean(f, r) for f in (u, e)], priority=("emsc", "usgs")) if name not in ("kaliforniya", "intermountain", "alaska", "kb_pasifik", "porto_riko") else basic_clean(pd.concat([e, u[u.time < pd.Timestamp("2003-01-01", tz="UTC")]]), r)
    m["mw_best"] = moment_magnitude(m)
    Path("data/processed").mkdir(exist_ok=True)
    m.to_csv(f"data/processed/{name}_catalog.csv.gz", index=False)
    print(name, len(m))
