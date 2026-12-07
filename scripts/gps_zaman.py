"""GPS sinyalleri ve Marmara M≥4 deprem zamanları (ön kayıt: docs/onkayit_gps_zaman.md).

Kullanım:
    python scripts/gps_zaman.py veri          # NGL GPS + USGS/EMSC/AFAD katalog indir
    python scripts/gps_zaman.py sinyal        # nedensel artıklar ve S1/S2 (önbellek)
    python scripts/gps_zaman.py test --donem kal      # ayar dönemi (2009-2011)
    python scripts/gps_zaman.py test --donem sinav    # kilitli sınama (2012-2016), bir kez
    python scripts/gps_zaman.py test --donem sinav_ozgun  # ilk ön kayıttaki 2017-2026
    python scripts/gps_zaman.py enjeksiyon    # yapay yavaş kayma ile duyarlılık
    python scripts/gps_zaman_kesif.py         # keşif: farklı uyarı süreleri (karar vermez)
Rapor: reports/gps_zaman.md (elle yazıldı; sayılar data/gps_zaman/*.json ve reports/gps_zaman/*.csv).
"""

from __future__ import annotations

import argparse
import json
import logging
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from deprem import gps_zaman as gz
from deprem.catalog.clean import basic_clean, decluster_gardner_knopoff, merge_sources
from deprem.catalog.sources import FetchSpec, fetch
from deprem.geo import haversine_km
from deprem.marmara_kirilmalar import load_parcalar
from deprem.region import Region

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw" / "gnss"
OUT = ROOT / "data" / "gps_zaman"
REP = ROOT / "reports" / "gps_zaman"
NGL = "https://geodesy.unr.edu"
STA_BOX = (39.3, 41.8, 25.5, 31.5)
FIT_BOX = Region("MarmaraGPS", 38.5, 42.5, 24.0, 32.5, 70)
TARGET = Region("Geniş Marmara (sınama)", 39.5, 41.5, 25.5, 31.0, 40.0)
log = logging.getLogger("gps_zaman")


# ------------------------------------------------------------------ veri
def cmd_veri(_):
    RAW.mkdir(parents=True, exist_ok=True)
    (RAW / "tenv3").mkdir(exist_ok=True)
    for name in ("DataHoldings.txt", "steps.txt"):
        if not (RAW / name).exists():
            subprocess.run(["curl", "-sS", "-m", "300", "-o", str(RAW / name),
                            f"{NGL}/NGLStationPages/{name}"], check=True)
    sites = station_table()["site"]
    for s in sites:
        p = RAW / "tenv3" / f"{s}.EU.tenv3"
        if not p.exists():
            subprocess.run(["curl", "-sS", "-m", "120", "-o", str(p),
                            f"{NGL}/gps_timeseries/IGS20/tenv3/EU/{s}.EU.tenv3"], check=False)
    raw = ROOT / "data" / "raw"
    s, e = pd.Timestamp("2008-01-01", tz="UTC"), pd.Timestamp("2026-12-01", tz="UTC")
    frames = []
    for src, ch in (("usgs", "3650D"), ("emsc", "180D"), ("isc_afad", "180D")):
        frames.append(fetch(src, FetchSpec(FIT_BOX, s, e, 2.5, chunk=ch), raw))
        log.info("%s: %d olay", src, len(frames[-1]))
    cat = merge_sources([basic_clean(f) for f in frames])
    cat = cat[(cat.depth_km <= 40) & (cat.mag >= 3.0)].reset_index(drop=True)
    cat["independent"] = decluster_gardner_knopoff(cat)
    OUT.mkdir(parents=True, exist_ok=True)
    cat.to_csv(OUT / "katalog.csv.gz", index=False)
    log.info("katalog: %d olay (M≥3)", len(cat))


def station_table() -> pd.DataFrame:
    rows = []
    for line in (RAW / "DataHoldings.txt").read_text(errors="ignore").splitlines()[1:]:
        f = line.split()
        if len(f) < 11:
            continue
        lat, lon = float(f[1]), (float(f[2]) + 180) % 360 - 180
        if STA_BOX[0] <= lat <= STA_BOX[1] and STA_BOX[2] <= lon <= STA_BOX[3]:
            rows.append({"site": f[0], "lat": lat, "lon": lon, "basla": f[7], "bitis": f[8],
                         "n_gun": int(f[10])})
    return pd.DataFrame(rows)


def load_catalog() -> pd.DataFrame:
    cat = pd.read_csv(OUT / "katalog.csv.gz")
    cat["time"] = pd.to_datetime(cat["time"], utc=True, format="ISO8601")
    return cat


def targets(cat: pd.DataFrame) -> pd.DataFrame:
    t = cat[TARGET.contains(cat) & (cat["depth_km"] <= 40) & (cat["mag"] >= 4.0)
            & cat["independent"]].copy()
    t["day"] = gz.day_index(t["time"])
    return t.reset_index(drop=True)


# ------------------------------------------------------------------ sinyal
def load_stations():
    steps = gz.read_steps(RAW / "steps.txt")
    st = []
    for s in station_table()["site"]:
        p = RAW / "tenv3" / f"{s}.EU.tenv3"
        if p.exists():
            x = gz.read_station(p, steps)
            if x is not None:
                st.append(x)
    return st


def cmd_sinyal(_):
    st = load_stations()
    log.info("%d istasyon okunuyor", len(st))
    R = np.stack([gz.causal_residuals(s) for s in st])
    np.save(OUT / "artik.npy", R.astype(np.float32))
    sig = gz.build_signals(st, R)
    np.savez_compressed(OUT / "sinyal.npz", ve=sig.ve.astype(np.float32), vn=sig.vn.astype(np.float32),
                        z1=sig.z1.astype(np.float32))
    sig.sta.to_csv(OUT / "istasyonlar.csv", index=False)
    log.info("sinyal hazır: geçerli S1 istasyon-gün = %d", int(np.isfinite(sig.z1).sum()))


def load_signals() -> gz.Signals:
    z = np.load(OUT / "sinyal.npz")
    sta = pd.read_csv(OUT / "istasyonlar.csv")
    return gz.Signals(sta, z["ve"].astype(float), z["vn"].astype(float), z["z1"].astype(float))


# ------------------------------------------------------------------ test
def run_test(sig, tg, period, label):
    lo, hi = (gz.day_index(pd.Timestamp(p)) for p in period)
    lo, hi = int(lo), int(hi)
    ev = tg[(tg["day"] >= lo) & (tg["day"] <= hi)].reset_index(drop=True)
    out = {"donem": label, "n_hedef": len(ev)}

    # S1
    s1 = [gz.g1_series(sig, r.latitude, r.longitude) for r in ev.itertuples()]
    r1 = gz.shift_test(s1, ev["day"].to_numpy(), lo, hi)
    ev["u_s1"] = np.nan
    ev["g1"] = [s[d] for s, d in zip(s1, ev["day"])]
    ev["u_s1"] = [gz.rank_in(s, d, lo, hi) for s, d in zip(s1, ev["day"])]
    ev["g1_30g_max"] = [np.nanmax(s[max(d - 30, 0):d + 1]) if np.isfinite(s[max(d - 30, 0):d + 1]).any()
                        else np.nan for s, d in zip(s1, ev["day"])]
    out["S1"] = {k: v for k, v in r1.items() if k != "u"}
    # ikincil: 30 günlük en yüksek değer, M≥4,5
    s1max = []
    for s in s1:
        x = pd.Series(s).rolling(31, min_periods=1).max().to_numpy().copy()
        x[~np.isfinite(s)] = np.nan
        s1max.append(x)
    out["S1_30g_max"] = {k: v for k, v in gz.shift_test(s1max, ev["day"].to_numpy(), lo, hi).items() if k != "u"}
    big = ev["mag"].to_numpy() >= 4.5
    if big.sum():
        out["S1_M45"] = {k: v for k, v in gz.shift_test([s for s, b in zip(s1, big) if b],
                                                         ev["day"].to_numpy()[big], lo, hi).items() if k != "u"}

    # S2
    seg = load_parcalar()
    g2 = {}
    geo = {}
    for s in seg.itertuples():
        g2[s.parca], nN, nS = gz.g2_series(sig, s)
        geo[s.parca] = (nN, nS)
    ev["parca"] = None
    best = np.full(len(ev), np.inf)
    for s in seg.itertuples():
        perp, along, L, _ = gz.segment_geometry(s, ev["latitude"].to_numpy(), ev["longitude"].to_numpy())
        alc = np.clip(along, 0, L)
        dist = np.hypot(perp, along - alc)
        m = (dist <= gz.S2_EVENT_KM) & (dist < best)
        ev.loc[m, "parca"] = s.parca
        best[m] = dist[m]
    e2 = ev[ev["parca"].notna()]
    s2 = [g2[p] for p in e2["parca"]]
    r2 = gz.shift_test(s2, e2["day"].to_numpy(), lo, hi)
    out["S2"] = {k: v for k, v in r2.items() if k != "u"}
    ev["u_s2"] = np.nan
    ev.loc[e2.index, "u_s2"] = [gz.rank_in(g2[p], d, lo, hi) for p, d in zip(e2["parca"], e2["day"])]
    out["S2_parca_istasyon"] = {k: {"kuzey": int(a), "guney": int(b),
                                    "gecerli_gun": int(np.isfinite(g2[k][lo:hi + 1]).sum())}
                                for k, (a, b) in geo.items()}
    out["S1_ASS"] = gz.molchan_ass(r1["u"])
    out["S2_ASS"] = gz.molchan_ass(r2["u"])
    return out, ev


def cmd_test(args):
    sig = load_signals()
    tg = targets(load_catalog())
    period, label = {"kal": (gz.CAL, "kal"), "sinav": (gz.TEST, "sinav"),
                     "sinav_ozgun": (gz.TEST_OZGUN, "sinav_ozgun")}[args.donem]
    if label != "kal" and (OUT / f"sonuc_{label}.json").exists() and not args.zorla:
        raise SystemExit("Sınama zaten bir kez hesaplandı (ön kayıt). --zorla yalnız yeniden üretim için.")
    out, ev = run_test(sig, tg, period, label)
    REP.mkdir(parents=True, exist_ok=True)
    (OUT / f"sonuc_{label}.json").write_text(json.dumps(out, indent=2, ensure_ascii=False, default=float))
    ev.drop(columns=[c for c in ev.columns if c in ("time",)]).assign(
        tarih=ev["time"].dt.strftime("%Y-%m-%d")).to_csv(REP / f"depremler_{label}.csv", index=False)
    print(json.dumps(out, indent=2, ensure_ascii=False, default=float))


# ------------------------------------------------------------------ enjeksiyon
def cmd_enjeksiyon(args):
    st = load_stations()
    R = np.load(OUT / "artik.npy").astype(float)
    sig = load_signals()
    cat = load_catalog()
    lo, hi = (int(gz.day_index(pd.Timestamp(p))) for p in gz.INJ)
    loc = cat[TARGET.contains(cat) & (cat["time"] < pd.Timestamp("2017-01-01", tz="UTC"))]
    rng = np.random.default_rng(7)
    lat_s, lon_s = sig.sta["lat"].to_numpy(), sig.sta["lon"].to_numpy()
    rows = []
    tries = 0
    while len(rows) < args.n and tries < 50 * args.n:
        tries += 1
        r = loc.iloc[rng.integers(len(loc))]
        g = gz.g1_series(sig, r.latitude, r.longitude)
        d_end = int(rng.integers(lo + 400, hi - 5))
        if not np.isfinite(g[d_end + 1]):
            continue
        sel = np.flatnonzero(haversine_km(r.latitude, r.longitude, lat_s, lon_s) <= gz.R_S1_KM)
        az = rng.uniform(0, 2 * np.pi)
        ref = g[lo:hi + 1]
        ref = np.sort(ref[np.isfinite(ref)])
        row = {"lat": r.latitude, "lon": r.longitude, "gun": d_end, "n_ist": len(sel)}
        for A in (2.0, 4.0, 8.0):
            Rn = R.copy()
            for i in sel:
                s = st[i]
                ramp = np.clip((s.day - (d_end - 30)) / 30.0, 0, 1) * A
                s2 = gz.Station(s.site, s.lat, s.lon, s.day, s.e + ramp * np.cos(az),
                                s.n + ramp * np.sin(az), s.u, s.steps)
                Rn[i] = gz.causal_residuals(s2)
            Rc = gz.common_mode(Rn[:, :, : d_end + 2])
            zs = []
            for i in sel:
                ve = gz.trailing_slope(Rc[i, 0])[d_end + 1]
                vn = gz.trailing_slope(Rc[i, 1])[d_end + 1]
                v = np.hypot(sig.ve[i], sig.vn[i]).copy()
                v[d_end + 1] = np.hypot(ve, vn)
                zz = gz.causal_z(v[: d_end + 2])[d_end + 1]
                zs.append(zz)
            gi = np.nanmean(zs) if np.isfinite(zs).any() else np.nan
            u = (np.searchsorted(ref, gi, "left") + np.searchsorted(ref, gi, "right")) / 2 / ref.size \
                if np.isfinite(gi) else np.nan
            row[f"u_{A:g}mm"] = u
        rows.append(row)
        log.info("enjeksiyon %d/%d", len(rows), args.n)
    df = pd.DataFrame(rows)
    REP.mkdir(parents=True, exist_ok=True)
    df.to_csv(REP / "enjeksiyon.csv", index=False)
    summ = {c: float(np.mean(df[c].dropna() >= gz.TOP)) for c in df.columns if c.startswith("u_")}
    (OUT / "enjeksiyon.json").write_text(json.dumps(summ, indent=2))
    print(summ)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("komut", choices=["veri", "sinyal", "test", "enjeksiyon"])
    ap.add_argument("--donem", choices=["kal", "sinav", "sinav_ozgun"], default="kal")
    ap.add_argument("--zorla", action="store_true")
    ap.add_argument("--n", type=int, default=200)
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    OUT.mkdir(parents=True, exist_ok=True)
    {"veri": cmd_veri, "sinyal": cmd_sinyal, "test": cmd_test, "enjeksiyon": cmd_enjeksiyon}[args.komut](args)


if __name__ == "__main__":
    main()
