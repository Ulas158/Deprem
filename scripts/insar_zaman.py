"""InSAR yer hareketi ve Marmara M≥4 deprem zamanları (ön kayıt: docs/onkayit_insar_zaman.md).

Önce: python scripts/insar_indir.py ; python scripts/gps_zaman.py veri (katalog)
Kullanım:
    python scripts/insar_zaman.py sinyal                 # düzeltme, geçici hız, z (önbellek)
    python scripts/insar_zaman.py test --donem kal       # ayar 2017-2019
    python scripts/insar_zaman.py test --donem sinav     # kilitli 2020-2025, bir kez
    python scripts/insar_zaman.py enjeksiyon             # yapay yavaş kayma
"""
from __future__ import annotations

import argparse
import json
import logging
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gps_zaman as G  # noqa: E402
from deprem import gps_zaman as gz  # noqa: E402
from deprem import insar_zaman as iz  # noqa: E402
from deprem.geo import haversine_km  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
IN = ROOT / "data" / "insar"
REP = ROOT / "reports" / "insar_zaman"
FRAMES = ["036D_04976_131313", "138D_04954_131111"]
log = logging.getLogger("insar_zaman")
LO_ALL = int(gz.day_index(pd.Timestamp("2016-01-01")))
HI_ALL = int(gz.day_index(iz.TEST[1]))


def build(name):
    D, t1, t2, lat, lon, hgt = iz.load_frame(IN / name / "bloklar.npz", name)
    Dc, keep = iz.correct(D, lat, lon, hgt)
    log.info("%s: %d/%d görüntü kaldı, %d blok", name, keep.sum(), len(keep), len(lat))
    return iz.Frame(name, Dc[keep], t1[keep], t2[keep], lat, lon), (D, t1, t2, lat, lon, hgt)


def cmd_sinyal(_):
    days = iz.eval_days(LO_ALL, HI_ALL)
    for name in FRAMES:
        fr, _ = build(name)
        v = iz.transient(fr, days)
        z = iz.causal_z_grid(v)
        np.savez_compressed(IN / name / "sinyal.npz", z=z.astype(np.float32), days=days,
                            lat=fr.lat, lon=fr.lon, n_ifg=len(fr.d))
        yrs = (gz.D0 + pd.to_timedelta(days, "D")).year
        cov = pd.Series(np.isfinite(z).mean(axis=1), index=yrs).groupby(level=0).mean().round(2)
        log.info("%s geçerli blok oranı (yıl): %s", name, cov.to_dict())


def load_sig():
    out = []
    for name in FRAMES:
        s = np.load(IN / name / "sinyal.npz")
        fr = iz.Frame(name, None, None, None, s["lat"], s["lon"])
        out.append((fr, s["z"].astype(float), s["days"]))
    return out


def series_at(sig, lat, lon):
    ss = [iz.g_series(fr, z, days, lat, lon) for fr, z, days in sig]
    return iz.combine(ss)


def cmd_test(args):
    period = {"kal": iz.CAL, "sinav": iz.TEST}[args.donem]
    out_json = REP / f"sonuc_{args.donem}.json"
    if args.donem == "sinav" and out_json.exists() and not args.zorla:
        raise SystemExit("Sınama zaten bir kez hesaplandı (ön kayıt).")
    sig = load_sig()
    tg = G.targets(G.load_catalog())
    lo, hi = (int(gz.day_index(p)) for p in period)
    ev = tg[(tg.day >= lo) & (tg.day <= hi)].reset_index(drop=True)
    S = [series_at(sig, r.latitude, r.longitude) for r in ev.itertuples()]
    r = gz.shift_test(S, ev.day.to_numpy(), lo, hi)
    out = {"donem": args.donem, "n_hedef": len(ev), "birincil": {k: v for k, v in r.items() if k != "u"}}
    smax = []
    for s in S:
        x = pd.Series(s).rolling(31, min_periods=1).max().to_numpy().copy()
        x[~np.isfinite(s)] = np.nan
        smax.append(x)
    out["son30g_max"] = {k: v for k, v in gz.shift_test(smax, ev.day.to_numpy(), lo, hi).items() if k != "u"}
    big = ev.mag.to_numpy() >= 4.5
    out["M45"] = {k: v for k, v in gz.shift_test([s for s, b in zip(S, big) if b], ev.day.to_numpy()[big],
                                                 lo, hi).items() if k != "u"}
    ev["g"] = [s[d] for s, d in zip(S, ev.day)]
    ev["u"] = [gz.rank_in(s, d, lo, hi) for s, d in zip(S, ev.day)]
    REP.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(out, indent=2, ensure_ascii=False, default=float))
    ev.assign(tarih=ev.time.dt.strftime("%Y-%m-%d")).drop(columns=["time"]).to_csv(
        REP / f"depremler_{args.donem}.csv", index=False)
    print(json.dumps(out, indent=2, ensure_ascii=False, default=float))


def cmd_enjeksiyon(args):
    rng = np.random.default_rng(11)
    lo, hi = (int(gz.day_index(p)) for p in iz.CAL)
    cat = G.load_catalog()
    loc = cat[G.TARGET.contains(cat)]
    sig = load_sig()
    raw = {name: build(name) for name in FRAMES}
    days_all = iz.eval_days(LO_ALL, HI_ALL)
    rows, tries = [], 0
    while len(rows) < args.n and tries < 30 * args.n:
        tries += 1
        r = loc.iloc[rng.integers(len(loc))]
        g0 = series_at(sig, r.latitude, r.longitude)
        # sinyalin bittiği günün ertesi bir değerlendirme günü olsun (3 günlük ızgara)
        d_end = int(rng.choice(days_all[(days_all > lo + 60) & (days_all < hi - 10)])) - 1
        if not np.isfinite(g0[d_end + 1]):
            continue
        ref = g0[lo:hi + 1]
        ref = np.sort(ref[np.isfinite(ref)])
        row = {"lat": r.latitude, "lon": r.longitude, "gun": d_end}
        for A in (5.0, 10.0, 20.0, 50.0):  # 50 mm ön kayıt dışı, yalnız bilgi için
            gs = []
            for name in FRAMES:
                fr, (D, t1, t2, lat, lon, hgt) = raw[name]
                dist = haversine_km(r.latitude, r.longitude, lat, lon)
                blob = A * np.exp(-0.5 * (dist / 10.0) ** 2)
                ramp = lambda t: np.clip((t - (d_end - 30)) / 30.0, 0, 1)  # noqa: E731
                inc = ramp(t2) - ramp(t1)
                aff = np.flatnonzero(inc != 0)
                if aff.size == 0:
                    continue
                Dn = D[aff] + inc[aff, None] * blob[None, :]
                Dcn, keepn = iz.correct(Dn, lat, lon, hgt)
                # düzeltilmiş çerçevede etkilenen görüntüleri değiştir
                frn_d = fr.d.copy()
                idx_map = {(a, b): k for k, (a, b) in enumerate(zip(fr.t1, fr.t2))}
                drop = []
                for j, a in enumerate(aff):
                    k = idx_map.get((t1[a], t2[a]))
                    if k is None:
                        continue
                    if keepn[j]:
                        frn_d[k] = Dcn[j]
                    else:
                        drop.append(k)
                m = np.ones(len(frn_d), bool)
                m[drop] = False
                pix = np.flatnonzero(dist <= iz.R_KM + 5)
                if pix.size < iz.MIN_BLOCKS:
                    continue
                frn = iz.Frame(name, frn_d[m], fr.t1[m], fr.t2[m], fr.lat, fr.lon)
                k_end = np.searchsorted(days_all, d_end + 1)
                dsub = days_all[max(k_end - 400, 0):k_end + 1]
                v = iz.transient(frn, dsub, pix=pix)
                z = iz.causal_z_grid(v)
                sel = haversine_km(r.latitude, r.longitude, fr.lat[pix], fr.lon[pix]) <= iz.R_KM
                zz = z[-1, sel]
                if np.isfinite(zz).sum() >= iz.MIN_BLOCKS:
                    gs.append(np.nanmean(zz))
            gi = np.nanmean(gs) if gs else np.nan
            row[f"u_{A:g}mm"] = ((np.searchsorted(ref, gi, "left") + np.searchsorted(ref, gi, "right"))
                                 / 2 / ref.size) if np.isfinite(gi) and ref.size else np.nan
        rows.append(row)
        log.info("enjeksiyon %d/%d %s", len(rows), args.n, row)
    df = pd.DataFrame(rows)
    REP.mkdir(parents=True, exist_ok=True)
    df.to_csv(REP / "enjeksiyon.csv", index=False)
    summ = {c: float(np.mean(df[c].dropna() >= gz.TOP)) for c in df.columns if c.startswith("u_")}
    (REP / "enjeksiyon.json").write_text(json.dumps(summ, indent=2))
    print(summ)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("komut", choices=["sinyal", "test", "enjeksiyon"])
    ap.add_argument("--donem", choices=["kal", "sinav"], default="kal")
    ap.add_argument("--zorla", action="store_true")
    ap.add_argument("--n", type=int, default=200)
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    {"sinyal": cmd_sinyal, "test": cmd_test, "enjeksiyon": cmd_enjeksiyon}[a.komut](a)


if __name__ == "__main__":
    main()
