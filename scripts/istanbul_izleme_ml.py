"""İkinci tur: sürekli kayıtlarda PhaseNet (ön kayıt: docs/onkayit/2026-11-30_istanbul_izleme_ml.md).

    python scripts/istanbul_izleme_ml.py varis      # indir + varış seç (uzun sürer, kaldığı yerden devam eder)
"""
from __future__ import annotations

import logging
import sys
from pathlib import Path

import pandas as pd

from deprem import izleme_ml as ml

KOK = Path(__file__).resolve().parents[1]
VARIS = KOK / "data" / "ml" / "varis"
PENCERELER = {"P2025": ("2024-04-23", "2025-04-23"), "P2019": ("2018-09-26", "2019-09-26")}
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")


def varis():
    import seisbench.models as sbm
    import torch

    torch.set_num_threads(4)
    model = sbm.PhaseNet.from_pretrained("original")
    for ad, (b, s) in PENCERELER.items():
        gunler = pd.date_range(b, s, freq="D", tz="UTC")[::-1]  # hedefe yakın günler önce
        from concurrent.futures import ThreadPoolExecutor

        for n, g in enumerate(gunler):
            with ThreadPoolExecutor(3) as ex:
                list(ex.map(lambda sta: ml.gun_isle(sta, g, model, VARIS, is_parcacigi=12), ml.ISTASYONLAR))
            if n % 10 == 0:
                logging.info("%s: %d/%d gün", ad, n + 1, len(gunler))


HEDEFLER = {
    "P2025": [("2025-04-23 09:49:10", 6.2, "ana")],
    "P2019": [("2019-09-26 10:59:25", 5.67, "ana"), ("2019-09-24 08:00:24", 4.67, "ikincil")],
}


def test():
    import json

    import numpy as np
    from scipy import stats

    from deprem import izleme as iz

    cikti = KOK / "reports" / "izleme_ml"
    cikti.mkdir(parents=True, exist_ok=True)
    kat = pd.read_csv(KOK / "data" / "izleme" / "katalog.csv")
    kat["time"] = pd.to_datetime(kat.time, utc=True, format="ISO8601")
    rapor = {}
    for ad, (b, s) in PENCERELER.items():
        onbellek = KOK / "data" / "ml" / f"katalog_{ad}.pkl"
        if onbellek.exists():
            ev = pd.read_pickle(onbellek)
        else:
            ev = ml.katalog_olustur(VARIS, b, s, onbellek=KOK / "data" / "ml" / f"dilim_{ad}", surec=4)
            ev.to_pickle(onbellek)
        ana = HEDEFLER[ad][0]
        k0 = kat.iloc[(kat.time - pd.Timestamp(ana[0], tz="UTC")).abs().argmin()]
        ofset, n_es = ml.buyukluk_kalibre(ev, kat)
        ev["mag"] = np.round(ev.lg + ofset, 1)
        ev["uzak_km"] = iz._uzaklik_km(k0.latitude, k0.longitude, ev.lat, ev.lon)
        ev25 = ev[ev.uzak_km <= 25].reset_index(drop=True)
        ev25 = ev25[ev25.time < pd.Timestamp(ana[0], tz="UTC")].reset_index(drop=True)
        ilk = ev25[ev25.time < pd.Timestamp(b, tz="UTC") + pd.Timedelta(days=120)]
        mc = iz.mc_max_egrilik(ilk.mag.dropna().to_numpy())
        gunler = pd.date_range(b, s, freq="D", tz="UTC")
        ev25 = ml.tekrarlayan_ml(ev25, ml.parca_oku(VARIS, gunler))
        gs = ml.gostergeler_ml(ev25, mc, gunler)
        a = ml.alarmlar_ml(gs)
        gs.join(a.add_prefix("alarm_")).to_csv(cikti / f"gunluk_{ad}.csv")
        ev25.drop(columns=["genlik", "p_zaman"]).to_csv(cikti / f"olaylar_{ad}.csv", index=False)
        kat_p = kat[(kat.time >= pd.Timestamp(b, tz="UTC")) & (kat.time < pd.Timestamp(ana[0], tz="UTC"))
                    & (iz._uzaklik_km(k0.latitude, k0.longitude, kat.latitude, kat.longitude) <= 25)]
        sonr = a.iloc[120:]
        r = dict(ml_olay_tum=len(ev), ml_olay_25km=len(ev25), katalog_olay_25km=len(kat_p),
                 buyukluk_ofset=ofset, eslesen=n_es, mc=mc,
                 tekrar=int(ev25[ev25.aile >= 0].duplicated("aile").sum()),
                 aile=int(ev25[ev25.aile >= 0].aile.nunique()), tau={c: float(sonr[c].mean()) for c in ["J1", "J2", "J3", "birlesik"]},
                 hedefler=[])
        for t, m, tur in HEDEFLER[ad]:
            g = pd.Timestamp(t, tz="UTC").normalize()
            son30 = a.loc[g - pd.Timedelta(days=30): g]
            r["hedefler"].append(dict(zaman=t, M=m, tur=tur,
                                      alarm={c: bool(a.loc[g, c]) for c in ["J1", "J2", "J3", "birlesik"]},
                                      deger={c: (None if pd.isna(gs.loc[g, c]) else float(gs.loc[g, c])) for c in ["J1", "J2", "J3"]},
                                      son30_en_yuksek_yuzdelik={c: (None if son30[f"yuzdelik_{c}"].isna().all() else float(son30[f"yuzdelik_{c}"].max())) for c in ["J1", "J2"]},
                                      son30_en_dusuk_yuzdelik_J3=(None if son30.yuzdelik_J3.isna().all() else float(son30.yuzdelik_J3.min()))))
        rapor[ad] = r
    ana_h = [(ad, h) for ad in rapor for h in rapor[ad]["hedefler"] if h["tur"] == "ana"]
    ozet = {}
    for c in ["J1", "J2", "J3", "birlesik"]:
        yak = [h["alarm"][c] for _, h in ana_h]
        taus = [rapor[ad]["tau"][c] for ad, _ in ana_h]
        # iki bağımsız Bernoulli: en az h yakalama olasılığı (Poisson-binom)
        pmf = np.array([1.0])
        for tt in taus:
            pmf = np.convolve(pmf, [1 - tt, tt])
        h = int(sum(yak))
        ozet[c] = dict(yakalanan=h, n=len(yak), ort_tau=float(np.mean(taus)),
                       kazanc=(h / len(yak)) / np.mean(taus) if np.mean(taus) > 0 else None, p=float(pmf[h:].sum()))
    rapor["ozet_ana_hedefler"] = ozet
    (cikti / "sonuc.json").write_text(json.dumps(rapor, indent=1, ensure_ascii=False, default=str))
    print(json.dumps(rapor, indent=1, ensure_ascii=False, default=str))


if __name__ == "__main__":
    adim = sys.argv[1] if len(sys.argv) > 1 else "varis"
    if adim == "varis":
        varis()
    elif adim == "test":
        test()
