"""İstanbul izleme ve kör test (ön kayıt: docs/onkayit/2026-11-30_istanbul_izleme.md).

    python scripts/istanbul_izleme.py katalog dalga tekrar test
"""
from __future__ import annotations

import json
import logging
import sys
from pathlib import Path

import pandas as pd

from deprem import izleme as iz

KOK = Path(__file__).resolve().parents[1]
VERI = KOK / "data" / "izleme"
CIKTI = KOK / "reports" / "izleme"
logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")


def main(adimlar):
    VERI.mkdir(parents=True, exist_ok=True)
    CIKTI.mkdir(parents=True, exist_ok=True)
    if "katalog" in adimlar:
        iz.katalog_indir(VERI)
    kat = iz.katalog_oku(VERI)
    kat.to_csv(VERI / "katalog.csv", index=False)
    logging.info("katalog: %d olay", len(kat))
    if "dalga" in adimlar:
        iz.dalga_indir(kat[kat.mag >= 1.8], VERI / "dalga")
    if "tekrar" in adimlar:
        for b in (iz.BOLGE_A, iz.BOLGE_B):
            ev, cf = iz.tekrarlayanlar(kat[b.icinde(kat)], VERI / "dalga")
            ev.to_csv(CIKTI / f"olaylar_{b.ad}.csv", index=False)
            cf.to_csv(CIKTI / f"ciftler_{b.ad}.csv", index=False)
            logging.info("%s: %d olay, dalga %d, çift %d, tekrar çifti %d, aile %d", b.ad, len(ev),
                         ev.dalga_var.sum(), len(cf), int(cf.tekrar.sum()) if len(cf) else 0,
                         ev[ev.aile >= 0].aile.nunique())
    if "test" in adimlar:
        tr = kat[(kat.time >= iz.TRAIN[0]) & (kat.time < iz.TRAIN[1]) & iz.BOLGE_A.icinde(kat)]
        mc = iz.mc_max_egrilik(tr.mag.to_numpy())
        gunler = pd.date_range("2009-01-01", "2026-11-30", freq="D", tz="UTC")
        rapor = {"mc": mc}
        for b in (iz.BOLGE_A, iz.BOLGE_B):
            ev = pd.read_csv(CIKTI / f"olaylar_{b.ad}.csv")
            ev["time"] = pd.to_datetime(ev.time, utc=True, format="ISO8601")
            rep = iz.tekrar_olaylari(ev)
            kb = kat[b.icinde(kat)]
            gs = iz.gostergeler(kb, rep, mc, gunler)
            e = iz.esikler(gs)
            a = iz.alarmlar(gs, e)
            gs.join(a.add_prefix("alarm_")).to_csv(CIKTI / f"gunluk_{b.ad}.csv")
            r = {"esikler": e}
            for mm in (5.0, 4.0):
                hed = iz.hedefler(kb, mm, *iz.TEST)
                r[f"M{mm}"] = {"hedefler": hed[["time", "mag", "latitude", "longitude"]].astype(str).to_dict("records") if len(hed) else [],
                               "sonuc": iz.degerlendir(a, hed, *iz.TEST)}
                hed_tr = iz.hedefler(kb, mm, *iz.TRAIN)
                r[f"M{mm}_egitim"] = iz.degerlendir(a, hed_tr, *iz.TRAIN)
            rapor[b.ad] = r
        (CIKTI / "sonuc.json").write_text(json.dumps(rapor, indent=1, ensure_ascii=False, default=str))
        print(json.dumps(rapor, indent=1, ensure_ascii=False, default=str))


if __name__ == "__main__":
    main(sys.argv[1:] or ["katalog", "dalga", "tekrar", "test"])
