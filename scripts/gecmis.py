"""Yapay zekâ adımı, 3. kısım: gerçek tarihle zorlanmış geçmiş koşuları (2 km ağ) ve yıllık doluluk fotoğrafları.

Her istatistiksel ayar (yapay_zeka.AYARLAR) ve tohum için model 1500'den bugüne gerçek depremlerle zorlanır
(büyükler ve M3+ küçükler, cizelge). 1900'den sonra her yıl ve bugün (2026,91) kesim doluluğu kaydedilir.
Bu kayıt, sentetik katalogla aynı biçimdedir; yapay zekâ modeli gerçek tarihlerde (1999 İzmit öncesi, 2019 ve
2025 Silivri öncesi) ve bugün için buradan tahmin yapar. Ayar parametreleri yalnız 1500-1895 kaydından seçildi;
zorlamada sonraki depremlerin kullanılması tahmin anından önceki bilgiyi kullanmaktır (o andan sonrası girmez:
her tahmin anı için yalnız o ana kadarki fotoğraf okunur).
Kullanım: python scripts/gecmis.py --ayar o2 --tohum 1
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from deprem.mekanik import ozumseme as oz  # noqa: E402
import yukleme as y  # noqa: E402

VERI = ROOT / "data" / "sentetik"
SIMDI = 2026.91
ANLAR = [float(t) for t in range(1900, 2027)] + [SIMDI]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ayar", required=True)
    ap.add_argument("--tohum", type=int, default=1)
    a = ap.parse_args()
    r = {x["aday"]: x for x in map(json.loads, open(ROOT / "reports" / "tables" / "oran_ayar.jsonl"))}
    dugme = r[int(a.ayar.lstrip("o"))]["dugme"]
    ag, th, kn = y.ag_kur(np.ones(len(y.KESIMLER)))
    th.update(dugme)
    for k in ("eta_dyn", "sigma_h", "kalan"):
        ag.alan_par.pop(k, None)
    ol, _ = oz.cizelge(ag, ROOT, y.T_BAS, SIMDI, y.EGITIM_BITIS, 3.0, puan_tarihsel=(), sinav_tarihsel=())
    ol = [o for o in ol if o.t < SIMDI]
    k = oz.Kosu(ag, th, ol, a.tohum, 400.0, y.T_BAS, SIMDI, y.EGITIM_BITIS)
    k.anlik_t = ANLAR
    m, _ = k.calistir()
    c = ag.cells
    x, alan = c.x_km.to_numpy(), c.alan_m2.to_numpy()
    sat = []
    for t in ANLAR:
        d = k.anliklar[t]
        s = {"t": t}
        for i, (ad, _, _) in enumerate(y.KESIMLER):
            j = (kn == i) & m.vw
            s[ad] = float(np.sum(d[j] * alan[j]) / alan[j].sum())
            s[ad + "_p90"] = float(np.percentile(d[j], 90))
        sat.append(s)
    j0 = np.flatnonzero(kn >= 0)
    kat = []
    for e in m.olaylar:
        if e["mw"] < 5.0:
            continue
        xm = 0.5 * (e["x0"] + e["x1"])
        ks = sorted({int(kn[i]) for i in j0 if e["x0"] - 1 <= x[i] <= e["x1"] + 1})
        kat.append({"t": float(e["t"]), "mw": float(e["mw"]), "x0": float(e["x0"]), "x1": float(e["x1"]),
                    "kesim": int(kn[j0[np.argmin(np.abs(x[j0] - xm))]]), "kesimler": ",".join(map(str, ks)),
                    "zorla": bool(e.get("zorla", False)), "tarih": e.get("tarih")})
    pd.DataFrame(sat).to_parquet(VERI / f"gecmis_doluluk_{a.ayar}_s{a.tohum}.parquet")
    pd.DataFrame(kat).to_parquet(VERI / f"gecmis_katalog_{a.ayar}_s{a.tohum}.parquet")
    # İstanbul tahmini için hücre doluluğu (bugün)
    pd.DataFrame({"kol": c.kol.to_numpy(), "x_km": x, "z_km": c.z_km.to_numpy(), "lon": c.lon.to_numpy(),
                  "kesim": kn, "alan_m2": alan, "doluluk": k.anliklar[SIMDI]}).to_parquet(
        VERI / f"gecmis_hucre_simdi_{a.ayar}_s{a.tohum}.parquet")
    print("yazıldı", a.ayar, a.tohum, len(kat), "olay M5+", flush=True)


if __name__ == "__main__":
    main()
