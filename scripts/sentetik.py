"""Yapay zekâ adımı, 1. kısım: uzun sentetik katalog (2 km ağ, zorlama yok).

Model, gerçek depremlerle zorlanmadan binlerce yıl kendi kendine çalışır. Kaydedilenler:
  * olaylar (M >= 5): zaman, büyüklük, kırılma uçları, kesim;
  * her yıl her ana kesimin doluluğu (kilitli hücrelerde S / dtau, alan ağırlıklı) ve en dolu %10'luk dilim.
Bu kayıt, "bir kesimde bir sonraki büyük depreme (M6,8+) kalan süre" modelini eğitmek için kullanılır
(yapay_zeka.py). Parametreler: eğitimde yanlış alarm vermeyen literatür kırılma düğmeleri + fay boyunca
pencere haritası (yukleme.ag_kur). Gerçek veri (sınav dahil) bu kataloğa hiç girmez.
Kullanım: python scripts/sentetik.py --tohum 1 --yil 6000
"""
from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from deprem.mekanik import ozumseme as oz  # noqa: E402
import yukleme as y  # noqa: E402

CIKTI = ROOT / "data" / "sentetik"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tohum", type=int, default=1)
    ap.add_argument("--yil", type=float, default=6000.0)
    ap.add_argument("--isinma", type=float, default=1000.0)
    ap.add_argument("--dugme", default="", help='kırılma düğmeleri, ör. {"eta_dyn":0.3,"zayif":1.4,"sigma_h":0.19,"kalan":0.2}')
    ap.add_argument("--ek", default="", help="çıktı adı eki")
    a = ap.parse_args()
    import json
    CIKTI.mkdir(parents=True, exist_ok=True)
    ag, th, kn = y.ag_kur(np.ones(len(y.KESIMLER)))
    if a.dugme:  # kirilma_ayar.kos ile aynı: bu düğmeler fay boyunca sabit, pencere haritasından çıkarılır
        th.update(json.loads(a.dugme))
        for k in ("eta_dyn", "sigma_h", "kalan"):
            ag.alan_par.pop(k, None)
    m = oz.model_kur(ag, th, 1000 + a.tohum)
    c = ag.cells
    x = c.x_km.to_numpy()
    alan = c.alan_m2.to_numpy()
    t0 = time.time()
    m.t = -a.isinma
    m.ilerle(0.0)
    m.olaylar = []
    dol_kayit, n_yaz = [], 0
    for yil in range(int(a.yil)):
        m.ilerle(yil + 1.0)
        d = oz.doluluk(m)
        sat = {"t": yil + 1.0}
        for k, (ad, _, _) in enumerate(y.KESIMLER):
            j = (kn == k) & m.vw
            if not j.any():
                continue
            sat[ad] = float(np.sum(d[j] * alan[j]) / alan[j].sum())
            sat[ad + "_p90"] = float(np.percentile(d[j], 90))
        dol_kayit.append(sat)
        if (yil + 1) % 500 == 0:
            print(f"t={yil + 1} olay={len(m.olaylar)} M6.8+={sum(e['mw'] >= 6.8 for e in m.olaylar)} "
                  f"{round(time.time() - t0)} s", flush=True)
    j0 = np.flatnonzero(kn >= 0)
    ol = []
    for e in m.olaylar:
        if e["mw"] < 5.0:
            continue
        xm = 0.5 * (e["x0"] + e["x1"])
        # kırılmanın kapsadığı kesimler
        kes = sorted({int(kn[i]) for i in j0 if e["x0"] - 1 <= x[i] <= e["x1"] + 1})
        ol.append({"t": float(e["t"]), "mw": float(e["mw"]), "x0": float(e["x0"]), "x1": float(e["x1"]),
                   "kesim": int(kn[j0[np.argmin(np.abs(x[j0] - xm))]]), "kesimler": ",".join(map(str, kes))})
    pd.DataFrame(ol).to_parquet(CIKTI / f"katalog{a.ek}_s{a.tohum}.parquet")
    pd.DataFrame(dol_kayit).to_parquet(CIKTI / f"doluluk{a.ek}_s{a.tohum}.parquet")
    print("yazıldı", len(ol), "olay M5+", round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    main()
