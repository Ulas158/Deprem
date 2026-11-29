"""Büyük deprem eğitimi, üçüncü yol: istatistiksel ayar (2 km ağ, serbest koşu).

Kırılma düğmesi araması (kirilma_ayar.py, 29.11.2026) modelin büyük depremleri tek tek doğru tarihte
üretemediğini gösterdi: tutan tarihler tekrardan tekrara rastgele değişiyor. Bu yüzden burada model saat gibi
değil istatistik üreticisi olarak ayarlanır. Model gerçek depremlerle zorlanmadan 2000 yıl çalışır; ölçütler eğitim
kataloğuyla (1500-1895, 7 büyük deprem) karşılaştırılır:
  * her ana kesimi kıran M6,8+ deprem sayısı (Poisson sapması; 395 yıla ölçeklenir);
  * M6,8+ depremlerin ortalama büyüklüğü (gerçek 7,14) ve kırılma boyu ortancası (gerçek ~64 km).
Sınav verisi (1912 ve sonrası) girmez. Kullanım: python scripts/oran_ayar.py [--n 24]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from deprem.mekanik import ozumseme as oz  # noqa: E402
import yukleme as y  # noqa: E402

ARALIK = {"eta_dyn": (0.2, 0.9), "zayif": (0.0, 2.0), "sigma_h": (0.05, 0.35), "kalan": (-0.2, 0.3)}
LOG = ROOT / "reports" / "tables" / "oran_ayar.jsonl"
# eğitim kataloğu 1500-1895 (yukleme.EGITIM, cizelge'den kesim örtüşmesi): kesim başına deprem sayısı
GERCEK_SAYI = np.array([2, 3, 1, 3, 4, 4, 1])
GERCEK_SURE, GERCEK_MW, GERCEK_BOY = 395.0, 7.14, 64.0


def serbest(dugme, tohum, yil=2000.0, isinma=500.0):
    ag, th, kn = y.ag_kur(np.ones(len(y.KESIMLER)))
    th.update(dugme)
    for k in ("eta_dyn", "sigma_h", "kalan"):
        ag.alan_par.pop(k, None)
    m = oz.model_kur(ag, th, 1000 + tohum)
    m.t = -isinma
    m.ilerle(0.0)
    m.olaylar = []
    m.ilerle(yil)
    x = ag.cells.x_km.to_numpy()
    j0 = np.flatnonzero(kn >= 0)
    say = np.zeros(len(y.KESIMLER))
    b = []
    for e in m.olaylar:
        if e["mw"] < 6.8:
            continue
        ks = {int(kn[i]) for i in j0 if e["x0"] - 1 <= x[i] <= e["x1"] + 1}
        for q in ks:
            say[q] += 1
        b.append({"t": float(e["t"]), "mw": float(e["mw"]), "boy": float(e["x1"] - e["x0"]), "kesim": sorted(ks)})
    return {"say": say.tolist(), "buyuk": b, "n_m5": int(sum(e["mw"] >= 5 for e in m.olaylar)), "yil": yil}


def puan(rs):
    yil = sum(r["yil"] for r in rs)
    say = np.sum([r["say"] for r in rs], axis=0)
    beklenen = np.maximum(say / yil * GERCEK_SURE, 0.05)
    o = GERCEK_SAYI
    dev = float(2 * np.sum(o * np.log(np.where(o > 0, o / beklenen, 1.0)) - (o - beklenen)))  # Poisson sapması
    b = [e for r in rs for e in r["buyuk"]]
    mw = float(np.mean([e["mw"] for e in b])) if b else 6.0
    boy = float(np.median([e["boy"] for e in b])) if b else 1.0
    J = -dev - ((mw - GERCEK_MW) / 0.15) ** 2 - (np.log(boy / GERCEK_BOY) / 0.3) ** 2
    return J, dev, mw, boy, (say / yil * 100).round(2).tolist()


def _is(a):
    return serbest(*a)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=24)
    ap.add_argument("--tohum", type=int, nargs="+", default=[1])
    ap.add_argument("--is", type=int, default=3)
    ap.add_argument("--rastgele", type=int, default=3)
    a = ap.parse_args()
    rng = np.random.default_rng(a.rastgele)
    yapildi = set()
    if LOG.exists():
        for l in LOG.read_text().splitlines():
            try:
                yapildi.add(json.loads(l)["aday"])
            except Exception:
                pass
    k = list(ARALIK)
    u = (np.argsort(rng.random((a.n, len(k))), axis=0) + rng.random((a.n, len(k)))) / a.n
    adaylar = [{p: float(ARALIK[p][0] + u[i, j] * (ARALIK[p][1] - ARALIK[p][0])) for j, p in enumerate(k)}
               for i in range(a.n)]
    adaylar.insert(0, {"eta_dyn": 0.3, "zayif": 0.0, "sigma_h": 0.3, "kalan": -0.1})  # literatür
    isler = [(i, d, s) for i, d in enumerate(adaylar) if i not in yapildi for s in a.tohum]
    with ProcessPoolExecutor(getattr(a, "is")) as ex:
        sonuc = {}
        for (i, d, s), r in zip(isler, ex.map(_is, [(d, s) for _, d, s in isler])):
            sonuc.setdefault(i, []).append(r)
            if len(sonuc[i]) == len(a.tohum):
                rs = sonuc.pop(i)
                J, dev, mw, boy, oran = puan(rs)
                with open(LOG, "a") as g:
                    g.write(json.dumps({"aday": i, "dugme": d, "J": J, "sapma": dev, "mw": mw, "boy": boy,
                                        "kesim_100y": oran, "kosular": rs}, ensure_ascii=False) + "\n")
                print(i, {p: round(v, 3) for p, v in d.items()}, "J", round(J, 2), "sapma", round(dev, 2),
                      "Mw", round(mw, 2), "boy", round(boy), "kesim/100y", oran, flush=True)


if __name__ == "__main__":
    main()
