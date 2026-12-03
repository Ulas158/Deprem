"""Büyük deprem eğitimi, ikinci yol: kırılma düğmeleri (2 km ağ).

29.11.2026 yükleme deneyi: kesim dayanımı 25 kat düşürülse de büyük depremler öncesi doluluk ~%50'de kaldı
(model ölçekten bağımsız: dayanım düşünce yalnız küçük olay sayısı artar, büyüklük 7,0'dan 6,2'ye iner).
Yani modelin büyük depremi kendiliğinden üretmesini dayanım değil, kırılmanın yayılmasını yöneten düğmeler belirler:
eta_dyn (dinamik itme), zayif (kaydıkça zayıflama), sigma_h (dayanım çeşitliliği), kalan (deprem sonu kalan düzey).
Ölçüt (eğitim 1509-1894, 7 deprem): her deprem için modelin kendiliğinden ürettiği ilk M6,8+ (yer örtüşmesi >= %50;
zorlama yoksa karşı olgu ileri sarımı) ile gerçek tarih farkı dt: puan = exp(-|dt| / 30 yıl), erken kırılma 0;
eksi 0,5 x tohum başına yanlış alarm (gerçekte olmamış M6,8+). Sınav (1912 ve sonrası) ayara girmez.
Kullanım: python scripts/kirilma_ayar.py [--n 24] [--tohum 1 2]
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from deprem.mekanik import ozumseme as oz  # noqa: E402
import yukleme as y  # noqa: E402

ARALIK = {"eta_dyn": (0.2, 0.9), "zayif": (0.0, 2.0), "sigma_h": (0.05, 0.35), "kalan": (-0.2, 0.3)}
LOG = ROOT / "reports" / "tables" / "kirilma_ayar.jsonl"


def kos(dugme, tohum, t_son=y.EGITIM_BITIS, puan=y.EGITIM):
    ag, th, kn = y.ag_kur(np.ones(len(y.KESIMLER)))
    th.update(dugme)
    for k in ("eta_dyn", "sigma_h", "kalan"):
        ag.alan_par.pop(k, None)
    t0 = time.time()
    ol, _ = oz.cizelge(ag, ROOT, y.T_BAS, t_son, min(y.EGITIM_BITIS, t_son), 3.0, puan_tarihsel=puan,
                       sinav_tarihsel=() if t_son <= y.EGITIM_BITIS else y.SINAV)
    ol = [o for o in ol if o.t < t_son]
    m, kayit = oz.Kosu(ag, th, ol, tohum, 400.0, y.T_BAS, t_son, min(y.EGITIM_BITIS, t_son)).calistir()
    kd = pd.DataFrame(kayit)
    b = kd[kd.tip == "buyuk"] if len(kd) else kd
    sahte = oz.sahte_say(m, ol, y.T_BAS, t_son)
    puanlar = [0.0 if (r.erken_kirildi or not np.isfinite(r.dt)) else float(np.exp(-abs(r.dt) / 30.0))
               for r in b.itertuples()]
    return {"dugme": dugme, "tohum": tohum, "puan": float(np.mean(puanlar)) if puanlar else 0.0,
            "olay": [{"t": float(r.t), "mw": float(r.mw), "mw_model": float(r.mw_model), "dt": float(r.dt),
                      "erken": bool(r.erken_kirildi), "doluluk": float(r.doluluk)} for r in b.itertuples()],
            "sahte": [{"t": float(e["t"]), "mw": float(e["mw"])} for e in sahte],
            "n_olay": len(m.olaylar), "sure_s": round(time.time() - t0)}


def _iki(a):
    d, s = a
    return kos(d, s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=24)
    ap.add_argument("--tohum", type=int, nargs="+", default=[1, 2])
    ap.add_argument("--is", type=int, default=3)
    ap.add_argument("--rastgele", type=int, default=0)
    ap.add_argument("--ince", action="store_true",
                    help="ikinci tur: ilk turun en iyi bölgesinde (aday 18 ve 14) dar arama; büyüklük uyumu da puanlanır")
    a = ap.parse_args()
    global ARALIK, LOG
    if a.ince:
        ARALIK = {"eta_dyn": (0.18, 0.32), "zayif": (1.2, 2.2), "sigma_h": (0.08, 0.26), "kalan": (0.08, 0.28)}
        LOG = ROOT / "reports" / "tables" / "kirilma_ayar_ince.jsonl"
    rng = np.random.default_rng(a.rastgele)
    yapildi = set()
    if LOG.exists():
        for l in LOG.read_text().splitlines():
            try:
                yapildi.add(json.loads(l)["aday"])
            except Exception:
                pass
    # latin hiperküp
    k = list(ARALIK)
    u = (np.argsort(rng.random((a.n, len(k))), axis=0) + rng.random((a.n, len(k)))) / a.n
    adaylar = [{p: float(ARALIK[p][0] + u[i, j] * (ARALIK[p][1] - ARALIK[p][0])) for j, p in enumerate(k)}
               for i in range(a.n)]
    if not a.ince:
        adaylar.insert(0, {"eta_dyn": 0.3, "zayif": 0.0, "sigma_h": 0.3, "kalan": -0.1})  # literatür
    isler = [(i, d, s) for i, d in enumerate(adaylar) if i not in yapildi for s in a.tohum]
    with ProcessPoolExecutor(getattr(a, "is")) as ex:
        sonuc = {}
        for (i, d, s), r in zip(isler, ex.map(_iki, [(d, s) for _, d, s in isler])):
            sonuc.setdefault(i, []).append(r)
            if len(sonuc[i]) == len(a.tohum):
                rs = sonuc.pop(i)
                J = float(np.mean([q["puan"] for q in rs]) - 0.5 * np.mean([len(q["sahte"]) for q in rs]))
                # büyüklük uyumu (zorlanan deprem modelde gerçekteki kadar büyük mü): ortalama |dMw| başına 0,5
                dmw = float(np.mean([abs(e["mw_model"] - e["mw"]) for q in rs for e in q["olay"]] or [0.0]))
                if a.ince:
                    J -= 0.5 * dmw
                with open(LOG, "a") as g:
                    g.write(json.dumps({"aday": i, "dugme": d, "J": J, "dmw": dmw, "kosular": rs}, ensure_ascii=False) + "\n")
                print(i, {p: round(v, 3) for p, v in d.items()}, "J", round(J, 3), "dMw", round(dmw, 2), "puan",
                      [round(q["puan"], 2) for q in rs], "sahte", [len(q["sahte"]) for q in rs],
                      "dt", [[round(e["dt"]) if np.isfinite(e["dt"]) else None for e in q["olay"]] for q in rs],
                      flush=True)


if __name__ == "__main__":
    main()
