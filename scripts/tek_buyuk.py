"""Tek ağda büyük depremler (Ulaş: "aynı modelde o deprem olur, küçük fay parçaları kırıla kırıla gelir").

1) 2 km'lik ağ (mta_kaba) 400 yıl ısınma ile T_BAS'a (1500) koşulur; kilitli hücrelerin doluluğu kaydedilir.
2) Tek ağ (200 m - 1 km kilitli hücreler, 2 km krip grupları) bu doluluktan başlar; 1509'dan bugüne
   tarihsel büyük depremler ve M>=3 depremler işlenir (özümseme). Her büyük depremden önce kırılacak
   kesimin doluluğu, modelde kendiliğinden (zorlanmadan) çıkan M>=6 depremler ve sahte büyük depremler kaydedilir.
Kesintiye dayanıklı: 10 dakikada bir KALICI/tek_buyuk_{ek}.pkl; yeniden çalıştırınca kaldığı yerden sürer.
Kullanım: python scripts/tek_buyuk.py [--takim literatur|dosya.json] [--ek _lit]
"""
from __future__ import annotations

import argparse
import json
import pickle
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from deprem.mekanik import ozumseme as oz  # noqa: E402

T_BAS = 1500.0
T_SON = 2026.9
EGITIM_BITIS = 1895.0


def kaba_dolulugu(th, f):
    if f.exists():
        return
    ag = oz.Ag(ROOT, "mta_kaba")
    ol, _ = oz.cizelge(ag, ROOT, T_BAS, T_BAS, T_BAS, 3.0)
    ol = [o for o in ol if o.t < T_BAS]
    m, _ = oz.Kosu(ag, th, ol, 1, 400.0, T_BAS, T_BAS, T_BAS).calistir()
    c = ag.cells
    d = pd.DataFrame({"kol": c.kol.to_numpy(), "x_km": c.x_km.to_numpy(), "z_km": c.z_km.to_numpy(),
                      "doluluk": oz.doluluk(m)})
    d[np.isfinite(d.doluluk)].to_parquet(f)
    print("kaba doluluk", f, flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--takim", default="literatur")
    ap.add_argument("--ek", default="_lit")
    a = ap.parse_args()
    th = dict(oz.baslangic_theta(), zayif=0.0)
    if a.takim != "literatur":
        th.update(json.loads(Path(a.takim).read_text()))
    fk = ROOT / "data" / "mekanik_tek" / f"kaba_doluluk_{int(T_BAS)}{a.ek}.parquet"
    kaba_dolulugu(th, fk)
    ag = oz.Ag(ROOT, "tek")
    ag.baslangic_dosyasi = fk
    t0 = time.time()
    ol, _ = oz.cizelge(ag, ROOT, T_BAS, T_SON, EGITIM_BITIS, 3.0)
    print("olay", len(ol), "büyük", sum(o.tip == "buyuk" for o in ol), round(time.time() - t0), "s", flush=True)
    kp = oz.KALICI / f"tek_buyuk{a.ek}.pkl"
    k = oz.Kosu(ag, th, ol, 1, 5.0, T_BAS, T_SON, EGITIM_BITIS, kayit_yolu=kp)
    durum = None
    if kp.exists():
        d = pickle.loads(kp.read_bytes())
        m = oz.model_kur(ag, d["th"], d["seed"])
        m.yukle(d["durum"])
        m.olaylar = d["olaylar"]
        durum = (m, d["i"], d["kayit"])
        print("kaldığı yerden:", d["i"], "/", len(ol), "t =", round(m.t, 1), flush=True)
    m, kayit = k.calistir(durum)
    kd = pd.DataFrame(kayit)
    kend = [e for e in m.olaylar if not e.get("zorla") and e["mw"] >= 6.0]
    sahte = oz.sahte_say(m, ol, T_BAS, T_SON)
    out = {"takim": a.takim, "buyuk": kd[kd.tip == "buyuk"].to_dict("records") if len(kd) else [],
           "kendiliginden_M6": [{k_: e[k_] for k_ in ("t", "mw", "x0", "x1") if k_ in e} for e in kend],
           "sahte_M6.8": [{k_: e[k_] for k_ in ("t", "mw", "x0", "x1") if k_ in e} for e in sahte],
           "n_olay_model": len(m.olaylar), "sure_s": round(time.time() - t0)}
    f = ROOT / "reports" / "tables" / f"tek_buyuk{a.ek}.json"
    f.write_text(json.dumps(out, ensure_ascii=False, indent=1, default=float))
    print("yazıldı", f, flush=True)


if __name__ == "__main__":
    main()
