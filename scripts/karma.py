"""Karma koşu (Ulaş'ın onayı, 29.11.2026): tarih 2 km'lik ağda topluluk, son kısım ve tahmin tek ağda.

Neden: tek ağ (200 m) yılda ~3.000 küçük olay üretir, bir model yılı ~20 dk sürer; model kaotik olduğundan
(aynı başlangıçlı iki koşu aylar içinde ayrışır) tek koşunun zamanı anlamsızdır, topluluk gerekir.

  a) kaba: 2 km ağ, 400 yıl ısınma (1100-1500), 1500-T_GECIS arası tarihsel büyük depremler ve M>=3 depremler,
     her tohum için ayrı. Çıktı: reports/tables/karma_kaba_s{tohum}.json (büyük depremler öncesi doluluk,
     kendiliğinden M6+, sahte büyük deprem) ve data/mekanik_tek/karma_doluluk_{T_GECIS}_s{tohum}.parquet.
  b) tek: tek ağ, T_GECIS'te kaba doluluktan başlar (ilk UYUM yılı uyum dönemi, puanlanmaz), T_SON'a kadar.
     Kesintiye dayanıklı: KALICI/karma_tek_s{tohum}.pkl.
Kullanım: python scripts/karma.py kaba --tohum 1 2 3 ...  |  python scripts/karma.py tek --tohum 1
Eğitim/sınav ayrımı: sınav (2018-2026) hiçbir ayara girmez; burada parametreler literatür değerleridir.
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
from deprem.mekanik import ozumseme as oz  # noqa: E402

T_BAS, T_GECIS, T_SON = 1500.0, 1980.0, 2026.9
EGITIM_BITIS = 1895.0
TAB = ROOT / "reports" / "tables"
VERI = ROOT / "data" / "mekanik_tek"


def _th():
    return dict(oz.baslangic_theta(), zayif=0.0)


def _ozet(m, kayit, ol, t0, t1, sure):
    kd = pd.DataFrame(kayit)
    kend = [e for e in m.olaylar if not e.get("zorla") and e["mw"] >= 6.0]
    sahte = oz.sahte_say(m, ol, t0, t1)
    al = ("t", "mw", "x0", "x1")
    return {"buyuk": kd[kd.tip == "buyuk"].to_dict("records") if len(kd) else [],
            "kendiliginden_M6": [{k: e[k] for k in al if k in e} for e in kend],
            "sahte_M6.8": [{k: e[k] for k in al if k in e} for e in sahte],
            "n_olay_model": len(m.olaylar), "sure_s": round(sure)}


HARIC: list[str] = []
EK = ""  # "_alan": fay boyunca değişen parametreler (alan_par)


def _alan(ag):
    if EK.startswith("_alan"):
        from deprem.mekanik import alan_par
        ag.alan_par = alan_par.hucre_parametreleri(ag.cells)
        for k in HARIC:  # bu düğmeler literatür değerinde kalır
            ag.alan_par.pop(k, None)
    return ag


def kaba(tohum):
    f = TAB / f"karma_kaba{EK}_s{tohum}.json"
    if f.exists():
        print("var:", f, flush=True)
        return
    t0 = time.time()
    ag = _alan(oz.Ag(ROOT, "mta_kaba"))
    ol, _ = oz.cizelge(ag, ROOT, T_BAS, T_GECIS, EGITIM_BITIS, 3.0)
    ol = [o for o in ol if o.t < T_GECIS]
    m, kayit = oz.Kosu(ag, _th(), ol, tohum, 400.0, T_BAS, T_GECIS, EGITIM_BITIS).calistir()
    c = ag.cells
    d = pd.DataFrame({"kol": c.kol.to_numpy(), "x_km": c.x_km.to_numpy(), "z_km": c.z_km.to_numpy(),
                      "doluluk": oz.doluluk(m)})
    d[np.isfinite(d.doluluk)].to_parquet(VERI / f"karma_doluluk{EK}_{int(T_GECIS)}_s{tohum}.parquet")
    out = dict(_ozet(m, kayit, ol, T_BAS, T_GECIS, time.time() - t0), tohum=tohum, ag="mta_kaba")
    f.write_text(json.dumps(out, ensure_ascii=False, indent=1, default=float))
    print("yazıldı", f, round(time.time() - t0), "s", flush=True)


def tek(tohum):
    f = TAB / f"karma_tek_s{tohum}.json"
    if f.exists():
        print("var:", f, flush=True)
        return
    fk = VERI / f"karma_doluluk_{int(T_GECIS)}_s{tohum}.parquet"
    if not fk.exists():
        raise FileNotFoundError(f"{fk} yok: önce 'karma.py kaba --tohum {tohum}'")
    t0 = time.time()
    ag = oz.Ag(ROOT, "tek")
    ag.baslangic_dosyasi = fk
    ol, _ = oz.cizelge(ag, ROOT, T_GECIS, T_SON, EGITIM_BITIS, 3.0)
    kp = oz.KALICI / f"karma_tek_s{tohum}.pkl"
    k = oz.Kosu(ag, _th(), ol, tohum, 5.0, T_GECIS, T_SON, EGITIM_BITIS, kayit_yolu=kp)
    durum = None
    if kp.exists():
        d = pickle.loads(kp.read_bytes())
        m = oz.model_kur(ag, d["th"], d["seed"])
        m.yukle(d["durum"])
        m.olaylar = d["olaylar"]
        durum = (m, d["i"], d["kayit"])
        print("kaldığı yerden:", d["i"], "/", len(ol), "t =", round(m.t, 2), flush=True)
    m, kayit = k.calistir(durum)
    out = dict(_ozet(m, kayit, ol, T_GECIS, T_SON, time.time() - t0), tohum=tohum, ag="tek")
    # tahmin için son durumun doluluğu (İstanbul hattı tam hesap)
    c = ag.cells
    pd.DataFrame({"kol": c.kol.to_numpy(), "x_km": c.x_km.to_numpy(), "z_km": c.z_km.to_numpy(),
                  "lon": c.lon.to_numpy(), "kesim": c.kesim.to_numpy(), "alan_m2": c.alan_m2.to_numpy(),
                  "doluluk": oz.doluluk(m)}).to_parquet(VERI / f"karma_tek_son_doluluk_s{tohum}.parquet")
    with open(oz.KALICI / f"karma_tek_son_s{tohum}.pkl", "wb") as g:
        pickle.dump({"durum": m.durum(), "olaylar": m.olaylar, "th": _th(), "seed": tohum}, g)
    f.write_text(json.dumps(out, ensure_ascii=False, indent=1, default=float))
    print("yazıldı", f, round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("adim", choices=["kaba", "tek"])
    ap.add_argument("--tohum", type=int, nargs="+", default=[1])
    ap.add_argument("--haric", nargs="*", default=[], help="--alan ile: literatürde kalacak düğmeler")
    ap.add_argument("--alan", action="store_true", help="pencere ayarlarını hücrelere yaz (fay boyunca değişen)")
    a = ap.parse_args()
    ap_h = a.haric
    if a.alan:
        EK = "_alan" + ("_haric_" + "_".join(ap_h) if ap_h else "")
        HARIC[:] = ap_h
    for s in a.tohum:
        (kaba if a.adim == "kaba" else tek)(s)
