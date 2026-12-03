"""Büyük deprem yükleme eğitimi (2 km ağ): kesim başına dayanım (dtau) çarpanı.

Sorun: literatür değerleriyle gerçek büyük depremlerden önce kırılan kesim yalnız %33-46 dolu; model bu depremleri
kendiliğinden üretemiyor. Bu modelde kırılma eşiği = gerilme düşümü (S_fail = dtau), yani doluluk = S / dtau.
Her ana kesimin kendi dayanımı (Ulaş: "her parçanın kendi özellikleri") bir çarpanla ayarlanır:
  f_yeni = f_eski * (doluluk_ort / HEDEF)   (sabit nokta yinelemesi; doluluk, o kesimle örtüşen eğitim depremleri
  öncesindeki ortalama), ve yanlış alarm (gerçekte olmamış kendiliğinden M6,8+) olan kesimde f artırılır.
Fay boyunca diğer düğmeler: pencere ayarları (sigma_h, tM_ref, krip_carpan, a_rs; alan_par). Kırılma düğmeleri
(dtau0, eta_dyn, kalan, kayma_ref) ve sigma_grad literatürde: pencere sigma_grad'ı (~1,8 MPa/km) koşu başına
~16 yanlış M6,8+ üretti (29.11.2026 deneyi), küçük pencerede ayar büyük kırılmayı göremiyor.
Eğitim: 1500-1895 büyük depremleri (1509, 1659, 1719, 1754, 1766 Mayıs, 1766 Ağustos, 1894). Sınav: 1912 ve sonrası.
Kullanım: python scripts/yukleme.py [--tur 5] [--tohum 1 2 3 4]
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
from scipy.ndimage import gaussian_filter1d

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from deprem.mekanik import alan_par, ozumseme as oz  # noqa: E402

KESIMLER = [("Ganos", -1, 27.50), ("Orta Marmara", 27.50, 28.15), ("Kumburgaz", 28.15, 28.60),
            ("Adalar", 28.60, 29.05), ("Çınarcık", 29.05, 29.35), ("İzmit", 29.35, 30.60), ("Düzce", 30.60, 99)]
EGITIM = ("1509-09-10", "1659-02-17", "1719-05-25", "1754-09-02", "1766-05-22", "1766-08-05", "1894-07-10")
SINAV = ("1912-08-09", "1943-06-20", "1963-09-18", "1999-08-17", "1999-11-12", "2022-11-23", "2025-04-23")
HEDEF = 0.95
HARIC = ("dtau0", "eta_dyn", "kalan", "kayma_ref", "sigma_grad")
T_BAS, EGITIM_BITIS = 1500.0, 1895.0
CIKTI = ROOT / "reports" / "tables"


def _kesim_no(c):
    lon, kol = c.lon.to_numpy(), c.kol.to_numpy()
    k = np.full(len(c), -1)
    for i, (_, a, b) in enumerate(KESIMLER):
        k[(kol == 0) & (lon >= a) & (lon < b)] = i
    return k


def ag_kur(f):
    ag = oz.Ag(ROOT, "mta_kaba")
    c = ag.cells
    ap = alan_par.hucre_parametreleri(c)
    for k in HARIC:
        ap.pop(k)
    th = dict(oz.baslangic_theta(), zayif=0.0)
    kn = _kesim_no(c)
    carp = np.ones(len(c))
    i0 = kn >= 0
    carp[i0] = np.asarray(f)[kn[i0]]
    # kol 0 boyunca 10 km yumuşak geçiş (log uzayında)
    x = c.x_km.to_numpy()
    o = np.flatnonzero(i0)[np.argsort(x[i0])]
    g = np.arange(x[o].min(), x[o].max() + 0.5, 0.5)
    prof = gaussian_filter1d(np.interp(g, x[o], np.log(carp[o])), 10.0 / 0.5, mode="nearest")
    carp[o] = np.exp(np.interp(x[o], g, prof))
    ap["dtau0"] = th["dtau0"] * carp
    ag.alan_par = ap
    return ag, th, kn


def kos(f, tohum, t_son=EGITIM_BITIS, puan=EGITIM):
    ag, th, kn = ag_kur(f)
    ol, _ = oz.cizelge(ag, ROOT, T_BAS, t_son, min(EGITIM_BITIS, t_son), 3.0, puan_tarihsel=puan,
                       sinav_tarihsel=() if t_son <= EGITIM_BITIS else SINAV)
    ol = [o for o in ol if o.t < t_son]
    m, kayit = oz.Kosu(ag, th, ol, tohum, 400.0, T_BAS, t_son, min(EGITIM_BITIS, t_son)).calistir()
    kd = pd.DataFrame(kayit)
    b = kd[kd.tip == "buyuk"] if len(kd) else kd
    gercek = [(o.t, o.x0, o.x1) for o in ol if o.tip == "buyuk"]
    sahte = oz.sahte_say(m, ol, T_BAS, t_son)
    # sahte olayın kesimi: kırılma ortasının en yakın kol 0 hücresi
    c = ag.cells
    x0 = c.x_km.to_numpy()
    s_kes = []
    for e in sahte:
        xm = 0.5 * (e["x0"] + e["x1"])
        j = np.flatnonzero(kn >= 0)
        s_kes.append(int(kn[j[np.argmin(np.abs(x0[j] - xm))]]))
    return {"f": list(map(float, f)), "tohum": tohum,
            "olay": [{"t": float(r.t), "mw": float(r.mw), "doluluk": float(r.doluluk), "mw_model": float(r.mw_model),
                      "x0": float(g[1]), "x1": float(g[2])}
                     for r in b.itertuples() for g in gercek if abs(g[0] - r.t) < 1e-6],
            "sahte": [{"t": float(e["t"]), "mw": float(e["mw"]), "kesim": k} for e, k in zip(sahte, s_kes)],
            "n_olay": len(m.olaylar)}


def kesim_dolulugu(sonuclar, f):
    """Her kesim için: örtüşen eğitim depremleri öncesi ortalama doluluk ve tohum başına sahte sayısı."""
    ag, _, kn = ag_kur(f)
    c = ag.cells
    x = c.x_km.to_numpy()
    n = len(KESIMLER)
    top, ag_t, sah = np.zeros(n), np.zeros(n), np.zeros(n)
    for s in sonuclar:
        for e in s["olay"]:
            for k in range(n):
                xk = x[kn == k]
                if len(xk) == 0:
                    continue
                ort = max(0.0, min(e["x1"], xk.max()) - max(e["x0"], xk.min()))
                if ort > 0:
                    top[k] += ort * e["doluluk"]
                    ag_t[k] += ort
        for e in s["sahte"]:
            if e["kesim"] >= 0:
                sah[e["kesim"]] += 1
    dol = np.where(ag_t > 0, top / np.maximum(ag_t, 1e-9), np.nan)
    return dol, sah / max(len(sonuclar), 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tur", type=int, default=5)
    ap.add_argument("--tohum", type=int, nargs="+", default=[1, 2, 3, 4])
    ap.add_argument("--is", type=int, default=3)
    a = ap.parse_args()
    log = CIKTI / "yukleme_egitimi.jsonl"
    f = np.ones(len(KESIMLER))
    if log.exists():  # kaldığı yerden
        sat = [json.loads(l) for l in log.read_text().splitlines() if l.strip()]
        if sat:
            f = np.array(sat[-1]["f_yeni"])
    for tur in range(a.tur):
        t0 = time.time()
        with ProcessPoolExecutor(getattr(a, "is")) as ex:
            son = list(ex.map(kos, [f] * len(a.tohum), a.tohum))
        dol, sah = kesim_dolulugu(son, f)
        oran = np.where(np.isfinite(dol), np.clip(dol / HEDEF, 0.5, 1.5), 1.0)
        # yanlış alarm: kesim fazla zayıf -> dayanım artır (tohum başına her sahte için %15)
        oran = oran * (1 + 0.15 * sah)
        # örtüşen eğitim depremi olmayan kesim: komşularının ortalaması (Kumburgaz gibi)
        f_yeni = f * oran
        bos = ~np.isfinite(dol)
        if bos.any() and (~bos).any():
            f_yeni[bos] = np.exp(np.interp(np.flatnonzero(bos), np.flatnonzero(~bos), np.log(f_yeni[~bos])))
        kayit = {"tur": tur, "f": f.tolist(), "doluluk": [None if not np.isfinite(d) else float(d) for d in dol],
                 "sahte_tohum_basi": sah.tolist(), "f_yeni": f_yeni.tolist(), "sure_s": round(time.time() - t0),
                 "kosular": son}
        with open(log, "a") as g:
            g.write(json.dumps(kayit, ensure_ascii=False) + "\n")
        print(f"tur {tur}: doluluk {np.round(dol, 2)} sahte/tohum {np.round(sah, 2)} f {np.round(f, 3)} -> "
              f"{np.round(f_yeni, 3)} ({round(time.time() - t0)} s)", flush=True)
        f = f_yeni


if __name__ == "__main__":
    main()
