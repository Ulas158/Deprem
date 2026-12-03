"""Tek ağ doğruluk kanıtı: sıkıştırılmış işleç (seyrek.py) ile tam (sıkıştırmasız) hesabın karşılaştırması.

Alıcı örneği: İstanbul hattı (kuzey kol, Orta Marmara-Çınarcık, 28,0-29,35°D) ve tam bölge dışı hücreler.
Bu alıcılar için bütün 99.803 kaynağa karşı etkileşim satırları sıfırdan (cutde) hesaplanır = gerçek değer.
Senaryolar (kayma deseni): İstanbul'da küçük kırılma, 1999 İzmit benzeri, 1912 Ganos benzeri, her yerde düzgün yükleme.
Çıktı: reports/tables/tek_ag_dogruluk.json
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts"))
from deprem.mekanik import geometri as g  # noqa: E402
from deprem.mekanik.seyrek import SeyrekK  # noqa: E402
import tek_ag as ta  # noqa: E402

OUT = ROOT / "data" / "mekanik_tek"


def main(n_ist=400, n_dis=300, tohum=0):
    rng = np.random.default_rng(tohum)
    c = pd.read_parquet(OUT / "hucreler.parquet")
    U = ta._u()
    tam = U["tam"].astype(bool)
    kab = (c.katman == "kabuk").to_numpy()
    ist = np.flatnonzero((c.kol == 0).to_numpy() & (c.lon >= 28.0).to_numpy() & (c.lon <= 29.35).to_numpy() & kab)
    dis = np.flatnonzero(~tam & kab)
    rec = np.concatenate([rng.choice(ist, n_ist, replace=False), rng.choice(dis, n_dis, replace=False)])
    grup = np.array(["istanbul"] * n_ist + ["tam_disi"] * n_dis)

    t0 = time.time()
    tum = np.arange(len(c))
    fg = OUT / f"dogruluk_G_{n_ist}_{n_dis}_{tohum}.npy"
    if fg.exists():
        G = np.load(fg)
    else:
        G = np.zeros((len(rec), len(c)), np.float32)
        for a in range(0, len(rec), 50):
            G[a:a + 50] = g.etkilesim_blok(U, rec[a:a + 50], tum, ta.MU_EFF) * ta._olcek()
            print("tam satır", a + 50, "/", len(rec), round(time.time() - t0), "s", flush=True)
        np.save(fg, G)
    sonuclar = {}
    for surum, ince in (("kaba_uzak", False), ("ince_alici_uzak", True)):
        if ince and not (OUT / "K_uzak_ince.npy").exists():
            continue
        K = SeyrekK(OUT, c.alan_m2.to_numpy(), bellek=False, ince_uzak=ince)
        sonuclar[surum] = _karsilastir(K, G, rec, grup, c)
    f = ROOT / "reports" / "tables" / "tek_ag_dogruluk.json"
    f.write_text(json.dumps(sonuclar, ensure_ascii=False, indent=1))
    print("yazıldı", f, round(time.time() - t0), "s")


def _karsilastir(K, G, rec, grup, c):
    n_ist, n_dis = int((grup == "istanbul").sum()), int((grup == "tam_disi").sum())
    lon, z = c.lon.to_numpy(), c.z_km.to_numpy()
    kol = c.kol.to_numpy()
    sen = {
        "istanbul_kucuk_kirilma (Kumburgaz, 3-10 km, 0,3 m)":
            np.where((c.kesim == "Kumburgaz Fayı").to_numpy() & (z > 3) & (z < 10), 0.3, 0.0),
        "1999_izmit_benzeri (kuzey kol 29,35-30,6°D, 0-16 km, 3 m)":
            np.where((kol == 0) & (lon > 29.35) & (lon < 30.6) & (z < 16), 3.0, 0.0),
        "1912_ganos_benzeri (26,6-27,3°D, 0-16 km, 3 m)":
            np.where((kol == 0) & (lon > 26.6) & (lon < 27.3) & (z < 16), 3.0, 0.0),
        "duzgun_yukleme (her hücre 1 cm)": np.full(len(c), 0.01),
    }
    sonuc = {"alici_sayisi": {"istanbul": n_ist, "tam_disi": n_dis}, "senaryolar": {}}
    for ad, d in sen.items():
        d = d.astype(np.float32)
        gercek = G @ d
        yaklas = (K @ d)[rec]
        r = {}
        for gr in ("istanbul", "tam_disi"):
            m = grup == gr
            e, y = gercek[m], yaklas[m]
            fark = y - e
            olcek = np.percentile(np.abs(e), 95)
            r[gr] = {
                "goreli_hata_norm": float(np.linalg.norm(fark) / max(np.linalg.norm(e), 1e-12)),
                "max_fark_bar": float(np.abs(fark).max() / 1e5),
                "medyan_fark_bar": float(np.median(np.abs(fark)) / 1e5),
                "tipik_gerilme_bar_p95": float(olcek / 1e5),
                "isaret_degisen_oran(|g|>0,1 bar)": float(np.mean((np.sign(e) != np.sign(y))[np.abs(e) > 1e4])) if (np.abs(e) > 1e4).any() else 0.0,
            }
        sonuc["senaryolar"][ad] = r
        print(ad, json.dumps(r, ensure_ascii=False), flush=True)
    sonuc["kosegen_fark_goreli"] = float(np.abs(K.diagonal()[rec] - G[np.arange(len(rec)), rec]).max()
                                         / np.abs(G[np.arange(len(rec)), rec]).max())
    return sonuc


if __name__ == "__main__":
    main()
