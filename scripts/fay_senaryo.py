"""Tarihsel Marmara kırılma senaryoları + düzeltilmiş fay hafızası: çalıştırma ve ön kayıtlı kurallar.

Ön kayıt: docs/onkayit_fay_senaryo.md

Kullanım:
    python scripts/fay_senaryo.py calistir --jobs 4     # 4 sürüm × 3 tohum, runs/fay_senaryo/
    python scripts/fay_senaryo.py puanla                # K0-K4, reports/tables/fay_senaryo_*.csv
"""

from __future__ import annotations

import argparse
import json
import logging
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fault_memory_fix as fx  # noqa: E402
import fault_memory_score as fms  # noqa: E402

from deprem import fault_memory as fm  # noqa: E402
from deprem import fay_senaryo as fsn  # noqa: E402
from deprem.region import SUBREGIONS  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "runs" / "fay_senaryo"
TAB = ROOT / "reports" / "tables"
SURUMLER = ("temel",) + fsn.SENARYO_TURLERI
TOHUMLAR = (2026, 2027, 2028)
BOLGELER = (("ana", "Ganos-İzmit ana Marmara fayı", 26.0, 30.6),
            ("orta", "Orta Marmara (İstanbul açıkları)", 27.9, 29.3))
PR26 = {"ana": 0.26, "orta": 0.09}
log = logging.getLogger("senaryo")

_CACHE = {}


def _veri():
    if not _CACHE:
        sec = fm.build_sections(fx.GEM)
        ev = fm.load_events(ROOT)
        _CACHE.update(sec=sec, ev=ev)
    return _CACHE["sec"], _CACHE["ev"]


def tek_calisma(args):
    surum, tohum = args
    f = OUT / f"{surum}_{tohum}.npz"
    if f.exists():
        return surum, tohum, 0.0
    t0 = time.time()
    sec, ev = _veri()
    rupt = fm.sample_ruptures(sec, ev, {}, fm.K_DRAWS, np.random.default_rng(tohum))
    if surum != "temel":
        rupt, kayit, es = fsn.bagla(rupt, ev, sec.df, surum, np.random.default_rng(tohum + 500))
        kayit.to_csv(OUT / f"{surum}_{tohum}_senaryo_secimi.csv", index=False)
        json.dump({k: int(v) for k, v in es.items()}, open(OUT / f"{surum}_{tohum}_eslesme.json", "w"))
    o = fx.run_filter(sec, ev, rupt, "duzeltilmis", tohum + 1, horizon=True)
    np.savez_compressed(f, years=fx.YEARS, **o)
    return surum, tohum, time.time() - t0


def calistir(jobs: int):
    OUT.mkdir(parents=True, exist_ok=True)
    sec, ev = _veri()
    sec.df.to_csv(OUT / "sections.csv", index=False)
    # eşleme ve parça ataması kontrolü (çalışma durursa burada durur)
    es = fsn.olay_eslestir(ev, fsn.senaryo_tablosu("karma"))
    kod = fsn.ana_fay_parcalari(sec.df)
    json.dump({"eslesme": {k: {"indeks": int(i), "yil": round(float(ev.at[i, "year"]), 3),
                               "m": float(ev.at[i, "mag"]), "kaynak": ev.at[i, "src"]} for k, i in es.items()},
               "kesim_parca": {c: [int(i) for i in kod.index[kod == c]] for c in kod.unique()}},
              open(OUT / "eslesme.json", "w"), ensure_ascii=False, indent=1)
    işler = [(s, t) for t in TOHUMLAR for s in SURUMLER]
    with ProcessPoolExecutor(jobs) as ex:
        for s, t, dur in ex.map(tek_calisma, işler):
            log.info("%s %d bitti (%.0f sn)", s, t, dur)


def bolge_olasiligi(sec, p30, p30P, mask):
    fr = np.minimum(1.0, sec["len_km"] / sec["L_kar"]).to_numpy()
    return (float(1 - np.exp(-(p30[mask] * fr[mask]).sum())),
            float(1 - np.exp(-(p30P[mask] * fr[mask]).sum())))


def kural(d: np.ndarray, esik: float = 0.02) -> dict:
    m = float(d.mean())
    se = float(d.std(ddof=1) / np.sqrt(len(d))) if len(d) > 1 else float("nan")
    return {"ortalama fark (puan)": round(100 * m, 2), "SH (puan)": round(100 * se, 2),
            "tohum farkları (puan)": " / ".join(f"{100 * x:+.1f}" for x in d),
            "kural sağlandı": bool(abs(m) >= esik and abs(m) > 2 * se)}


def puanla():
    sec = pd.read_csv(OUT / "sections.csv")
    kod = fsn.ana_fay_parcalari(sec)
    mar = (sec["v"] >= 10) & SUBREGIONS["marmara"].contains(
        sec.rename(columns={"mid_lat": "latitude", "mid_lon": "longitude"}))
    maskeler = {k: (mar & sec["mid_lon"].between(lo, hi)).to_numpy() for k, _, lo, hi in BOLGELER}
    maskeler["oyk"] = sec.index.isin(kod.index[kod == "OYK"])
    adlar = {k: ad for k, ad, _, _ in BOLGELER} | {"oyk": "Orta Yükselim / Kumburgaz (OYK)"}

    # hedefler (PR #26 H1 ile aynı)
    import pickle
    coords = pickle.load(open(ROOT / "runs" / "fault_memory_fix" / "sections_coords.pkl", "rb")) \
        if (ROOT / "runs" / "fault_memory_fix" / "sections_coords.pkl").exists() else None
    if coords is None:
        coords = fm.build_sections(fx.GEM).coords
    years = np.arange(1900, 2026)
    tg = fms.targets(coords, fm.M_TARGET, True)
    n = fms.event_matrix(tg, years, len(sec))
    frac = np.minimum(1.0, sec["len_km"] / sec["L_kar"]).to_numpy()
    mmask = SUBREGIONS["marmara"].contains(sec.rename(columns={"mid_lat": "latitude",
                                                               "mid_lon": "longitude"})).to_numpy()

    P, LL, IG, LAST = {}, {}, {}, {}
    for s in SURUMLER:
        for t in TOHUMLAR:
            A = np.load(OUT / f"{s}_{t}.npz")
            for k, m in maskeler.items():
                P[(s, t, k)] = bolge_olasiligi(sec, A["p30"], A["p30P"], m)
            qR = A["pR"][:-1].astype(float) * frac
            qP = A["pP"][:-1].astype(float) * frac
            qRs = (1 - fm.FLOOR) * qR + fm.FLOOR * qP
            ll = fms.bern_ll(qRs, n)
            LL[(s, t)] = float(ll[:, mmask].sum())
            IG[(s, t)] = float((ll - fms.bern_ll(qP, n)).sum() / max((n > 0).sum(), 1))
            LAST[(s, t)] = A["last_q"]

    # olasılık tablosu
    rows = []
    for s in SURUMLER:
        for k in maskeler:
            h = np.array([P[(s, t, k)][0] for t in TOHUMLAR])
            p = np.array([P[(s, t, k)][1] for t in TOHUMLAR])
            rows.append({"sürüm": s, "bölge": adlar[k], "30 yıl hafızalı": round(h.mean(), 3),
                         "tohum aralığı": f"{h.min():.3f}-{h.max():.3f}", "30 yıl hafızasız": round(p.mean(), 3)})
    olas = pd.DataFrame(rows)
    olas.to_csv(TAB / "fay_senaryo_marmara_30y.csv", index=False)

    out = {}
    # K0
    k0 = {k: float(np.mean([P[("temel", t, k)][0] for t in TOHUMLAR])) for k in ("ana", "orta")}
    out["K0"] = {"temel": k0, "PR26": PR26,
                 "saglandi": bool(all(abs(k0[k] - PR26[k]) <= 0.02 + 0.005 for k in k0))}
    # K1, K2
    kr = []
    for ad, a, b, bolgeler in (("K1", "istanbul_1894", "istanbul_1766", ("orta",)),
                               ("K1 (bilgi: OYK)", "istanbul_1894", "istanbul_1766", ("oyk", "ana")),
                               ("K2", "karma", "temel", ("ana", "orta"))):
        for k in bolgeler:
            d = np.array([P[(a, t, k)][0] - P[(b, t, k)][0] for t in TOHUMLAR])
            kr.append({"kural": ad, "karşılaştırma": f"{a} − {b}", "bölge": adlar[k]} | kural(d))
    kr = pd.DataFrame(kr)
    # K3
    dll = np.array([LL[("istanbul_1894", t)] - LL[("istanbul_1766", t)] for t in TOHUMLAR])
    out["K3"] = {"dLL_tohumlar": dll.round(3).tolist(), "dLL_ort": float(dll.mean()),
                 "karar": ("geçmiş veri istanbul_1894'ü yeğliyor" if dll.mean() >= np.log(10) else
                           "geçmiş veri istanbul_1766'yı yeğliyor" if dll.mean() <= -np.log(10) else
                           "geçmiş veri iki senaryoyu ayırt edemiyor"),
                 "marmara_hedef_sayisi": int((n[:, mmask] > 0).sum())}
    # K4
    ig = {s: float(np.mean([IG[(s, t)] for t in TOHUMLAR])) for s in SURUMLER}
    out["K4"] = {"H1_kazanc": ig, "karma_eksi_temel": ig["karma"] - ig["temel"],
                 "uyari": bool(ig["karma"] - ig["temel"] < -0.01)}
    kr.to_csv(TAB / "fay_senaryo_kurallar.csv", index=False)

    # OYK ve Adalar parçalarının son kırılma yılı (medyan, %10-%90), tohum 2026
    son = []
    for c in ("BYK", "OYK", "ADA"):
        idx = kod.index[kod == c]
        for s in SURUMLER:
            lq = LAST[(s, TOHUMLAR[0])]
            son.append({"kesim": c, "sürüm": s,
                        "son kırılma medyan": int(np.median(lq[1][idx])),
                        "%10": int(np.median(lq[0][idx])), "%90": int(np.median(lq[2][idx]))})
    pd.DataFrame(son).to_csv(TAB / "fay_senaryo_son_kirilma.csv", index=False)
    json.dump(out, open(OUT / "ozet.json", "w"), ensure_ascii=False, indent=1)
    pd.set_option("display.width", 250)
    print(olas.to_string())
    print(kr.to_string())
    print(pd.DataFrame(son).to_string())
    print(json.dumps(out, ensure_ascii=False, indent=1))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mod", choices=["calistir", "puanla"])
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    calistir(a.jobs) if a.mod == "calistir" else puanla()


if __name__ == "__main__":
    main()
