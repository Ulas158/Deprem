"""Düzeltilmiş fay hafızası: ön kayıtlı kararlar (V1, V2, D1, D2, S1) ve ikincil tablolar.

Önce: scripts/fault_memory_fix.py sentetik, scripts/fault_memory_fix.py gercek,
      scripts/fault_memory_etas.py (runs/fault_memory/etas.npz)
Ön kayıt: docs/onkayit_fay_hafizasi_duzeltme.md
Çıktı: reports/tables/fay_hafizasi_duzeltme_*.csv, runs/fault_memory_fix/ozet.json
"""

from __future__ import annotations

import json
import pickle
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fault_memory_score as fms  # noqa: E402

from deprem import fault_memory as fm  # noqa: E402
from deprem.region import SUBREGIONS  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RUN = ROOT / "runs" / "fault_memory_fix"
TAB = ROOT / "reports" / "tables"
MARMARA = SUBREGIONS["marmara"]
VERS = ["eski", "duzeltilmis", "onkayit_mu", "sadece_ref", "sadece_ortak"]


def synthetic():
    rows = []
    for f in sorted((RUN / "sentetik").glob("*.json")):
        d = json.load(open(f))
        for k, v in d.items():
            if isinstance(v, dict):
                rows.append({"dunya": d["kind"], "tohum": d["seed"], "surum": k, "ig": v["ig"], "N": v["N"],
                             "a_ort": v.get("a_ort_2026"), "e_ort": v.get("e_ort_2026"),
                             "ess": v.get("ess_ort")})
    df = pd.DataFrame(rows)
    summ = []
    for (kind, ver), g in df.groupby(["dunya", "surum"]):
        x = g["ig"].to_numpy()
        t = stats.ttest_1samp(x, 0.0, alternative="greater")
        summ.append({"dünya": kind, "sürüm": ver, "dünya sayısı": len(x), "ortalama kazanç": round(x.mean(), 3),
                     "std": round(x.std(ddof=1), 3), "en az": round(x.min(), 3), "en çok": round(x.max(), 3),
                     "p (kazanç>0, t)": round(float(t.pvalue), 4), "ort. olay": round(g["N"].mean(), 1),
                     "ort. α (2026)": round(g["a_ort"].mean(), 2)})
    summ = pd.DataFrame(summ)
    # sızıntı: hafızasız dünyalarda Δ = haritalı − haritasız (düzeltilmiş)
    piv = df.pivot_table(index=["dunya", "tohum"], columns="surum", values="ig")
    delta = {}
    for kind in piv.index.get_level_values(0).unique():
        p = piv.loc[kind]
        for m in ("eski", "duzeltilmis"):
            if f"{m}_harita" in p:
                delta[(kind, m)] = (p[f"{m}_harita"] - p[f"{m}_haritasiz"]).to_numpy()
    return df, summ, delta


def main():
    out = {}
    df, summ, delta = synthetic()
    TAB.mkdir(parents=True, exist_ok=True)
    summ.to_csv(TAB / "fay_hafizasi_duzeltme_sentetik.csv", index=False)
    df.to_csv(TAB / "fay_hafizasi_duzeltme_sentetik_dunyalar.csv", index=False)
    s = summ.set_index(["dünya", "sürüm"])
    v1p = s.loc[("poisson", "duzeltilmis_haritasiz"), "p (kazanç>0, t)"]
    v2 = s.loc[("bpt", "duzeltilmis_haritasiz")]
    out["V1"] = {"p": float(v1p), "saglandi": bool(v1p >= 0.05)}
    out["V2"] = {"ort": float(v2["ortalama kazanç"]), "p": float(v2["p (kazanç>0, t)"]),
                 "saglandi": bool(v2["ortalama kazanç"] > 0 and v2["p (kazanç>0, t)"] < 0.05)}
    dl = {f"{k[0]}_{k[1]}": {"ort": float(v.mean()), "q95": float(np.quantile(v, 0.95)), "tum": v.round(4).tolist()}
          for k, v in delta.items()}
    out["sizinti_sentetik"] = dl

    # ------------------------------------------------------------- gerçek veri
    if not (RUN / "duzeltilmis_haritasiz.npz").exists():
        print(summ.to_string())
        json.dump(out, open(RUN / "ozet.json", "w"), ensure_ascii=False, indent=1)
        return
    rng = np.random.default_rng(7)
    sec = pd.read_csv(RUN / "sections.csv")
    coords = pickle.load(open(RUN / "sections_coords.pkl", "rb"))
    S = len(sec)
    frac = np.minimum(1.0, sec["len_km"].to_numpy() / sec["L_kar"].to_numpy())
    years = np.arange(1900, 2026)
    tg_main = fms.targets(coords, fm.M_TARGET, True)
    tg_all = fms.targets(coords, fm.M_TARGET, False)
    n_main = fms.event_matrix(tg_main, years, S)
    n_all = fms.event_matrix(tg_all, years, S)
    E = np.load(ROOT / "runs" / "fault_memory" / "etas.npz")
    ey, lam = E["years"], E["lam"]
    sl = slice(int(ey[0] - years[0]), int(ey[-1] - years[0]) + 1)
    mmask = MARMARA.contains(sec.rename(columns={"mid_lat": "latitude", "mid_lon": "longitude"})).to_numpy()

    Q = {}
    for v in VERS:
        for mp in ("haritasiz", "harita"):
            f = RUN / f"{v}_{mp}.npz"
            if f.exists():
                A = np.load(f)
                qR = A["pR"][:-1].astype(float) * frac
                qP = A["pP"][:-1].astype(float) * frac
                Q[f"{v}_{mp}"] = ((1 - fm.FLOOR) * qR + fm.FLOOR * qP, qP, A)

    def h1(key, n=n_main, mask=None):
        qRs, qP, _ = Q[key]
        return fms.summarize(key, fms.bern_ll(qRs, n) - fms.bern_ll(qP, n), n, years, rng, mask_sec=mask)

    def h2(key, mask=None):
        qRs, qP, _ = Q[key]
        g = qRs[sl] / qP[sl]
        return fms.summarize(key, fms.pois_ll(lam * g, n_all[sl]) - fms.pois_ll(lam, n_all[sl]), n_all[sl], ey,
                             rng, mask_sec=mask, poisson=True)

    d1 = h1("duzeltilmis_haritasiz")
    d1["karşılaştırma"] = "D1: düzeltilmiş hafıza (haritasız) − hafızasız, ana şoklar M≥6,5, 1900-2025"
    d2 = h2("duzeltilmis_haritasiz")
    d2["karşılaştırma"] = "D2: ETAS × düzeltilmiş hafıza çarpanı (haritasız) − ETAS, tüm M≥6,5, 1920-2025"
    adj = fms.holm([d1["p (tek yönlü)"], d2["p (tek yönlü)"]])
    d1["Holm p"], d2["Holm p"] = round(adj[0], 4), round(adj[1], 4)
    for d in (d1, d2):
        d["karar"] = "destekleniyor" if (d["olay başına kazanç"] > 0 and d["Holm p"] < 0.05
                                          and out["V1"]["saglandi"]) else "desteklenmedi"
    prim = pd.DataFrame([d1, d2])
    prim.to_csv(TAB / "fay_hafizasi_duzeltme_birincil.csv", index=False)

    rows = []
    lab = {"eski": "eski (PR #24, hatalı)", "duzeltilmis": "düzeltilmiş",
           "onkayit_mu": "ilk düzeltme (μ ölçeği + ortak, yanlı)", "sadece_ref": "yalnız başvuru hızı ölçeği",
           "sadece_ortak": "yalnız ortak ağırlık"}
    for key in Q:
        v, mp = key.rsplit("_", 1)
        r1, r2 = h1(key), h2(key)
        rows.append({"sürüm": lab[v], "harita izi": "var" if mp == "harita" else "yok",
                     "H1 kazanç": r1["olay başına kazanç"], "H1 %95 GA": r1["%95 GA"], "H1 p": r1["p (tek yönlü)"],
                     "ETAS kazanç": r2["olay başına kazanç"], "ETAS %95 GA": r2["%95 GA"],
                     "ETAS p": r2["p (tek yönlü)"]})
    tum = pd.DataFrame(rows)
    tum.to_csv(TAB / "fay_hafizasi_duzeltme_surumler.csv", index=False)

    ik = []
    for key in ("duzeltilmis_haritasiz", "duzeltilmis_harita"):
        for mm in (6.0, 7.0):
            t = fms.targets(coords, mm, True)
            n = fms.event_matrix(t, years, S)
            r = h1(key, n=n)
            r["karşılaştırma"] = f"{key}: eşik M≥{mm:.1f}"
            ik.append(r)
        r = h1(key, mask=mmask)
        r["karşılaştırma"] = f"{key}: Marmara alt bölgesi, ana şoklar"
        ik.append(r)
        r = h2(key, mask=mmask)
        r["karşılaştırma"] = f"{key}: Marmara, ETAS × çarpan − ETAS"
        ik.append(r)
    ikincil = pd.DataFrame(ik)
    ikincil.to_csv(TAB / "fay_hafizasi_duzeltme_ikincil.csv", index=False)

    # S1 sızıntı
    ig_map = float(tum[(tum["sürüm"] == "düzeltilmiş") & (tum["harita izi"] == "var")]["H1 kazanç"].iloc[0])
    ig_nomap = float(d1["olay başına kazanç"])
    dreal = ig_map - ig_nomap
    q95 = dl["poisson_duzeltilmis"]["q95"]
    out["S1"] = {"delta_gercek": dreal, "poisson_q95": q95,
                 "karar": "sızıntıyla açıklanabilir" if dreal < q95 else "sızıntıyla tam açıklanamıyor"}
    eski_d = tum[tum["sürüm"].str.startswith("eski")].set_index("harita izi")["H1 kazanç"]
    out["S1_eski"] = {"delta_gercek": float(eski_d["var"] - eski_d["yok"]),
                      "poisson_q95": dl["poisson_eski"]["q95"]}

    # Sonuç sonrası (ön kayıtsız): bootstrap p'sinin yapay hafızasız dünyalarda yanlış alarm oranı ve
    # gerçek kazancın hafızasız dünyalardaki kazanç dağılımına göre sıra p'si
    kal = {}
    rng2 = np.random.default_rng(1)
    for v in ("duzeltilmis_haritasiz", "duzeltilmis_harita", "eski_haritasiz", "eski_harita"):
        ps, igs = [], []
        for f in sorted((RUN / "sentetik").glob("poisson_*.json")):
            d = json.load(open(f))[v]
            yrs = np.arange(1900, 1900 + len(d["dl_year"]))
            b = fms.block_boot(np.array(d["dl_year"]), np.array(d["n_year"]), yrs, rng2)
            ps.append((1 + (b <= 0).sum()) / (fms.B + 1))
            igs.append(d["ig"])
        mp = "var" if v.endswith("_harita") else "yok"
        real = float(tum[(tum["sürüm"] == lab[v.rsplit("_", 1)[0]]) & (tum["harita izi"] == mp)]["H1 kazanç"].iloc[0])
        igs = np.array(igs)
        kal[v] = {"yanlis_alarm_orani": float(np.mean(np.array(ps) < 0.05)), "gercek_kazanc": real,
                  "hafizasiz_dunya_kazanclari": igs.round(4).tolist(),
                  "sira_p": float((1 + (igs >= real).sum()) / (len(igs) + 1))}
    out["kalibrasyon"] = kal

    # İzmit kontrolü
    iz = {}
    for key in Q:
        f = RUN / f"{key}_izmit.json"
        if f.exists():
            iz[key] = json.load(open(f))
    out["izmit"] = iz

    # ızgara, Marmara 30 yıl
    for key in ("duzeltilmis_haritasiz", "duzeltilmis_harita", "eski_haritasiz", "eski_harita"):
        if key not in Q:
            continue
        A = Q[key][2]
        gr, wg = A["grid"], A["wg"]
        out[f"izgara_{key}"] = {"a_ort_2026": float(wg[-1] @ gr[:, 0]), "e_ort_2026": float(wg[-1] @ gr[:, 1]),
                                "en_agir": [float(x) for x in gr[np.argmax(wg[-1])]],
                                "en_agir_pay": float(wg[-1].max())}
        if len(A["ess"]):
            out[f"ess_{key}"] = float(A["ess"][:, 1].mean())
    mar_rows = []
    agg = {}
    mar = sec[mmask & (sec["v"] >= 10)].sort_values("mid_lon")
    fr = np.minimum(1.0, mar["len_km"] / mar["L_kar"]).to_numpy()
    for key in ("duzeltilmis_haritasiz", "duzeltilmis_harita", "eski_harita"):
        if key not in Q:
            continue
        A = Q[key][2]
        p30, p30P = A["p30"][mar.index], A["p30P"][mar.index]
        for lo, hi, nm in ((26.0, 30.6, "Ganos-İzmit ana Marmara fayı"),
                           (27.9, 29.3, "Orta Marmara (İstanbul açıkları)")):
            mm = mar["mid_lon"].between(lo, hi).to_numpy()
            agg[f"{key}|{nm}"] = {"hafızalı": float(1 - np.exp(-(p30[mm] * fr[mm]).sum())),
                                  "hafızasız": float(1 - np.exp(-(p30P[mm] * fr[mm]).sum()))}
        if key == "duzeltilmis_haritasiz":
            lq = A["last_q"]
            for j, i in enumerate(mar.index):
                mar_rows.append({"boylam": round(mar.at[i, "mid_lon"], 2), "kayma hızı": round(mar.at[i, "v"], 1),
                                 "son kırılma medyan": round(float(lq[1][i])),
                                 "son kırılma %10-%90": f"{lq[0][i]:.0f}-{lq[2][i]:.0f}",
                                 "30 yıl hafızalı": round(float(p30[j]), 3),
                                 "30 yıl hafızasız": round(float(p30P[j]), 3)})
    pd.DataFrame(mar_rows).to_csv(TAB / "fay_hafizasi_duzeltme_marmara_2026.csv", index=False)
    out["marmara_30y"] = agg

    json.dump(out, open(RUN / "ozet.json", "w"), ensure_ascii=False, indent=1, default=float)
    pd.set_option("display.width", 250)
    print(summ.to_string())
    print(prim.to_string())
    print(tum.to_string())
    print(ikincil.to_string())
    print(json.dumps(out, ensure_ascii=False, indent=1, default=float))


if __name__ == "__main__":
    main()
