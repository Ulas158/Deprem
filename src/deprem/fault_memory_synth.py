"""Gerçeği bilinen yapay dünyalar: fay hafızası süzgecinin yanlılık, güç ve sızıntı sınaması.

Ön kayıt: ``docs/onkayit_fay_hafizasi_duzeltme.md`` bölüm 3.

Kâhin: gerçek μ, α ve son kırılma zamanlarıyla hesaplanan olasılık (yöntemin ulaşabileceği üst sınır).

Gerçek parça ağı üzerinde 1000-2025 arası yıllık adımlarla depremler üretilir:

* ``kind="poisson"``: parça başına başlama olasılığı (1 − exp(−1/μ)) × (boy / L_kar), hafıza yok;
* ``kind="bpt"``: aynı ama tehlike BPT(μ, α = 0,5) yenilenme tehlikesi (son kırılmadan beri geçen süre).

Kırık, süzgecin örnekleyicisiyle aynı kuralla çizilir; kırılan parçaların saati sıfırlanır. Gözlem
kataloğu ve "harita" (her parçada yalnız son kırılma) gerçek verideki biçimde üretilir.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

from . import fault_memory as fm

T0 = 1000
T_END = 2026
ALPHA_TRUE = 0.5
M_SD = 0.25


def true_mu(sec: fm.Sections, rng) -> np.ndarray:
    """Modelin öncülünden (ε_g = 0) parça başına bir gerçek μ."""
    df = sec.df
    v = df["v"].to_numpy()
    vmin, vmax = df["v_min"].to_numpy(), df["v_max"].to_numpy()
    has = np.isfinite(vmin) & np.isfinite(vmax) & (vmax > vmin)
    vs = np.where(has, vmin + rng.random(len(df)) * (vmax - vmin), v * np.exp(rng.normal(0, 0.3, len(df))))
    vs = np.maximum(vs, 0.1)
    return df["AD_kar"].to_numpy() * np.exp(rng.normal(0, fm.EPS_S_SD, len(df))) / (vs * 1e-3)


def simulate(sec: fm.Sections, kind: str, seed: int, map_frac: float, complete: bool = False):
    """Bir yapay dünya. Dönen: (olay kataloğu, harita izleri {olay indeksi: parçalar}, hedefler)."""
    rng = np.random.default_rng(10_000 * (kind == "bpt") + seed)
    df = sec.df
    S = len(df)
    mu = true_mu(sec, rng)
    frac = np.minimum(1.0, df["len_km"].to_numpy() / df["L_kar"].to_numpy())
    Mkar = df["M_kar"].to_numpy()
    lenk = df["len_km"].to_numpy()
    x, G = fm.forward_recurrence_table(ALPHA_TRUE)
    last = T0 - np.interp(rng.random(S), G, x) * mu
    p_pois = -np.expm1(-1.0 / mu)
    last_ev = np.full(S, -1)              # 1900 sonrası son kırılmanın olay numarası (harita)
    rows, rupts = [], []
    oR = np.zeros((T_END + 1 - 1900, S))
    for Y in range(T0, T_END):
        if kind == "bpt":
            p = fm.bpt_year_prob(np.maximum(Y - last, 1e-3), mu, ALPHA_TRUE)
        else:
            p = p_pois
        if Y >= 1900:
            oR[Y - 1900] = p
        nuc = np.flatnonzero(rng.random(S) < p * frac)
        rng.shuffle(nuc)
        for s in nuc:
            M = Mkar[s] + rng.normal(0, M_SD)
            if M < fm.M_TARGET:
                continue
            Lr = 10 ** (-3.22 + 0.69 * M + rng.normal(0, 0.22))
            half = Lr / 2
            near = np.flatnonzero(sec.dist[s] <= half)
            w = lenk[near]
            centre = rng.choice(near, p=w / w.sum())
            rup = np.flatnonzero(sec.dist[centre] <= half)
            yr = Y + rng.random()
            last[rup] = yr
            # gerçek merkez üssü: başlama parçasının orta noktası çevresinde 3 km
            lat = df.at[s, "mid_lat"] + rng.normal(0, 3) / 111.195
            lon = df.at[s, "mid_lon"] + rng.normal(0, 3) / fm.KX
            n = len(rows)
            if Y >= 1900:
                last_ev[rup] = n
            rows.append({"year": yr, "true_lat": lat, "true_lon": lon, "M": M, "seed_sec": s})
            rupts.append(rup)
    ev = pd.DataFrame(rows)
    # gözlem kataloğu (gerçek verideki seçim ve hatalar)
    hist_old = (ev["year"] >= fm.T_C) & (ev["year"] < 1700) & ((ev["M"] >= 7.0) | complete)
    hist = (ev["year"] >= 1700) & (ev["year"] < 1900)
    inst = ev["year"] >= 1900
    keep = hist_old | hist | inst
    ob = ev[keep].copy()
    is_inst = (ob["year"] >= 1900) | complete
    ob["mag_err"] = np.where(is_inst, 0.1, 0.3)
    ob["horiz_err_km"] = np.where(is_inst, 10.0, 30.0)
    ob["mag"] = ob["M"] + rng.normal(0, 1, len(ob)) * ob["mag_err"]
    ob["latitude"] = ob["true_lat"] + rng.normal(0, 1, len(ob)) * ob["horiz_err_km"] / np.sqrt(2) / 111.195
    ob["longitude"] = ob["true_lon"] + rng.normal(0, 1, len(ob)) * ob["horiz_err_km"] / np.sqrt(2) / fm.KX
    ob["thr"] = np.where((ob["year"] < 1700) & ~complete, 7.0, fm.M_TARGET)
    ob["src"] = np.where(ob["year"] >= 1900, "aletsel", "tarihsel")
    ob["time"] = pd.NaT
    ob["orig"] = ob.index
    ob = ob.sort_values("year").reset_index(drop=True)
    # harita: iz alan olaylar, aletsel olayların map_frac kadarı (en büyükten başlayarak)
    inst_ob = ob[ob["src"] == "aletsel"]
    n_map = int(round(map_frac * len(inst_ob)))
    chosen = inst_ob.sort_values("M", ascending=False).index[:n_map]
    tdfh = {}
    for i in chosen:
        o = int(ob.at[i, "orig"])
        tr = np.flatnonzero(last_ev == o)
        if len(tr):
            tdfh[i] = tr
    # hedefler: 1900-2025 olaylarının gözlenen merkez üssüne en yakın parça (20 km içinde)
    tg = ob[ob["src"] == "aletsel"].copy()
    d = fm.section_distance(sec, tg["latitude"].to_numpy(), tg["longitude"].to_numpy())
    tg["sec"] = d.argmin(1)
    tg["d_km"] = d.min(1)
    tg = tg[(tg["d_km"] <= fm.SEED_KM) & (tg["year"] < T_END - 1)].copy()
    tg["Y"] = np.floor(tg["year"]).astype(int)
    cols = ["year", "time", "latitude", "longitude", "mag", "mag_err", "horiz_err_km", "thr", "src"]
    oracle = {"pR": oR, "pP": np.tile(p_pois, (len(oR), 1)),
              "true_rupt": {i: rupts[int(o)] for i, o in enumerate(ob["orig"].to_numpy())}}
    return ob[cols], tdfh, tg[["Y", "sec", "mag"]], oracle
