"""Ek deneme 2: depremden depreme ilerleyen, ıskalayınca geri dönüp ayar arayan geniş arama.

Kurallar: docs/onkayit_ince_parca.md, "Ek deneme 2". Eğitim 2003-2019, kilitli sınama 2020-2025.

    python scripts/ince_parca_arama.py --sahte 0          # gerçek katalog
    python scripts/ince_parca_arama.py --sahte 1..10      # zamanı karıştırılmış sahte katalog (tohum)
"""

from __future__ import annotations

import argparse
import itertools
import json
import logging
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binom

from deprem import ince_parca as ip
from deprem.faults.gem import load_faults
from deprem.region import Region

ROOT = Path(__file__).resolve().parents[1]
STEP = 0.5
ALARM = 0.05
TRAIN_END = 2019
BGS = [("parca", 0.5), ("parca", 1), ("parca", 2), ("parca", 5), ("parca", 10), ("parca", 20),
       ("duz", 2.0), ("duz", 5.0), ("duz", 10.0)]
RHOS = (0.1, 0.3, 1.0, 3.0, 10.0)
BETAS = (-1.0, 0.0, 1.0)

G = {}  # alt süreçlerle paylaşılan diziler


def shuffle_times(ev: pd.DataFrame, seed: int) -> pd.DataFrame:
    """1998 sonrası depremlerin zamanlarını 1998-2025 içinde rastgele dağıt (yer ve büyüklük korunur)."""
    rng = np.random.default_rng(seed)
    ev = ev.copy()
    t0 = pd.Timestamp("1998-01-01", tz="UTC")
    t1 = pd.Timestamp("2026-01-01", tz="UTC")
    m = ev.time >= t0
    span = (t1 - t0).total_seconds()
    new = t0 + pd.to_timedelta(rng.uniform(0, span, m.sum()), unit="s")
    ev.loc[m, "time"] = pd.Series(new, index=ev.index[m]).astype(ev.time.dtype)
    ev["t"] = (ev.time - pd.Timestamp("2000-01-01", tz="UTC")).dt.total_seconds() / ip.DAY
    return ev.sort_values("time").reset_index(drop=True)


def with_floor(U, C, ins):
    N = C[ins].sum(0)
    u = np.zeros_like(U)
    u[ins] = 1.0 / len(ins)
    return (U * N[None, :] + 0.5 * u * np.maximum(N, 1)[None, :]) / (N + 0.5 * np.maximum(N, 1))[None, :]


def eval_bg(bi):
    """Bir arka plan için bütün (ETAS biçimi, ρ, β) bileşimleri: eğitim tutturma vektörü, eşik, sınama sonucu."""
    B = G["B"][bi]
    T = G["T"]
    E = G["E"]
    tr, te = G["tr"], G["te"]
    ev_tr, ev_te = G["ev_tr"], G["ev_te"]  # (atom_i, pencere) çiftleri, ins içi sıra
    hits_tr, rows = [], []
    for ki in range(T.shape[0]):
        for rho in RHOS:
            base = B + rho * T[ki]
            for ei in range(E.shape[0]):
                L = base * E[ei]
                Ltr = L[:, tr]
                th = np.partition(Ltr.ravel(), int((1 - ALARM) * Ltr.size))[int((1 - ALARM) * Ltr.size)]
                htr = L[ev_tr[0], ev_tr[1]] >= th
                hte = L[ev_te[0], ev_te[1]] >= th
                frac_te = (L[:, te] >= th).mean()
                hits_tr.append(np.packbits(htr))
                rows.append((bi, ki, rho, ei, int(htr.sum()), int(hte.sum()), float(frac_te)))
    return np.array(hits_tr), rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sahte", type=int, default=0, help="0: gerçek; >0: zamanı karıştırılmış katalog tohumu")
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    out = ROOT / "runs" / "ince_parca" / "arama"
    out.mkdir(parents=True, exist_ok=True)
    t_all = time.time()

    gem = load_faults(ROOT / "data/raw/gem/gem_active_faults_harmonized.geojson", Region("m", 39.6, 41.7, 25.5, 31.0))
    atoms = ip.load_atoms(Path("/mnt/project-files/TDFH_2026.geojson"), gem, step=STEP)
    ev = ip.load_catalog(ROOT / "data/processed/turkey_catalog.csv.gz")
    mc, _ = ip.mc_feature(ev)  # gerçek katalogdan (sahte katalogda da aynı eşik)
    if args.sahte:
        ev = shuffle_times(ev, args.sahte)
    win = ip.windows("2003-01-01", "2026-01-01", 3)
    D = ip.build(atoms, ev, win, mc, 4.0)
    days = ip.win_days(D)
    ins = D.ins
    years = win.yil.to_numpy()
    tr = years <= TRAIN_END
    te = years > TRAIN_END
    logging.info("atom %d (kutu içi %d), hedef %d, Mc %.1f", len(atoms), len(ins), len(D.tgt_atom), mc)

    straight = ip.trig_atom_dist(D)
    combos = list(itertools.product(ip.ALPHAS, ip.CS, ip.PS, ip.D0S))
    V = {k: ip.trig_weights(D, *k) for k in itertools.product(ip.ALPHAS, ip.CS, ip.PS)}
    Fs = {d0: ip.kernel_from_dist(straight, d0) for d0 in ip.D0S}

    def norm(X):
        X = X[ins]
        return (X / max(X[:, tr].mean(), 1e-300)).astype(np.float32)

    T = np.array([norm(np.asarray((Fs[k[3]] @ V[k[:3]]).todense())) for k in combos])
    C = ip.counts_before(D)
    Bs = []
    for kind, v in BGS:
        if kind == "parca":
            U = ip.piece_background(D, ip.make_pieces(atoms, D.comp, v, step=STEP), C)
        else:
            U = with_floor(ip.smooth_background(D, v), C, ins)
        Bs.append(norm(U * days[None, :]))
    Z3 = ip.quiescence(D, ip.make_pieces(atoms, D.comp, 10, step=STEP))[ins]
    Z4 = ip.bvalue_z(D)[ins]
    Z5 = ip.load_deficit(D)[ins]
    betas = list(itertools.product(BETAS, BETAS, BETAS))
    E = np.array([np.exp(b3 * Z3 + b4 * Z4 + b5 * Z5).astype(np.float32) for b3, b4, b5 in betas])
    pos = {a: i for i, a in enumerate(ins)}
    ai = np.array([pos[a] for a in D.tgt_atom])
    wi = D.tgt_win
    order = np.argsort(D.extra["tgt_times"], kind="stable")
    ai, wi = ai[order], wi[order]
    mtr = tr[wi]
    G.update(B=Bs, T=T, E=E, tr=tr, te=te, ev_tr=(ai[mtr], wi[mtr]), ev_te=(ai[~mtr], wi[~mtr]))
    n_tr, n_te = int(mtr.sum()), int((~mtr).sum())
    logging.info("eğitim depremi %d, kilitli sınama depremi %d; bileşim %d", n_tr, n_te,
                 len(BGS) * len(combos) * len(RHOS) * len(betas))

    t = time.time()
    with Pool(args.jobs) as pool:
        res = pool.map(eval_bg, range(len(BGS)))
    H = np.unpackbits(np.concatenate([r[0] for r in res]), axis=1)[:, :n_tr].astype(bool)
    R = pd.DataFrame([row for r in res for row in r[1]],
                     columns=["arka_plan", "etas", "rho", "beta", "egitim_tut", "sinama_tut", "sinama_alarm"])
    logging.info("arama: %.0f s", time.time() - t)

    # --- geri dönüşlü adım adım arama (Ulas'ın yöntemi) ---
    cum = np.zeros(len(R), np.int32)
    cur = 0
    steps = []
    for k in range(n_tr):
        hit = bool(H[cur, k])
        cum += H[:, k]
        if not hit:
            cur = int(np.argmax(cum))  # o ana kadarki bütün depremleri en çok tutturan (eşitlikte ilk)
        steps.append({"sira": k, "tuttu_mu": hit, "secili": cur, "secilinin_toplami": int(cum[cur]),
                      "tum_tutan_bilesim_sayisi": int((cum == k + 1).sum())})
    S = pd.DataFrame(steps)
    best = int(np.argmax(cum))
    top = np.argsort(-cum, kind="stable")[:10]

    # --- sabit harita (zaman yok): 5 km parça arka planı, eğitim sonu sayımlarıyla dondurulmuş ---
    Bp5 = Bs[BGS.index(("parca", 5))]
    last_tr = np.flatnonzero(tr)[-1]
    stat = np.repeat(Bp5[:, [last_tr + 1]] / days[last_tr + 1], len(win), axis=1)  # 2020 başı haritası
    stat_tr = Bp5 / days[None, :]  # eğitimde her pencere kendi geçmişiyle
    th_s = np.quantile(stat_tr[:, tr], 1 - ALARM)
    st_te_hits = int((stat[ai[~mtr], wi[~mtr]] >= th_s).sum())
    st_te_frac = float((stat[:, te] >= th_s).mean())
    st_tr_hits = int((stat_tr[ai[mtr], wi[mtr]] >= th_s).sum())

    def desc(i):
        r = R.iloc[i]
        k = combos[int(r.etas)]
        b = betas[int(r.beta)]
        return {"arka_plan": f"{BGS[int(r.arka_plan)][0]} {BGS[int(r.arka_plan)][1]} km", "alpha": k[0], "c": k[1],
                "p": k[2], "d0": k[3], "rho": float(r.rho), "b_sessizlesme": b[0], "b_bdegeri": b[1], "b_yuk": b[2],
                "egitim_tut": int(r.egitim_tut), "sinama_tut": int(r.sinama_tut),
                "sinama_alarm": round(float(r.sinama_alarm), 4),
                "sinama_p": float(binom.sf(int(r.sinama_tut) - 1, n_te, float(r.sinama_alarm)))}

    sonuc = {
        "sahte": args.sahte, "bilesim": len(R), "egitim_deprem": n_tr, "sinama_deprem": n_te,
        "adim_adim_sonraki_tuttu": int(S.tuttu_mu.sum()),
        "en_iyi": desc(best), "ilk10": [desc(int(i)) for i in top],
        "tumunu_tutan_bilesim": int((cum == n_tr).sum()),
        "egitim_en_iyi_oran": float(cum.max() / n_tr),
        "sabit_harita": {"egitim_tut": st_tr_hits, "sinama_tut": st_te_hits, "sinama_alarm": st_te_frac,
                         "sinama_p": float(binom.sf(st_te_hits - 1, n_te, st_te_frac))},
        "sure_s": time.time() - t_all,
    }
    tag = f"sahte{args.sahte}" if args.sahte else "gercek"
    json.dump(sonuc, open(out / f"{tag}.json", "w"), indent=1, ensure_ascii=False)
    S.to_csv(out / f"{tag}_adimlar.csv", index=False)
    if not args.sahte:
        R.to_csv(out / "gercek_tum_bilesimler.csv.gz", index=False)
    print(json.dumps({k: v for k, v in sonuc.items() if k != "ilk10"}, indent=1, ensure_ascii=False))


if __name__ == "__main__":
    main()
