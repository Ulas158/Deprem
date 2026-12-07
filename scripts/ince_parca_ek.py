"""Ön kayıt dışı (sonradan) sağlamlık denetimleri: R0'ın arka planı mı zayıf, yoksa küçük parça mı iyi?

- R0_taban: R0 düzleştirilmiş arka plan + parça modelleriyle aynı düzgün taban (0,5 olay eşdeğeri).
- R0_h2 / R0_h10: Gauss genişliği 2 km ve 10 km (tabanlı).
- duzgun: fay boyunca düzgün, yalnız geçmiş ortalama hız (Poisson).
Karar vermez; yalnız yorum içindir.
"""
import itertools, sys
from pathlib import Path
import numpy as np, pandas as pd
from deprem import ince_parca as ip
from deprem.faults.gem import load_faults
from deprem.region import Region

ROOT = Path(__file__).resolve().parents[1]
tgt = float(sys.argv[1]) if len(sys.argv) > 1 else 4.0
out = ROOT / "runs" / "ince_parca" / f"m{tgt:.1f}_3ay"
gem = load_faults(ROOT / "data/raw/gem/gem_active_faults_harmonized.geojson", Region("m", 39.6, 41.7, 25.5, 31.0))
atoms = ip.load_atoms(Path("/mnt/project-files/TDFH_2026.geojson"), gem)
ev = ip.load_catalog(ROOT / "data/processed/turkey_catalog.csv.gz")
mc, _ = ip.mc_feature(ev)
win = ip.windows("2003-01-01", "2026-01-01", 3)
D = ip.build(atoms, ev, win, mc, tgt)
days = ip.win_days(D)
straight = ip.trig_atom_dist(D)
combos = list(itertools.product(ip.ALPHAS, ip.CS, ip.PS, ip.D0S))
V = {k: ip.trig_weights(D, *k) for k in itertools.product(ip.ALPHAS, ip.CS, ip.PS)}
Fs = {d0: ip.kernel_from_dist(straight, d0) for d0 in ip.D0S}
T = {k: np.asarray((Fs[k[3]] @ V[k[:3]]).todense()) for k in combos}
C = ip.counts_before(D)


def with_floor(U):
    # U: kutu içinde 1'e normalize; parça modelleriyle aynı taban: N olaya 0,5 olay düzgün ekle
    N = C[D.ins].sum(0)
    u = np.zeros_like(U)
    u[D.ins] = 1.0 / len(D.ins)
    W = (U * N[None, :] + 0.5 * u * np.maximum(N, 1)[None, :]) / (N + 0.5 * np.maximum(N, 1))[None, :]
    return W


bgs = {"R0_taban": with_floor(ip.smooth_background(D, 5.0)), "R0_h2": with_floor(ip.smooth_background(D, 2.0)),
       "R0_h10": with_floor(ip.smooth_background(D, 10.0))}
years = win.yil.to_numpy()
test = (years >= 2010) & (years <= 2025)
nA, nW = len(atoms), len(win)
LAM = {k: np.zeros((nA, nW)) for k in list(bgs) + ["duzgun", "duzgun_ETAS"]}
uni = np.zeros((nA, nW)); uni[D.ins] = 1.0 / len(D.ins)
for Y in range(2010, 2026):
    wtr = (years >= 2003) & (years < Y); wte = years == Y
    for name, U in bgs.items():
        B = U * days[None, :]
        best = max(((k,) + ip.fit_model([B, T[k]], D, wtr) for k in combos), key=lambda r: r[2])
        LAM[name][:, wte] = ip.predict([B, T[best[0]]], best[1])[:, wte]
    rate = wtr[D.tgt_win].sum() / days[wtr].sum()
    LAM["duzgun"][:, wte] = (uni * rate * days[None, :])[:, wte]
    B = uni * days[None, :]
    best = max(((k,) + ip.fit_model([B, T[k]], D, wtr) for k in combos), key=lambda r: r[2])
    LAM["duzgun_ETAS"][:, wte] = ip.predict([B, T[best[0]]], best[1])[:, wte]
S = {k: ip.score_by_year(v, D, test) for k, v in LAM.items()}
for m in ("R0", "P_1", "P_2", "P_5", "P_10", "P_20", "P_uyarlamali", "H4"):
    S[m] = pd.read_csv(out / f"puan_{m}.csv")
rows = []
for a, b in [("P_5", "R0_taban"), ("P_5", "R0_h2"), ("P_2", "R0_h2"), ("P_uyarlamali", "R0_taban"),
             ("R0_taban", "R0"), ("R0_h2", "R0_taban"), ("R0_h10", "R0_taban"),
             ("R0", "duzgun"), ("P_5", "duzgun"), ("P_20", "duzgun"), ("R0_taban", "duzgun"),
             ("duzgun_ETAS", "duzgun"), ("P_5", "duzgun_ETAS"), ("H4", "duzgun")]:
    g, lo, hi = ip.bootstrap_gain(S[a], S[b], q=(0.025, 0.975))
    rows.append({"model": a, "karsi": b, "kazanc": g, "alt95": lo, "ust95": hi,
                 "zaman": (S[a].ll_zaman - S[b].ll_zaman).sum() / S[a].n.sum(),
                 "yer": (S[a].ll_yer - S[b].ll_yer).sum() / S[a].n.sum()})
R = pd.DataFrame(rows)
R.to_csv(out / "ek_denetim.csv", index=False)
print(R.to_string())
