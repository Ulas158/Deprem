"""Marmara faylarını küçük parçalara bölerek orta büyüklükte deprem tahmini: ön kayıtlı sınama.

Ön kayıt: docs/onkayit_ince_parca.md. Çıktılar: runs/ince_parca/<etiket>/ (tablolar, json).

    python scripts/ince_parca.py --tgt 4.0 --months 3 --shuffles 200
"""

from __future__ import annotations

import argparse
import itertools
import json
import logging
import time
from pathlib import Path

import numpy as np
import pandas as pd

from deprem import ince_parca as ip
from deprem.faults.gem import load_faults
from deprem.region import Region

ROOT = Path(__file__).resolve().parents[1]
TDFH = Path("/mnt/project-files/TDFH_2026.geojson")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--catalog", type=Path, default=ROOT / "data/processed/turkey_catalog.csv.gz")
    ap.add_argument("--tdfh", type=Path, default=TDFH)
    ap.add_argument("--tgt", type=float, default=4.0)
    ap.add_argument("--months", type=int, default=3)
    ap.add_argument("--shuffles", type=int, default=200)
    ap.add_argument("--test-start", type=int, default=2010)
    ap.add_argument("--test-end", type=int, default=2025)
    ap.add_argument("--dry", action="store_true", help="yalnız yapı ve süre denetimi; puan yazdırmaz")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    tag = f"m{args.tgt:.1f}_{args.months}ay"
    out = ROOT / "runs" / "ince_parca" / tag
    out.mkdir(parents=True, exist_ok=True)

    gem = load_faults(ROOT / "data/raw/gem/gem_active_faults_harmonized.geojson", Region("m", 39.6, 41.7, 25.5, 31.0))
    atoms = ip.load_atoms(args.tdfh, gem)
    ev = ip.load_catalog(args.catalog)
    mc, mc_years = ip.mc_feature(ev)
    logging.info("atom: %d (kutu içi %d); olay: %d; Mc_f = %.1f (%s)", len(atoms), atoms.ic.sum(), len(ev), mc,
                 [round(v, 1) for v in mc_years])
    win = ip.windows("2003-01-01", f"{args.test_end + 1}-01-01", args.months)
    D = ip.build(atoms, ev, win, mc, args.tgt)
    days = ip.win_days(D)
    logging.info("hedef olay: %d fay yakınında / %d kutu içinde; tetikleyici: %d", len(D.tgt_atom),
                 D.extra["n_tgt_all"], len(D.trig))

    # --- tetiklenme çekirdekleri (ızgara) ---
    t = time.time()
    straight = ip.trig_atom_dist(D)
    along = ip.along_fault_dist(D, straight)
    Fs = {d0: ip.kernel_from_dist(straight, d0) for d0 in ip.D0S}
    Fa = {d0: ip.kernel_from_dist(along, d0) for d0 in ip.D0S}
    combos = list(itertools.product(ip.ALPHAS, ip.CS, ip.PS, ip.D0S))
    V = {}
    for a, c, p in itertools.product(ip.ALPHAS, ip.CS, ip.PS):
        V[(a, c, p)] = ip.trig_weights(D, a, c, p)
    T = {(a, c, p, d0): np.asarray((Fs[d0] @ V[(a, c, p)]).todense()) for a, c, p, d0 in combos}
    logging.info("çekirdekler: %.0f s", time.time() - t)

    # --- arka planlar ---
    C = ip.counts_before(D)
    U0 = ip.smooth_background(D) * days[None, :]
    pieces = {L: ip.make_pieces(atoms, D.comp, L) for L in ip.PIECE_LS}
    UP = {L: ip.piece_background(D, pieces[L], C) * days[None, :] for L in ip.PIECE_LS}

    # --- özellikler ---
    t = time.time()
    Z3 = ip.quiescence(D, pieces[10])
    Z4 = ip.bvalue_z(D)
    Z5 = ip.load_deficit(D)
    logging.info("özellikler: %.0f s; H4 tanımlı oran %.2f", time.time() - t, (Z4[D.ins] != 0).mean())

    years = win.yil.to_numpy()
    test_years = list(range(args.test_start, args.test_end + 1))
    test_mask = (years >= args.test_start) & (years <= args.test_end)
    nA, nW = len(atoms), len(win)

    def best_combo(B, wtr):
        best = None
        for k in combos:
            th, ll = ip.fit_model([B, T[k]], D, wtr)
            if best is None or ll > best[2]:
                best = (k, th, ll)
        return best

    models = ["R0"] + [f"P_{L}" for L in ip.PIECE_LS] + ["P_uyarlamali", "H2", "H3", "H4", "H5"]
    LAM = {m: np.zeros((nA, nW)) for m in models}
    chosen = []
    for Y in test_years:
        t = time.time()
        wtr = (years >= 2003) & (years < Y)
        wte = years == Y
        k0, th0, ll0 = best_combo(U0, wtr)
        LAM["R0"][:, wte] = ip.predict([U0, T[k0]], th0)[:, wte]
        trll = {}
        for L in ip.PIECE_LS:
            k, th, ll = best_combo(UP[L], wtr)
            LAM[f"P_{L}"][:, wte] = ip.predict([UP[L], T[k]], th)[:, wte]
            trll[L] = ll
        Lstar = max(trll, key=trll.get)
        LAM["P_uyarlamali"][:, wte] = LAM[f"P_{Lstar}"][:, wte]
        Ta = np.asarray((Fa[k0[3]] @ V[k0[:3]]).todense())
        th2, _ = ip.fit_model([U0, T[k0], Ta], D, wtr)
        LAM["H2"][:, wte] = ip.predict([U0, T[k0], Ta], th2)[:, wte]
        ths = {}
        for name, Z in (("H3", Z3), ("H4", Z4), ("H5", Z5)):
            th, _ = ip.fit_model([U0, T[k0]], D, wtr, Z=[Z])
            LAM[name][:, wte] = ip.predict([U0, T[k0]], th, Z=[Z])[:, wte]
            ths[name] = float(th[-1])
        w2 = float(np.exp(th2[2]) / (np.exp(th2[1]) + np.exp(th2[2])))
        chosen.append({"yil": Y, "R0_alpha": k0[0], "R0_c": k0[1], "R0_p": k0[2], "R0_d0": k0[3],
                       "L_secilen": Lstar, "H2_w": w2, **{f"{k}_beta": v for k, v in ths.items()}})
        logging.info("yıl %d: %.0f s", Y, time.time() - t)
    pd.DataFrame(chosen).to_csv(out / "parametreler.csv", index=False)
    if args.dry:
        logging.info("kuru çalışma bitti")
        return

    S = {m: ip.score_by_year(LAM[m], D, test_mask) for m in models}
    for m in models:
        S[m].to_csv(out / f"puan_{m}.csv", index=False)
    rows = []
    for m in models:
        for ref in ("R0", "P_20"):
            if m == ref:
                continue
            g, lo, hi = ip.bootstrap_gain(S[m], S[ref])
            dz = (S[m].ll_zaman - S[ref].ll_zaman).sum() / S[m].n.sum()
            dy = (S[m].ll_yer - S[ref].ll_yer).sum() / S[m].n.sum()
            rows.append({"model": m, "karsi": ref, "olay": int(S[m].n.sum()), "kazanc": g, "alt99": lo, "ust99": hi,
                         "zaman": dz, "yer": dy, "LL": S[m].ll.sum(), "LL_karsi": S[ref].ll.sum()})
    G = pd.DataFrame(rows)
    G.to_csv(out / "kazanclar.csv", index=False)
    print(G.to_string())

    # --- Poisson (zaman sabit, yer düzgün) ve R0'a göre özet ---
    uni = np.zeros((nA, nW))
    for Y in test_years:
        wtr = (years >= 2003) & (years < Y)
        wte = years == Y
        ntr = wtr[D.tgt_win].sum()
        rate = ntr / days[wtr].sum()
        uni[D.ins][:, :] = 0
        uni[np.ix_(D.ins, np.flatnonzero(wte))] = rate * days[wte][None, :] / len(D.ins)
    S["duzgun"] = ip.score_by_year(uni, D, test_mask)
    S["duzgun"].to_csv(out / "puan_duzgun.csv", index=False)

    # --- karıştırma testleri (H2-H5) ---
    rng = np.random.default_rng(12345)
    par = pd.DataFrame(chosen).set_index("yil")
    p10 = pieces[10]
    npc = p10.max() + 1
    null = {k: [] for k in ("H2", "H3", "H4", "H5")}
    obs = {k: G[(G.model == k) & (G.karsi == "R0")].kazanc.iloc[0] for k in null}
    t = time.time()
    for s in range(args.shuffles):
        perm_piece = rng.permutation(npc)
        # parça blokları korunarak atom eşlemesi: her atom, karıştırılmış parçanın rastgele bir atomuna
        members = [np.flatnonzero(p10 == q) for q in range(npc)]
        amap = np.array([rng.choice(members[perm_piece[p10[a]]]) for a in range(nA)])
        Lsh = {k: np.zeros((nA, nW)) for k in null}
        along_sh = ip.shuffle_stretch(straight, along, rng)
        for Y in test_years:
            wtr = (years >= 2003) & (years < Y)
            wte = years == Y
            k0 = (par.loc[Y, "R0_alpha"], par.loc[Y, "R0_c"], par.loc[Y, "R0_p"], par.loc[Y, "R0_d0"])
            Ta = np.asarray((ip.kernel_from_dist(along_sh, k0[3]) @ V[k0[:3]]).todense())
            th2, _ = ip.fit_model([U0, T[k0], Ta], D, wtr)
            Lsh["H2"][:, wte] = ip.predict([U0, T[k0], Ta], th2)[:, wte]
            for name, Z in (("H3", Z3), ("H4", Z4), ("H5", Z5)):
                Zs = Z[amap]
                th, _ = ip.fit_model([U0, T[k0]], D, wtr, Z=[Zs])
                Lsh[name][:, wte] = ip.predict([U0, T[k0]], th, Z=[Zs])[:, wte]
        for k in null:
            sk = ip.score_by_year(Lsh[k], D, test_mask)
            null[k].append((sk.ll.sum() - S["R0"].ll.sum()) / sk.n.sum())
        if s % 20 == 0:
            logging.info("karıştırma %d/%d (%.0f s)", s, args.shuffles, time.time() - t)
    sh = {k: {"gozlenen": float(obs[k]), "p": float((1 + np.sum(np.array(v) >= obs[k])) / (1 + len(v))),
              "null_ort": float(np.mean(v)), "null_95": float(np.quantile(v, 0.95))} for k, v in null.items()}
    json.dump(sh, open(out / "karistirma.json", "w"), indent=1)
    pd.DataFrame(null).to_csv(out / "karistirma_dagilim.csv", index=False)
    print(json.dumps(sh, indent=1))

    # --- M≥5 olayların sıralaması (betimsel) ---
    rk = []
    big = np.flatnonzero(D.tgt_mag_arr >= 5.0)
    for i in big:
        a, w = D.tgt_atom[i], D.tgt_win[i]
        if not test_mask[w]:
            continue
        r = {"tarih": str(pd.Timestamp(D.extra["tgt_times"][i]).date()), "M": float(D.tgt_mag_arr[i]),
             "lat": float(atoms.lat[a]), "lon": float(atoms.lon[a])}
        for m in ["R0", "P_1", "P_5", "P_20", "H3", "H4", "H5"]:
            v = LAM[m][D.ins, w]
            r[m] = float((v < LAM[m][a, w]).mean())
        rk.append(r)
    pd.DataFrame(rk).to_csv(out / "buyuk_siralama.csv", index=False)
    print(pd.DataFrame(rk).to_string())
    np.savez_compressed(out / "lambda.npz", **{m: LAM[m][D.ins].astype(np.float32) for m in models},
                        ins=D.ins, tgt_atom=D.tgt_atom, tgt_win=D.tgt_win)
    atoms.assign(**{f"parca_{L}": pieces[L] for L in ip.PIECE_LS}).to_csv(out / "atomlar.csv", index=False)
    json.dump({"mc_f": mc, "mc_yillar": mc_years, "hedef_fay": int(len(D.tgt_atom)),
               "hedef_kutu": D.extra["n_tgt_all"], "tetikleyici": int(len(D.trig))},
              open(out / "veri.json", "w"), indent=1)


if __name__ == "__main__":
    main()
