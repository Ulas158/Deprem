"""İterasyon turu: 5 km fay parçası × 1 ay paneli, özellikler ve alarm puanı.

Ön kayıt: docs/onkayit_iterasyon.md. Bütün özellikler yalnız ay başından önceki veriden hesaplanır.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import binom

from . import ince_parca as ip
from .catalog.clean import decluster_gardner_knopoff
from .faults.gem import load_faults
from .region import Region

ROOT = Path(__file__).resolve().parents[2]
TDFH = Path("/mnt/project-files/TDFH_2026.geojson")
ALARM = 0.05
PIECE_KM = 5
NB_KM = 20.0
SCALES = (7, 30, 90, 365)


def build_panel(region: Region, start="2003-01-01", end="2026-01-01", mc: float | None = None,
                freq: str | None = None, scales=SCALES, fault_path: Path = TDFH,
                catalog_path: Path | None = None, atoms: pd.DataFrame | None = None,
                tgt_mag: float = 4.0) -> tuple[pd.DataFrame, dict]:
    pad = Region("p", region.min_lat - 0.4, region.max_lat + 0.4, region.min_lon - 0.5, region.max_lon + 0.5)
    if atoms is None:
        gem = load_faults(ROOT / "data/raw/gem/gem_active_faults_harmonized.geojson", pad)
        atoms = ip.load_atoms(fault_path, gem, region=region)
    ev = ip.load_catalog(catalog_path or ROOT / "data/processed/turkey_catalog.csv.gz", region=region)
    if mc is None:
        mc, _ = _mc(ev)
    if mc == "goreli":
        from .stats.gr import mc_maxc
        vals = [mc_maxc(ev.m[ev.ic & (ev.time.dt.year == y)].to_numpy()) for y in range(2005, 2010)]
        mc = float(np.nanmax(vals))
        tgt_mag = round(mc + 0.9, 2)
    win = ip.windows(start, end, 1, freq=freq)
    # ana şok ayıklama (bütün olaylar üzerinde, büyüklük = m)
    tmp = ev.rename(columns={"m": "mag"})
    ev["ana"] = decluster_gardner_knopoff(tmp).to_numpy()
    D = ip.build(atoms, ev, win, mc, tgt_mag)
    _, comp = D.G, D.comp
    pieces = ip.make_pieces(atoms, comp, PIECE_KM)
    npc = pieces.max() + 1
    ins_p = np.zeros(npc, bool)
    np.logical_or.at(ins_p, pieces[D.ins], True)
    pc_xy = np.array([atoms.loc[pieces == q, ["x", "y"]].mean().to_numpy() for q in range(npc)])
    plen = np.bincount(pieces, minlength=npc).astype(float)

    # hedefler: kutu içi M≥4 (tüm ve ana şok), en yakın kutu-içi atom ≤ 10 km
    tree_in = cKDTree(atoms.loc[D.ins, ["x", "y"]].to_numpy())
    tg = ev[ev.ic & (ev.m >= tgt_mag)]
    d, j = tree_in.query(tg[["x", "y"]].to_numpy())
    tg = tg[d <= ip.TARGET_DIST_KM].copy()
    tg["parca"] = pieces[D.ins[j[d <= ip.TARGET_DIST_KM]]]
    tg["pencere"] = np.searchsorted(win.t1.to_numpy(), tg.t.to_numpy(), side="right")
    tg = tg[(tg.pencere < len(win)) & (tg.t >= win.t0.iloc[0])]

    nW = len(win)
    Y_all = np.zeros((npc, nW))
    Y_ana = np.zeros((npc, nW))
    np.add.at(Y_all, (tg.parca.to_numpy(), tg.pencere.to_numpy()), 1)
    a = tg[tg.ana]
    np.add.at(Y_ana, (a.parca.to_numpy(), a.pencere.to_numpy()), 1)

    # küçük deprem özellikleri
    tr = D.trig  # M≥Mc
    tj = tr.t.to_numpy()
    mj = tr.m.to_numpy()
    t0s = D.win.t0.to_numpy()
    first_t = tj.min() if len(tj) else 0.0
    feats = {}
    own = np.where(D.feat_atom >= 0, pieces[np.maximum(D.feat_atom, 0)], -1)
    ptree = cKDTree(pc_xy)
    nb_lists = ptree.query_ball_point(tr[["x", "y"]].to_numpy(), NB_KM)
    # parça başına olay indisleri (kendi ve komşuluk)
    own_idx = [[] for _ in range(npc)]
    nb_idx = [[] for _ in range(npc)]
    for k, q in enumerate(own):
        if q >= 0:
            own_idx[q].append(k)
    for k, lst in enumerate(nb_lists):
        for q in lst:
            nb_idx[q].append(k)
    # büyük olaylar (M≥4) komşuluk: son M≥4 zamanı, son 30 günün en büyüğü
    for name, idxs in (("kendi", own_idx), ("komsu", nb_idx)):
        cum_all = np.zeros((npc, nW))
        rec = {s: np.zeros((npc, nW)) for s in scales}
        last4 = np.full((npc, nW), 3650.0)
        maxm30 = np.zeros((npc, nW))
        for q in range(npc):
            ii = np.array(idxs[q], int)
            if ii.size == 0:
                continue
            tt = tj[ii]
            o = np.argsort(tt)
            tt = tt[o]
            mm = mj[ii][o]
            hi = np.searchsorted(tt, t0s)
            cum_all[q] = hi
            for s in scales:
                rec[s][q] = hi - np.searchsorted(tt, t0s - s)
            big = tt[mm >= tgt_mag]
            if big.size:
                kb = np.searchsorted(big, t0s) - 1
                ok = kb >= 0
                last4[q, ok] = np.minimum(t0s[ok] - big[kb[ok]], 3650.0)
            lo30 = np.searchsorted(tt, t0s - 30)
            for w in np.flatnonzero(hi > lo30):
                maxm30[q, w] = mm[lo30[w]:hi[w]].max()
        span = np.maximum(t0s - first_t, 365.0)[None, :]
        longrate = cum_all / span  # olay/gün
        feats[f"{name}_uzun"] = np.log((cum_all + 0.5) / span * 365.25)
        for s in scales:
            feats[f"{name}_son{s}"] = np.log1p(rec[s])
            feats[f"{name}_oran{s}"] = np.log((rec[s] + 0.5) / (longrate * s + 0.5))
        feats[f"{name}_sonM4_gun"] = np.log1p(last4)
        feats[f"{name}_maxM30"] = maxm30

    # ETAS yoğunluğu (sabit biçim), parçaya toplanmış
    straight = ip.trig_atom_dist(D)
    F = ip.kernel_from_dist(straight, 3.0)
    V = ip.trig_weights(D, 1.2, 0.01, 1.15)
    T = np.asarray((F @ V).todense())
    Tp = np.zeros((npc, nW))
    for w in range(nW):
        Tp[:, w] = np.bincount(pieces, weights=T[:, w], minlength=npc)
    feats["etas"] = np.log(Tp + 1e-6)
    Z4 = ip.bvalue_z(D)
    Z5 = ip.load_deficit(D)
    for nm, Z in (("bdeger", Z4), ("yuk", Z5)):
        P = np.zeros((npc, nW))
        for w in range(nW):
            P[:, w] = np.bincount(pieces, weights=Z[:, w], minlength=npc) / plen
        feats[nm] = P
    feats["uzunluk"] = np.repeat(np.log(plen)[:, None], nW, 1)

    q_idx, w_idx = np.meshgrid(np.arange(npc), np.arange(nW), indexing="ij")
    panel = pd.DataFrame({"parca": q_idx.ravel(), "pencere": w_idx.ravel(),
                          "yil": np.repeat(win.yil.to_numpy()[None, :], npc, 0).ravel(),
                          "y_ana": Y_ana.ravel(), "y_tum": Y_all.ravel()})
    for k, v in feats.items():
        panel[k] = v.ravel()
    panel["lat"] = (pc_xy[:, 1] / ip.KM_LAT + ip.LAT0)[panel.parca.to_numpy()]
    panel["lon"] = (pc_xy[:, 0] / ip.KM_LON + ip.LON0)[panel.parca.to_numpy()]
    panel = panel[ins_p[panel.parca.to_numpy()]].reset_index(drop=True)
    meta = {"mc": mc, "hedef_M": tgt_mag, "parca": int(ins_p.sum()), "ana_sok": int(a.shape[0]), "tum_M4": int(tg.shape[0]),
            "atom": int(len(D.ins))}
    return panel, meta


def _mc(ev):
    from .stats.gr import mc_maxc
    vals = [mc_maxc(ev.m[ev.ic & (ev.time.dt.year == y)].to_numpy()) for y in range(2003, 2010)]
    return float(np.nanmax(vals)), vals


FEATURES_STATIC = ["kendi_uzun", "komsu_uzun", "uzunluk"]


def threshold(score_train: np.ndarray, frac: float = ALARM) -> float:  # noqa
    return float(np.quantile(score_train, 1 - frac))


def evaluate(score: np.ndarray, static: np.ndarray, y: np.ndarray, th: float, th_s: float) -> dict:
    """y: hedef sayısı (parça-ay). Tutturma, alarm payı, McNemar (tek yönlü), binom."""
    alarm = score >= th
    alarm_s = static >= th_s
    n = y.sum()
    hit = (y * alarm).sum()
    hit_s = (y * alarm_s).sum()
    b = (y * (alarm & ~alarm_s)).sum()  # model tuttu, sabit kaçırdı
    c = (y * (~alarm & alarm_s)).sum()
    p_mc = float(binom.sf(b - 1, b + c, 0.5)) if b + c > 0 else 1.0
    frac = alarm.mean()
    return {"olay": int(n), "tut": int(hit), "sabit_tut": int(hit_s), "alarm": float(frac),
            "sabit_alarm": float(alarm_s.mean()), "yalniz_model": int(b), "yalniz_sabit": int(c),
            "p_mcnemar": p_mc, "p_binom": float(binom.sf(hit - 1, n, frac)) if n else 1.0}
