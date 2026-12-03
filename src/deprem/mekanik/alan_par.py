"""Fay boyunca değişen parametreler (Ulaş: "her parçanın kendi özellikleri olabilir").

53 pencerenin küçük deprem ayarı (ara_kucuk_{ad}_zh.jsonl; eğitim 1998-2017, sınav verisi girmez) hücrelere
yazılır:
  * pencere değeri = en iyi 5 denemenin ortalaması (pozitif parametrelerde log uzayında);
  * az veri: değer, veri sayısıyla (n_egitim) tüm pencerelerin ortancasına doğru büzülür, w = n / (n + N_BUZ);
  * her kol için pencere merkezleri boyunca doğrusal ara değer, ardından 10 km'lik Gauss yumuşatma
    (pencere sınırında ani sıçrama olmaz); pencere olmayan kol: ortanca.
Ayarlanan düğmeler: dtau0, sigma_h, eta_dyn, kalan, kayma_ref, tM_ref, krip_carpan, sigma_grad, a_rs.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d

PAR = ["dtau0", "sigma_h", "eta_dyn", "kalan", "kayma_ref", "tM_ref", "krip_carpan", "sigma_grad", "a_rs"]
LOG = {"dtau0", "sigma_h", "eta_dyn", "kayma_ref", "tM_ref", "krip_carpan", "sigma_grad"}
N_EN_IYI, N_BUZ, YUMUSAK_KM = 5, 50.0, 10.0
KAYIT = Path("/mnt/project-files/deprem/mekanik_mta")


def pencere_tablosu(kayit: Path = KAYIT) -> pd.DataFrame:
    tan = json.loads((Path(__file__).with_name("pencereler_doseme.json")).read_text())
    sat = []
    for ad, v in tan.items():
        f = kayit / f"ara_kucuk_{ad}_zh.jsonl"
        if not f.exists():
            continue
        rs = []
        for l in f.read_text().splitlines():
            try:
                r = json.loads(l)
            except json.JSONDecodeError:
                continue
            if np.isfinite(r.get("J", -np.inf)) and r.get("J", -1e9) > -1e8 and "th" in r:
                rs.append(r)
        if not rs:
            continue
        rs = sorted(rs, key=lambda r: -r["J"])[:N_EN_IYI]
        d = {"ad": ad, "lon": v["v"][0], "lat": v["v"][1], "boy_km": v["v"][3], "kol": int(v["v"][6]),
             "kesim": v["kesim"], "n_egitim": v["n_egitim"], "J_en_iyi": rs[0]["J"], "n_deneme": len(rs)}
        for p in PAR:
            x = np.array([r["th"].get(p, np.nan) for r in rs], float)
            if p in LOG:
                x = np.maximum(x, 1e-3 * np.nanmax(np.abs(x)) + 1e-12)  # sıfır değer (ör. eta_dyn = 0) log'u bozmasın
            d[p] = float(np.exp(np.nanmean(np.log(x)))) if p in LOG else float(np.nanmean(x))
        sat.append(d)
    t = pd.DataFrame(sat)
    # az veriyle büzülme (log uzayında ortancaya)
    w = t.n_egitim / (t.n_egitim + N_BUZ)
    for p in PAR:
        if p in LOG:
            o = np.median(np.log(t[p]))
            t[p] = np.exp(w * np.log(t[p]) + (1 - w) * o)
        else:
            t[p] = w * t[p] + (1 - w) * np.median(t[p])
    t["agirlik"] = w
    return t


def hucre_parametreleri(c: pd.DataFrame, t: pd.DataFrame | None = None) -> dict[str, np.ndarray]:
    """Hücre başına parametre dizileri (c: ağ hücreleri; kol, lon, lat, x_km)."""
    if t is None:
        t = pencere_tablosu()
    kol = c.kol.to_numpy()
    x = c.x_km.to_numpy()
    out = {p: np.empty(len(c)) for p in PAR}
    for k in np.unique(kol):
        ii = np.flatnonzero(kol == k)
        tk = t[t.kol == k]
        if len(tk) == 0:
            for p in PAR:
                out[p][ii] = np.exp(np.median(np.log(t[p]))) if p in LOG else np.median(t[p])
            continue
        # pencere merkezinin bu ağdaki x'i: aynı koldaki en yakın hücre
        lo, la = c.lon.to_numpy()[ii], c.lat.to_numpy()[ii]
        xm = np.array([x[ii][np.argmin((lo - a) ** 2 + ((la - b) / 1.3) ** 2)] for a, b in zip(tk.lon, tk.lat)])
        o = np.argsort(xm)
        xm = xm[o]
        g = np.arange(x[ii].min() - 1, x[ii].max() + 1.5, 0.5)
        for p in PAR:
            y = tk[p].to_numpy()[o]
            y = np.log(y) if p in LOG else y
            prof = gaussian_filter1d(np.interp(g, xm, y), YUMUSAK_KM / 0.5, mode="nearest")
            v = np.interp(x[ii], g, prof)
            out[p][ii] = np.exp(v) if p in LOG else v
    return out
