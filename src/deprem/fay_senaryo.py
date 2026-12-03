"""Tarihsel Marmara kırılma senaryolarını (PR #27) düzeltilmiş fay hafızası modeline (PR #26) bağlar.

Ön kayıt: ``docs/onkayit_fay_senaryo.md`` (sonuçlardan önce işlendi).

Fay hafızası modeli tarihsel depremlerin kırığını her örnekte, katalogdaki merkez üssünün çevresine
(30 km konum hatasıyla) rastgele yerleştirir. Burada, literatür tablosunda bulunan Marmara depremleri
için bu rastgele yerleştirme yerine ``tarihsel/data/marmara_kirilmalar/kirilma_senaryolari.csv``
senaryoları kullanılır: her örnek (k) bir senaryoyu ağırlığına göre çeker, uzunluğu senaryonun
aralığından tekdüze çeker ve kırığı senaryonun kesimleri içinde rastgele bir yere koyar.

İstanbul açığı (Orta Yükselim, OYK) için iki ayrı ihtimal:
  * ``istanbul_1766``: 1894 depremi OYK'ye uzanmadı (1894 B senaryosunun ağırlığı 0, diğerleri yeniden ölçeklenir).
  * ``istanbul_1894``: 1894 depremi Adalar + Orta Yükselim'i kırdı (yalnız 1894 B; Çağatay ve ark. 2025).
  * ``karma``: tablodaki ağırlıklar olduğu gibi (1894 B %20).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import marmara_kirilmalar as mk

# ------------------------------------------------------------------ dondurulmuş ayarlar (ön kayıt bölüm 2)
ANA_FAY_IDS = ("ME_TRCS996", "ME_TRCS013", "ME_TRCS012")   # GEM: Saros-Ganos-Tekirdağ, Orta Marmara, İzmit
ANA_LON = (26.0, 30.65)
ANA_LAT = (40.25, 41.0)
ANA_V_MIN = 10.0
MARMARA_KUTU = dict(lat=(40.2, 41.2), lon=(26.0, 30.7))
TARIH_TOL = 0.1           # yıl; tarihsel katalogla eşleme
ALETSEL_TOL = 0.02        # yıl; 1912 ve 1999 için
ALETSEL_M_MIN = 7.0
T_BASLA = 1500.0          # fault_memory.T_C; daha eski olaylar modelin dışında (ön kayıt sapma 1)
SENARYO_TURLERI = ("karma", "istanbul_1766", "istanbul_1894")


def ana_fay_parcalari(sec_df: pd.DataFrame) -> pd.Series:
    """Ana Marmara kolundaki model parçaları -> literatür kesim kodu (boylam aralığına göre)."""
    m = (sec_df["fault_id"].isin(ANA_FAY_IDS) & (sec_df["v"] >= ANA_V_MIN)
         & sec_df["mid_lon"].between(*ANA_LON) & sec_df["mid_lat"].between(*ANA_LAT))
    ana = sec_df[m]
    P = mk.load_parcalar()
    P = P[P["tur"] == "dogrultu_atimli"].sort_values("lon0")
    kod = pd.Series(index=ana.index, dtype=object)
    for _, p in P.iterrows():
        kod[ana["mid_lon"].ge(p["lon0"]) & ana["mid_lon"].lt(p["lon1"])] = p["parca"]
    return kod.dropna()


def senaryo_tablosu(tur: str) -> pd.DataFrame:
    s = mk.load_senaryolar().copy()
    if tur == "karma":
        pass
    elif tur in ("istanbul_1766", "istanbul_1894"):
        b = (s["olay_id"] == "1894") & (s["senaryo"] == "B")
        o = (s["olay_id"] == "1894") & ~b
        if tur == "istanbul_1766":
            s.loc[b, "agirlik"] = 0.0
        else:
            s.loc[o, "agirlik"] = 0.0
    else:
        raise ValueError(tur)
    s["agirlik"] = s["agirlik"] / s.groupby("olay_id")["agirlik"].transform("sum")
    return s


def olay_eslestir(ev: pd.DataFrame, senaryolar: pd.DataFrame) -> dict:
    """Senaryo olay_id -> fay hafızası olay tablosundaki indeks. Eşleşmeyen olay hata verir."""
    out = {}
    box = (ev["latitude"].between(*MARMARA_KUTU["lat"]) & ev["longitude"].between(*MARMARA_KUTU["lon"]))
    for oid, g in senaryolar.groupby("olay_id", sort=False):
        t = pd.Timestamp(g["tarih"].iloc[0])
        y = t.year + (t.dayofyear - 0.5) / 365.25
        if y < T_BASLA:                      # model 1500'de başlar (sapma 1)
            continue
        if t.year >= 1900:
            c = ev[box & (ev["src"] == "aletsel") & (ev["year"] - y).abs().le(ALETSEL_TOL)
                   & (ev["mag"] >= ALETSEL_M_MIN)]
        else:
            c = ev[box & (ev["src"] == "tarihsel") & (ev["year"] - y).abs().le(TARIH_TOL)]
        if c.empty:
            raise LookupError(f"{oid}: olay tablosunda eşleşme yok")
        out[oid] = int(c["mag"].idxmax()) if t.year >= 1900 else int((c["year"] - y).abs().idxmin())
    return out


def senaryo_kiriklari(sec_df: pd.DataFrame, senaryolar: pd.DataFrame, K: int, rng) -> tuple[dict, pd.DataFrame]:
    """Her senaryo olayı için K örnekte kırılan parça dizileri ve hangi senaryonun çekildiği."""
    kod = ana_fay_parcalari(sec_df)
    sira = sec_df.loc[kod.index, "mid_lon"].sort_values().index      # batıdan doğuya
    kod = kod[sira]
    ort_boy = float(sec_df.loc[kod.index, "len_km"].mean())
    out, kayit = {}, []
    for oid, g in senaryolar.groupby("olay_id", sort=False):
        if pd.Timestamp(g["tarih"].iloc[0]).year < T_BASLA:
            continue
        g = g[g["agirlik"] > 0]
        secim = rng.choice(len(g), size=K, p=g["agirlik"].to_numpy())
        per = []
        for k in range(K):
            r = g.iloc[secim[k]]
            zincir = kod.index[kod.isin(r["parca_listesi"])].to_numpy()
            if len(zincir) == 0:                     # kesim modelin fay ağında yok (CGN)
                per.append(np.empty(0, int))
                kayit.append((oid, r["senaryo"], 0))
                continue
            L = rng.uniform(r["uzunluk_km_min"], r["uzunluk_km_max"])
            n = int(np.clip(round(L / ort_boy), 1, len(zincir)))
            b = rng.integers(0, len(zincir) - n + 1)
            per.append(np.sort(zincir[b:b + n]).astype(int))
            kayit.append((oid, r["senaryo"], n))
        out[oid] = per
    return out, pd.DataFrame(kayit, columns=["olay_id", "senaryo", "parca_sayisi"])


def bagla(rupt: list, ev: pd.DataFrame, sec_df: pd.DataFrame, tur: str, rng) -> tuple[list, pd.DataFrame, dict]:
    """``fault_memory.sample_ruptures`` çıktısında senaryo olaylarının örneklerini değiştirir."""
    s = senaryo_tablosu(tur)
    es = olay_eslestir(ev, s)
    K = len(rupt[0])
    yeni, kayit = senaryo_kiriklari(sec_df, s, K, rng)
    rupt = list(rupt)
    for oid, i in es.items():
        rupt[i] = yeni[oid]
    return rupt, kayit, es
