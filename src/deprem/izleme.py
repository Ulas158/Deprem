"""İstanbul fay parçalarında küçük deprem izleme ve kör test.

Ön kayıt: ``docs/onkayit/2026-11-30_istanbul_izleme.md`` (kurallar sonuçlardan önce sabitlendi).

Adımlar:
1. ISC kataloğu (tüm ajanslar) indirilir, yinelenen kayıtlar ayıklanır.
2. Her M≥1,8 olay için KOERI açık istasyonlarından düşey kayıt parçası indirilir.
3. Dalga biçimi benzerliğiyle tekrarlayan depremler bulunur.
4. Her gün için üç gösterge (hız, b-değeri, tekrarlayan deprem) yalnız geçmiş veriyle hesaplanır,
   eşikler 2009–2018'de seçilir, 2019–2026'da hedef depremler üzerinde sınanır.

Hiçbir çıktı deprem tahmini değildir.
"""

from __future__ import annotations

import io
import logging
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats

log = logging.getLogger(__name__)

ISC_URL = "https://isc.ac.uk/fdsnws/event/1/query"
KOERI_DS = "http://eida.koeri.boun.edu.tr/fdsnws/dataselect/1/query"
UA = {"User-Agent": "deprem-research-prototype/0.1"}


@dataclass(frozen=True)
class Kutu:
    ad: str
    min_lat: float
    max_lat: float
    min_lon: float
    max_lon: float

    def icinde(self, df: pd.DataFrame) -> pd.Series:
        return (df.latitude.between(self.min_lat, self.max_lat)
                & df.longitude.between(self.min_lon, self.max_lon))


BOLGE_A = Kutu("A_orta_marmara", 40.70, 41.05, 27.75, 28.80)
BOLGE_B = Kutu("B_adalar_cinarcik", 40.55, 40.95, 28.80, 29.40)
INDIRME = Kutu("indirme", 40.55, 41.05, 27.75, 29.40)

# KOERI EIDA'da 2008'den beri açık, düşey kanalı olan istasyonlar (enlem, boylam)
ISTASYONLAR = {
    "SLVT": (41.2288, 28.2098), "CTKS": (41.2373, 28.5072), "CRLT": (41.129, 27.736),
    "MRMT": (40.609, 27.5832), "BGKT": (41.181, 28.773), "ARMT": (40.5683, 28.866),
    "KAVV": (41.0638, 29.06),
}
# BHZ'den HHZ'ye geçiş (KOERI istasyon kayıtları); CRLT 2024-08-15'te kapandı
KANAL_GECIS = {"SLVT": "2013-11-08T14", "CTKS": "2013-11-08T16", "CRLT": "2013-11-08T16",
               "MRMT": "2013-07-04T08", "BGKT": "2013-11-08T16", "ARMT": "2013-10-10T12",
               "KAVV": "2010-07-05T09"}
KAPANIS = {"CRLT": "2024-08-15"}
TRAIN = (pd.Timestamp("2009-01-01", tz="UTC"), pd.Timestamp("2019-01-01", tz="UTC"))
TEST = (pd.Timestamp("2019-01-01", tz="UTC"), pd.Timestamp("2026-12-01", tz="UTC"))


# ---------------------------------------------------------------- katalog
def katalog_indir(dizin: Path, yillar=range(2008, 2027)) -> None:
    dizin.mkdir(parents=True, exist_ok=True)
    for y in yillar:
        f = dizin / f"isc_ALL_{y}.txt"
        if f.exists() and f.stat().st_size > 200 and y < 2026:
            continue
        p = dict(starttime=f"{y}-01-01", endtime=f"{y + 1}-01-01", format="text",
                 minlatitude=INDIRME.min_lat, maxlatitude=INDIRME.max_lat,
                 minlongitude=INDIRME.min_lon, maxlongitude=INDIRME.max_lon)
        r = requests.get(ISC_URL, params=p, headers=UA, timeout=600)
        r.raise_for_status()
        f.write_text(r.text)


def _saniye(t: pd.Series) -> np.ndarray:
    """Zaman serisini Unix saniyesine çevir (pandas'ın ms/ns birim farkından bağımsız)."""
    return (pd.to_datetime(t, utc=True) - pd.Timestamp("1970-01-01", tz="UTC")).dt.total_seconds().to_numpy()


def _np_zaman(t: pd.Series) -> np.ndarray:
    return pd.to_datetime(t, utc=True, format="ISO8601").dt.tz_convert(None).to_numpy().astype("datetime64[ns]")


def _uzaklik_km(lat1, lon1, lat2, lon2):
    lat1, lon1, lat2, lon2 = map(np.radians, (lat1, lon1, lat2, lon2))
    a = np.sin((lat2 - lat1) / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin((lon2 - lon1) / 2) ** 2
    return 6371.0 * 2 * np.arcsin(np.sqrt(a))


def katalog_oku(dizin: Path) -> pd.DataFrame:
    parcalar = []
    for f in sorted(dizin.glob("isc_ALL_*.txt")):
        t = f.read_text()
        if t.count("\n") < 2:
            continue
        d = pd.read_csv(io.StringIO(t), sep="|")
        d.columns = [c.strip("#").strip() for c in d.columns]
        parcalar.append(d)
    d = pd.concat(parcalar, ignore_index=True)
    d = d[d.Time.notna() & d.Magnitude.notna()]
    if "EventType" in d:
        d = d[d.EventType.fillna("earthquake").str.contains("earthquake")]
    df = pd.DataFrame({
        "evid": d.EventID.astype(str),
        "time": pd.to_datetime(d.Time, utc=True, format="ISO8601"),
        "latitude": d.Latitude.astype(float), "longitude": d.Longitude.astype(float),
        "depth_km": pd.to_numeric(d["Depth/km"], errors="coerce"),
        "mag": d.Magnitude.astype(float), "author": d.Author.astype(str).str.strip(),
    }).sort_values("time").reset_index(drop=True)
    return yinelenen_ayikla(df)


def yinelenen_ayikla(df: pd.DataFrame, dt_s: float = 20.0, dr_km: float = 30.0) -> pd.DataFrame:
    """Farklı ajanslardan 20 s ve 30 km içindeki kayıtlar aynı deprem; KOERI (ISK) tercih edilir.

    Aynı ajansın iki kaydı asla yinelenen sayılmaz (artçı dizilerinde saniyeler arayla gerçek olaylar olur).
    """
    t = _saniye(df.time)
    yazar = df.author.to_numpy()
    oncelik = np.where(df.author.to_numpy() == "ISK", 0, 1)
    sil = np.zeros(len(df), bool)
    for i in range(len(df)):
        if sil[i]:
            continue
        j = i + 1
        while j < len(df) and t[j] - t[i] <= dt_s:
            if not sil[j] and yazar[i] != yazar[j] and _uzaklik_km(df.latitude.iat[i], df.longitude.iat[i],
                                          df.latitude.iat[j], df.longitude.iat[j]) <= dr_km:
                if oncelik[j] < oncelik[i]:
                    sil[i] = True
                    break
                sil[j] = True
            j += 1
    return df[~sil].reset_index(drop=True)


# ---------------------------------------------------------------- dalga biçimi
def _istasyon_satirlari(ev, max_km=120.0, en_fazla=4):
    """O tarihte açık olan en yakın ``en_fazla`` istasyon, doğru kanal ile."""
    adaylar = []
    for sta, (la, lo) in ISTASYONLAR.items():
        r = _uzaklik_km(ev.latitude, ev.longitude, la, lo)
        if r > max_km or (sta in KAPANIS and ev.time >= pd.Timestamp(KAPANIS[sta], tz="UTC")):
            continue
        adaylar.append((r, sta))
    satirlar = []
    f = "%Y-%m-%dT%H:%M:%S"
    for r, sta in sorted(adaylar)[:en_fazla]:
        t0 = ev.time + pd.Timedelta(seconds=r / 6.0 - 5)
        t1 = t0 + pd.Timedelta(seconds=35)
        ch = "BHZ" if ev.time < pd.Timestamp(KANAL_GECIS[sta], tz="UTC") else "HHZ"
        satirlar.append(f"KO {sta} * {ch} {t0.strftime(f)} {t1.strftime(f)}")
    return satirlar


def dalga_indir(kat: pd.DataFrame, dizin: Path, paket: int = 4, is_parcacigi: int = 8) -> None:
    import obspy

    dizin.mkdir(parents=True, exist_ok=True)
    eksik = [ev for ev in kat.itertuples() if not (dizin / f"{ev.evid}.mseed").exists()]
    log.info("%d olay için dalga biçimi indirilecek", len(eksik))

    def isle(grup):
        govde = "\n".join(s for ev in grup for s in _istasyon_satirlari(ev))
        for k in range(4):
            try:
                r = requests.post(KOERI_DS, data=govde, headers=UA, timeout=300)
                break
            except requests.RequestException:
                if k == 3:
                    return
        st = obspy.Stream()
        if r.status_code == 200 and r.content:
            try:
                st = obspy.read(io.BytesIO(r.content))
            except Exception:  # noqa: BLE001
                st = obspy.Stream()
        for ev in grup:
            t0 = obspy.UTCDateTime(ev.time.to_pydatetime())
            parca = st.slice(t0 - 10, t0 + 60).copy()
            yol = dizin / f"{ev.evid}.mseed"
            if len(parca):
                parca.write(str(yol), format="MSEED")
            else:
                yol.write_bytes(b"")  # veri yok: tekrar sorma

    gruplar = [eksik[i:i + paket] for i in range(0, len(eksik), paket)]
    with ThreadPoolExecutor(is_parcacigi) as ex:
        for n, _ in enumerate(ex.map(isle, gruplar)):
            if n % 25 == 0:
                log.info("%d/%d paket", n, len(gruplar))


# ---------------------------------------------------------------- tekrarlayan depremler
def _hazir_iz(tr, ev, sta, fs=50.0):
    """2–8 Hz süzülmüş, P'den −1 s ile +9 s arası, normalize düşey iz."""
    import obspy

    tr = tr.copy()
    tr.detrend("demean")
    tr.taper(0.05)
    tr.filter("bandpass", freqmin=2.0, freqmax=8.0, corners=4, zerophase=True)
    if tr.stats.sampling_rate != fs:
        tr.resample(fs)
    la, lo = ISTASYONLAR[sta]
    r = np.hypot(_uzaklik_km(ev.latitude, ev.longitude, la, lo), ev.depth_km if np.isfinite(ev.depth_km) else 10)
    tp = obspy.UTCDateTime(ev.time.to_pydatetime()) + r / 6.0
    w = tr.slice(tp - 3, tp + 11).data.astype(float)  # ±2 s kayma payı ile
    if len(w) < int(14 * fs) - 2 or not np.any(w):
        return None
    return w[: int(14 * fs) - 2]


def _en_buyuk_cc(a, b, fs=50.0, kayma_s=2.0):
    """b'nin 10 s'lik merkez penceresini a üzerinde ±kayma_s kaydırıp en büyük normalize korelasyon."""
    k = int(kayma_s * fs)
    sab = b[k: k + int(10 * fs)]
    sab = (sab - sab.mean()) / (sab.std() * len(sab) + 1e-20)
    n = len(sab)
    a = a[: 2 * k + n]
    if len(a) < n:
        return 0.0
    ham = np.correlate(a, sab, mode="valid")  # sab sıfır ortalamalı: a'nın ortalaması düşer
    cs, cs2 = np.cumsum(np.r_[0.0, a]), np.cumsum(np.r_[0.0, a * a])
    top, top2 = cs[n:] - cs[:-n], cs2[n:] - cs2[:-n]
    std = np.sqrt(np.maximum(top2 / n - (top / n) ** 2, 0.0))
    return float(np.max(ham / (std + 1e-20)))


def tekrarlayanlar(kat: pd.DataFrame, dalga: Path, min_mag=1.8, r_km=5.0, dmag=0.5,
                   cc2=0.90, cc1=0.95, min_dt_s=3600.0) -> tuple[pd.DataFrame, pd.DataFrame]:
    import obspy

    ev = kat[kat.mag >= min_mag].reset_index(drop=True)
    izler: dict[int, dict[str, np.ndarray]] = {}
    for i, e in enumerate(ev.itertuples()):
        f = dalga / f"{e.evid}.mseed"
        if not f.exists() or f.stat().st_size == 0:
            continue
        try:
            st = obspy.read(str(f))
        except Exception:  # noqa: BLE001
            continue
        d = {}
        for sta in ISTASYONLAR:
            s = st.select(station=sta)
            if not len(s):
                continue
            s.merge(fill_value=0)
            w = _hazir_iz(s[0], e, sta)
            if w is not None:
                d[sta] = w
        if d:
            izler[i] = d
    from scipy.spatial import cKDTree

    xy = np.column_stack([ev.longitude * 111.195 * np.cos(np.radians(40.9)), ev.latitude * 111.195])
    ciftler = cKDTree(xy).query_pairs(r_km, output_type="ndarray")
    t = _saniye(ev.time)
    m = ev.mag.to_numpy()
    sonuc = []
    for i, j in ciftler:
        if abs(m[i] - m[j]) > dmag or abs(t[i] - t[j]) < min_dt_s or i not in izler or j not in izler:
            continue
        ortak = set(izler[i]) & set(izler[j])
        if not ortak:
            continue
        ccs = {s: _en_buyuk_cc(izler[i][s], izler[j][s]) for s in ortak}
        n90 = sum(v >= cc2 for v in ccs.values())
        ok = (n90 >= 2) or (len(ortak) == 1 and max(ccs.values()) >= cc1)
        sonuc.append(dict(i=int(i), j=int(j), n_sta=len(ortak), cc_max=max(ccs.values()),
                          cc_ort=float(np.mean(list(ccs.values()))), n90=n90, tekrar=ok))
    cf = pd.DataFrame(sonuc)
    # aileler: tekrar=True çiftlerin bağlantılı bileşenleri
    ev["aile"] = -1
    if len(cf) and cf.tekrar.any():
        from scipy.sparse import coo_matrix
        from scipy.sparse.csgraph import connected_components

        e = cf[cf.tekrar]
        g = coo_matrix((np.ones(len(e)), (e.i, e.j)), shape=(len(ev), len(ev)))
        _, lab = connected_components(g, directed=False)
        uyeler = np.zeros(len(ev), bool)
        uyeler[e.i] = True
        uyeler[e.j] = True
        ev.loc[uyeler, "aile"] = lab[uyeler]
    ev["dalga_var"] = [i in izler for i in range(len(ev))]
    cf["evid_i"] = ev.evid.to_numpy()[cf.i] if len(cf) else []
    cf["evid_j"] = ev.evid.to_numpy()[cf.j] if len(cf) else []
    return ev, cf


def tekrar_olaylari(ev: pd.DataFrame) -> pd.DataFrame:
    """Her ailenin ilk olayı hariç üyeleri: 'tekrar' olayları."""
    a = ev[ev.aile >= 0].sort_values("time")
    return a[a.duplicated("aile", keep="first")]


# ---------------------------------------------------------------- göstergeler
def mc_max_egrilik(m: np.ndarray, dm: float = 0.1) -> float:
    kutular = np.round(m / dm) * dm
    deg, say = np.unique(kutular, return_counts=True)
    return float(deg[np.argmax(say)]) + 0.2


def gk_artci(df: pd.DataFrame) -> np.ndarray:
    """Gardner–Knopoff (1974) pencereleri: True = daha büyük bir önceki olayın artçısı."""
    t = _saniye(df.time) / 86400.0
    m = df.mag.to_numpy()
    la, lo = df.latitude.to_numpy(), df.longitude.to_numpy()
    artci = np.zeros(len(df), bool)
    sira = np.lexsort((t, -m))  # büyükten küçüğe, eşitlikte önce olan önce (geleceğe bağımsız)
    for i in sira:
        if artci[i]:
            continue
        L = 10 ** (0.1238 * m[i] + 0.983)
        T = 10 ** (0.032 * m[i] + 2.7389) if m[i] >= 6.5 else 10 ** (0.5409 * m[i] - 0.547)
        sec = (t > t[i]) & (t - t[i] <= T) & (m <= m[i])
        idx = np.where(sec)[0]
        if len(idx):
            r = _uzaklik_km(la[i], lo[i], la[idx], lo[idx])
            artci[idx[r <= L]] = True
    return artci


def b_ml(m: np.ndarray, mc: float, dm: float = 0.1) -> float:
    m = m[m >= mc - 1e-9]
    if len(m) < 30:
        return np.nan
    return float(np.log10(np.e) / (m.mean() - (mc - dm / 2)))


def gostergeler(kat_bolge: pd.DataFrame, tekrar: pd.DataFrame, mc: float,
                gunler: pd.DatetimeIndex) -> pd.DataFrame:
    """Her gün t için yalnız t'den (UTC gece yarısı) önceki veri."""
    d = kat_bolge.copy()
    d = d[~gk_artci(d)]
    d = d[d.mag >= mc - 1e-9].sort_values("time")
    tm = _np_zaman(d.time)
    mm = d.mag.to_numpy()
    tr = np.sort(_np_zaman(tekrar.time))
    out = []
    for g in gunler:
        gn = np.datetime64(g.tz_convert(None))
        def say(arr, gun):
            return np.searchsorted(arr, gn) - np.searchsorted(arr, gn - np.timedelta64(gun, "D"))
        n30 = say(tm, 30)
        n3y = say(tm, 3 * 365) - n30  # önceki 3 yıl (son 30 gün hariç)
        i1 = n30 / (n3y / (3 * 365 - 30) * 30) if n3y >= 10 else np.nan
        k = np.searchsorted(tm, gn)
        if k >= 100:
            son = mm[k - 100:k]
            t_ilk = tm[k - 100]
            onc = mm[(tm < t_ilk) & (tm >= t_ilk - np.timedelta64(5 * 365, "D"))]
            i2 = b_ml(son, mc) - b_ml(onc, mc)
        else:
            i2 = np.nan
        r90 = say(tr, 90)
        r5y = say(tr, 5 * 365) - r90
        i3 = r90 / (r5y / (5 * 365 - 90) * 90) if r5y >= 3 else np.nan
        out.append(dict(gun=g, I1=i1, I2=i2, I3=i3, n30=n30, r90=r90))
    return pd.DataFrame(out).set_index("gun")


def esikler(gs: pd.DataFrame, oran: float = 0.05) -> dict:
    tr = gs[(gs.index >= TRAIN[0]) & (gs.index < TRAIN[1])]
    return {"I1": float(np.nanquantile(tr.I1, 1 - oran)) if tr.I1.notna().any() else np.inf,
            "I2": float(np.nanquantile(tr.I2, oran)) if tr.I2.notna().any() else -np.inf,
            "I3": float(np.nanquantile(tr.I3, 1 - oran)) if tr.I3.notna().any() else np.inf}


def alarmlar(gs: pd.DataFrame, e: dict) -> pd.DataFrame:
    a = pd.DataFrame(index=gs.index)
    # Ön kayıt: 'üst %5' = eşikten büyük; I1/I3 için eşit değerler (ör. 0) alarm sayılmaz
    a["I1"] = (gs.I1 > e["I1"]).fillna(False) if np.isfinite(e["I1"]) else False
    a["I2"] = (gs.I2 < e["I2"]).fillna(False) if np.isfinite(e["I2"]) else False
    a["I3"] = (gs.I3 > e["I3"]).fillna(False) if np.isfinite(e["I3"]) else False
    a["birlesik"] = a.I1 | a.I2 | a.I3
    return a


def hedefler(kat_bolge: pd.DataFrame, min_mag: float, bas, son) -> pd.DataFrame:
    d = kat_bolge.sort_values("time").reset_index(drop=True)
    sec = []
    for e in d[(d.mag >= min_mag) & (d.time >= bas) & (d.time < son)].itertuples():
        onc = d[(d.time < e.time) & (d.time >= e.time - pd.Timedelta(days=30)) & (d.mag > e.mag)]
        if len(onc) and (_uzaklik_km(e.latitude, e.longitude, onc.latitude, onc.longitude) <= 30).any():
            continue
        sec.append(e._asdict())
    return pd.DataFrame(sec)


def degerlendir(a: pd.DataFrame, hed: pd.DataFrame, bas, son) -> dict:
    p = a[(a.index >= bas) & (a.index < son)]
    sonuc = {}
    for kol in ["I1", "I2", "I3", "birlesik"]:
        tau = float(p[kol].mean())
        hit = []
        for e in hed.itertuples():
            gun = e.time.normalize()
            hit.append(bool(p[kol].get(gun, False)))
        n, h = len(hit), int(sum(hit))
        kazanc = (h / n) / tau if n and tau > 0 else np.nan
        pdeg = float(stats.binom.sf(h - 1, n, tau)) if n else np.nan
        sonuc[kol] = dict(tau=tau, n=n, h=h, kazanc=kazanc, p=pdeg, yakalanan=hit)
    return sonuc
