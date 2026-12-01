"""İkinci tur: sürekli kayıtlarda yapay zekâ (PhaseNet) ile çok küçük deprem tespiti.

Ön kayıt: ``docs/onkayit/2026-11-30_istanbul_izleme_ml.md``.

Her istasyon-gün için KOERI'den sürekli kayıt saat saat indirilir, PhaseNet (SeisBench,
``original`` ağırlıklar) P/S varışlarını işaretler, ham veri silinir, yalnız varışlar saklanır.
Varışlar basit bir ızgara aramasıyla depremlere dönüştürülür ve kabaca konumlanır.
Büyüklük, katalogla eşleşen olaylardan kalibre edilen genlik bağıntısıyla tahmin edilir.
"""

from __future__ import annotations

import logging
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

KOERI = "http://eida.koeri.boun.edu.tr"
ISTASYONLAR = {"SLVT": (41.2288, 28.2098), "CTKS": (41.2373, 28.5072), "BGKT": (41.181, 28.773)}
VP, VS, DERINLIK = 6.0, 6.0 / 1.73, 12.0
IZGARA = dict(lat=(40.55, 41.25, 0.01), lon=(27.6, 29.3, 0.01))


def _saat_indir(sta, t0):
    """Bir saatlik HH? kaydı. Veri yoksa boş akış, kalıcı hata olursa None."""
    import io
    import time

    import obspy
    import requests

    url = f"{KOERI}/fdsnws/dataselect/1/query"
    p = dict(net="KO", sta=sta, cha="HH?", start=str(t0)[:19], end=str(t0 + 3630)[:19])
    for k in range(6):
        try:
            r = requests.get(url, params=p, timeout=240)
            if r.status_code == 204 or (r.status_code == 200 and not r.content):
                return obspy.Stream()
            if r.status_code == 200:
                return obspy.read(io.BytesIO(r.content))
        except Exception:  # noqa: BLE001
            pass
        time.sleep(5 * 2 ** k)
    return None


def gun_isle(sta: str, gun: pd.Timestamp, model, cikti: Path, is_parcacigi: int = 12) -> Path | None:
    """Bir istasyon-gününün varışlarını (P/S, olasılık, zaman) ve genliklerini csv'ye yaz."""
    import obspy

    hedef = cikti / sta / f"{gun:%Y-%m-%d}.csv"
    if hedef.exists():
        return hedef
    t0 = obspy.UTCDateTime(gun.to_pydatetime())
    with ThreadPoolExecutor(is_parcacigi) as ex:
        parcalar = list(ex.map(lambda h: _saat_indir(sta, t0 + 3600 * h), range(24)))
    if any(p is None for p in parcalar):
        log.warning("%s %s eksik indirme, atlanıyor", sta, gun.date())
        return None
    st = obspy.Stream()
    for p in parcalar:
        st += p
    satir = []
    if len(st):
        st.merge(fill_value=0)
        st.trim(t0, t0 + 86400)
        sonuc = model.classify(st, P_threshold=0.3, S_threshold=0.3, batch_size=256)
        z = st.select(channel="HHZ")
        if len(z):
            zv = z[0].copy()
            zv.detrend("demean")
            zv.filter("bandpass", freqmin=2.0, freqmax=15.0, zerophase=True)
            veri, fs, zbas = zv.data, zv.stats.sampling_rate, zv.stats.starttime
        parcalar_z, parca_t = [], []
        if len(z):
            z8 = z[0].copy()
            z8.detrend("demean")
            z8.filter("bandpass", freqmin=2.0, freqmax=8.0, zerophase=True)
            z8.decimate(2, no_filter=True)  # 50 Hz
        for p in sonuc.picks:
            if len(z) and p.phase == "P":
                i0 = int((p.peak_time - z8.stats.starttime - 3.0) * 50)
                w = z8.data[i0: i0 + 700] if i0 >= 0 else []
                if len(w) == 700:
                    parcalar_z.append(w.astype(np.float32))
                    parca_t.append(str(p.peak_time))
            amp = np.nan
            if len(z) and p.phase == "S":
                i0 = int((p.peak_time - zbas - 0.5) * fs)
                pen = veri[max(i0, 0): max(i0, 0) + int(3 * fs)]
                amp = float(np.max(np.abs(pen))) if len(pen) else np.nan
            satir.append(dict(sta=sta, faz=p.phase, zaman=str(p.peak_time), olas=float(p.peak_value), genlik=amp))
    hedef.parent.mkdir(parents=True, exist_ok=True)
    if len(st) and parca_t:
        np.savez_compressed(hedef.with_suffix(".npz"), t=np.array(parca_t), z=np.stack(parcalar_z))
    pd.DataFrame(satir, columns=["sta", "faz", "zaman", "olas", "genlik"]).to_csv(hedef, index=False)
    return hedef


def _mesafe_tablosu():
    la = np.arange(*IZGARA["lat"])
    lo = np.arange(*IZGARA["lon"])
    LA, LO = np.meshgrid(la, lo, indexing="ij")
    r = {}
    for s, (sla, slo) in ISTASYONLAR.items():
        dx = (LO - slo) * 111.195 * np.cos(np.radians(41.0))
        dy = (LA - sla) * 111.195
        r[s] = np.sqrt(dx ** 2 + dy ** 2 + DERINLIK ** 2)
    return LA, LO, r


def iliskilendir(picks: pd.DataFrame, en_az_sta: int = 2, en_az_faz: int = 4, rms_max: float = 0.5,
                 pencere_s: float = 25.0) -> pd.DataFrame:
    """P varışlarını tohum alıp pencere içindeki varışlarla ızgarada konum arar."""
    LA, LO, R = _mesafe_tablosu()
    picks = picks.sort_values("t").reset_index(drop=True)
    t = picks.t.to_numpy()
    kullanildi = np.zeros(len(picks), bool)
    olaylar = []
    for i in np.where(picks.faz.to_numpy() == "P")[0]:
        if kullanildi[i]:
            continue
        j = np.searchsorted(t, t[i] - 10.0)
        k = np.searchsorted(t, t[i] + pencere_s)
        aday = picks.iloc[j:k]
        aday = aday[~kullanildi[j:k]]
        # her istasyon-faz için en olası varış
        aday = aday.sort_values("olas", ascending=False).drop_duplicates(["sta", "faz"])
        if aday.sta.nunique() < en_az_sta or len(aday) < en_az_faz:
            continue
        # ızgara: her nokta için origin = ortalama(t - tt); rms
        tts = []
        for r in aday.itertuples():
            v = VP if r.faz == "P" else VS
            tts.append(r.t - R[r.sta] / v)
        tts = np.stack(tts)
        t0 = tts.mean(0)
        rms = np.sqrt(((tts - t0) ** 2).mean(0))
        ib = np.unravel_index(np.argmin(rms), rms.shape)
        if rms[ib] > rms_max:
            continue
        olaylar.append(dict(t0=float(t0[ib]), lat=float(LA[ib]), lon=float(LO[ib]), rms=float(rms[ib]),
                            n_faz=len(aday), n_sta=aday.sta.nunique(),
                            genlik=aday[aday.faz == "S"].set_index("sta").genlik.to_dict(),
                            p_zaman=aday[aday.faz == "P"].set_index("sta").zaman.to_dict()))
        kullanildi[aday.index.to_numpy()] = True
    df = pd.DataFrame(olaylar)
    if len(df):
        df["time"] = pd.to_datetime(df.t0, unit="s", utc=True)
    return df


def varis_oku(dizin: Path, gunler) -> pd.DataFrame:
    parca = []
    for g in gunler:
        for s in ISTASYONLAR:
            f = dizin / s / f"{g:%Y-%m-%d}.csv"
            if f.exists() and f.stat().st_size > 30:
                parca.append(pd.read_csv(f))
    if not parca:
        return pd.DataFrame(columns=["sta", "faz", "zaman", "olas", "genlik", "t"])
    d = pd.concat(parca, ignore_index=True)
    d["t"] = (pd.to_datetime(d.zaman, utc=True, format="ISO8601") - pd.Timestamp("1970-01-01", tz="UTC")).dt.total_seconds()
    return d


def log_genlik(olay: pd.DataFrame) -> np.ndarray:
    """Her olay için mesafe düzeltmeli ortalama log10 S genliği (büyüklük için ham ölçü)."""
    out = []
    for r in olay.itertuples():
        v = []
        for s, a in (r.genlik or {}).items():
            if a and np.isfinite(a) and a > 0:
                sla, slo = ISTASYONLAR[s]
                d = np.hypot((r.lon - slo) * 111.195 * np.cos(np.radians(41)), (r.lat - sla) * 111.195)
                v.append(np.log10(a) + 1.11 * np.log10(np.hypot(d, DERINLIK)) + 0.00189 * d)  # Hutton-Boore biçimi
        out.append(np.mean(v) if v else np.nan)
    return np.array(out)


# ---------------------------------------------------------------- pencere analizi
def parca_oku(dizin: Path, gunler) -> dict:
    """{(istasyon, P zamanı metni): 700 örneklik 50 Hz iz}"""
    out = {}
    for g in gunler:
        for s in ISTASYONLAR:
            f = dizin / s / f"{g:%Y-%m-%d}.npz"
            if f.exists():
                d = np.load(f)
                for t, z in zip(d["t"], d["z"]):
                    out[(s, str(t))] = z
    return out


def _dilim_isle(arg):
    dizin, gunler, i, onbellek = arg
    f = onbellek / f"{gunler[i].date()}.pkl" if onbellek else None
    if f is not None and f.exists():
        return pd.read_pickle(f)
    dilim = gunler[max(i - 1, 0): i + 10]
    v = varis_oku(dizin, dilim)
    e = iliskilendir(v) if len(v) else pd.DataFrame()
    if len(e):
        lo, hi = gunler[i], gunler[i] + pd.Timedelta(days=10)
        e = e[(e.time >= lo) & (e.time < hi)]
    if f is not None:
        e.to_pickle(f)
    return e


def katalog_olustur(dizin: Path, bas: str, son: str, onbellek: Path | None = None,
                    surec: int = 1) -> pd.DataFrame:
    """10 günlük dilimler + 1 gün örtüşme. Dilim sonuçları isteğe bağlı olarak önbelleğe yazılır."""
    gunler = pd.date_range(bas, son, freq="D", tz="UTC")
    if onbellek is not None:
        onbellek.mkdir(parents=True, exist_ok=True)
    isler = [(dizin, gunler, i, onbellek) for i in range(0, len(gunler), 10)]
    if surec > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(surec) as ex:
            parcalar = list(ex.map(_dilim_isle, isler))
    else:
        parcalar = [_dilim_isle(a) for a in isler]
    parcalar = [p for p in parcalar if len(p)]
    ev = pd.concat(parcalar, ignore_index=True).sort_values("time").reset_index(drop=True)
    ev["lg"] = log_genlik(ev)
    return ev


def buyukluk_kalibre(ev: pd.DataFrame, kat: pd.DataFrame) -> tuple[float, int]:
    from .izleme import _uzaklik_km

    fark = []
    t = ev.time
    for r in kat[(kat.time >= t.min()) & (kat.time <= t.max())].itertuples():
        dt = (t - r.time).dt.total_seconds().abs()
        j = dt.idxmin()
        if dt[j] < 3 and np.isfinite(ev.lg[j]) and _uzaklik_km(r.latitude, r.longitude, ev.lat[j], ev.lon[j]) < 30:
            fark.append(r.mag - ev.lg[j])
    return float(np.median(fark)), len(fark)


def tekrarlayan_ml(ev: pd.DataFrame, parcalar: dict, r_km=5.0, dmag=0.5, cc2=0.90, cc1=0.95,
                   min_dt_s=3600.0) -> pd.DataFrame:
    from scipy.spatial import cKDTree
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    from .izleme import _en_buyuk_cc

    iz = []
    for r in ev.itertuples():
        d = {}
        for s, tp in (r.p_zaman or {}).items():
            w = parcalar.get((s, str(tp)))
            if w is not None:
                d[s] = w
        iz.append(d)
    xy = np.column_stack([ev.lon * 111.195 * np.cos(np.radians(41)), ev.lat * 111.195])
    ciftler = cKDTree(xy).query_pairs(r_km, output_type="ndarray")
    t, m = ev.t0.to_numpy(), ev.mag.to_numpy()
    ok = []
    for i, j in ciftler:
        if abs(m[i] - m[j]) > dmag or abs(t[i] - t[j]) < min_dt_s:
            continue
        ortak = set(iz[i]) & set(iz[j])
        if not ortak:
            continue
        ccs = [_en_buyuk_cc(iz[i][s], iz[j][s]) for s in ortak]
        if sum(c >= cc2 for c in ccs) >= 2 or (len(ortak) == 1 and max(ccs) >= cc1):
            ok.append((i, j))
    ev = ev.copy()
    ev["aile"] = -1
    if ok:
        a = np.array(ok)
        g = coo_matrix((np.ones(len(a)), (a[:, 0], a[:, 1])), shape=(len(ev), len(ev)))
        _, lab = connected_components(g, directed=False)
        uye = np.zeros(len(ev), bool)
        uye[a.ravel()] = True
        ev.loc[uye, "aile"] = lab[uye]
    return ev


def gostergeler_ml(ev: pd.DataFrame, mc: float, gunler: pd.DatetimeIndex) -> pd.DataFrame:
    from .izleme import b_ml, gk_artci, _np_zaman

    d = ev.rename(columns={"lat": "latitude", "lon": "longitude"}).copy()
    d = d[~gk_artci(d)]
    d = d[d.mag >= mc - 1e-9].sort_values("time")
    tm, mm = _np_zaman(d.time), d.mag.to_numpy()
    a = ev[ev.aile >= 0].sort_values("time")
    tr = np.sort(_np_zaman(a[a.duplicated("aile", keep="first")].time))
    out = []
    for g in gunler:
        gn = np.datetime64(g.tz_convert(None))
        lo = gn - np.timedelta64(30, "D")
        j1 = np.searchsorted(tm, gn) - np.searchsorted(tm, lo)
        j2 = np.searchsorted(tr, gn) - np.searchsorted(tr, lo)
        k = np.searchsorted(tm, gn)
        j3 = b_ml(mm[k - 50:k], mc) if k >= 50 else np.nan
        out.append(dict(gun=g, J1=j1, J2=j2, J3=j3))
    return pd.DataFrame(out).set_index("gun")


def alarmlar_ml(gs: pd.DataFrame, isinma: int = 120) -> pd.DataFrame:
    """Her gün, o güne kadarki önceki değerlerin yüzdeliğine göre (ön kayıt)."""
    a = pd.DataFrame(False, index=gs.index, columns=["J1", "J2", "J3", "birlesik"])
    yuzdelik = pd.DataFrame(np.nan, index=gs.index, columns=["J1", "J2", "J3"])
    for i in range(isinma, len(gs)):
        for c, ust in (("J1", True), ("J2", True), ("J3", False)):
            onc = gs[c].iloc[:i].dropna().to_numpy()
            v = gs[c].iloc[i]
            if len(onc) < 30 or not np.isfinite(v):
                continue
            yuzdelik.iloc[i, yuzdelik.columns.get_loc(c)] = float((onc < v).mean())
            if ust:
                a.iloc[i, a.columns.get_loc(c)] = v > np.quantile(onc, 0.95)
            else:
                a.iloc[i, a.columns.get_loc(c)] = v < np.quantile(onc, 0.05)
    a["birlesik"] = a.J1 | a.J2 | a.J3
    return a.join(yuzdelik.add_prefix("yuzdelik_"))
