"""Fay kırılma simülatörü: yükleme, yavaş kayma, sünek akma ve deprem.

Fizik (her hücre için, birimler Pa, m, yıl):

* **Yükleme.** Levha hareketi "geri kayma" yöntemiyle verilir (Savage 1983):
  dS_i/dt = Σ_j K_ij (v_j − v_pl,j). Model dışındaki fay (doğu ve batı uçlar,
  40 km altı) levha hızıyla sürekli kayıyor kabul edilir. Tamamen kilitli
  hücrede v = 0 olduğu için gerilme her yıl biraz artar; sürekli kayan
  hücrede v = v_pl olduğu için hiç artmaz.
* **Coulomb gerilmesi.** S = τ + μ' σn (σn çekme pozitif). Bir hücrenin
  kayması komşularda hem τ hem σn değiştirir; bir deprem diğerini bu yolla
  yaklaştırır ya da uzaklaştırır.
* **Yavaş kayma (krip).** Sıcaklığın sürtünmeyi hıza göre güçlendiren
  yaptığı hücreler (sığ < ~100 °C ve derin 350-450 °C) deprem üretmez,
  kararlı sürtünmeyle kayar: v = v_pl exp((S − S_ref)/A), A = (a−b) σ_eff
  (Marone 1998). Bir deprem bu hücrelere yük bindirirse hızlanır (deprem
  sonrası art kayma), gerilme gölgesinde kalırsa yavaşlar.
* **Sünek akma.** 20-40 km arası ve 450 °C üstü hücreler doğrusal ağdalı
  (viskoz) akar: v = v_pl + (S − S_ref)/(k_ii t_M), t_M sıcaklıkla değişen
  Maxwell zamanı. Büyük depremden sonra alttaki katmanın yıllarca süren
  "ittirmesi" buradan gelir.
* **Kırılma.** Hıza göre zayıflayan hücreler kilitlidir. S, statik
  dayanıma ulaşınca hücre kayar ve gerilmesi dinamik düzeye iner. Kaymanın
  aktardığı gerilme komşuları da kırabilir (çığ). Kırılma sürerken dinamik
  zayıflama ``eta_dyn`` komşuların eşiğini düşürür (sarsıntının ilerleyen
  kırığın ucunda geçici gerilme yığması; Rundle vd. 2006, Virtual Quake).
  Kırık kendiliğinden, gerilmesi yetmeyen yerde durur.

Bu bir yarı-statik hücresel simülatördür (RSQSim, Virtual Quake ailesi),
tam dinamik dalga çözümü değildir. Sünek akma, tam 3B ağdalı-elastik yarı
uzay yerine fay altındaki sünek makaslama kuşağıyla temsil edilir.
"""
from __future__ import annotations

from dataclasses import dataclass, field, replace

import numpy as np
import pandas as pd

from . import termal

MU = 3.0e10
YIL = 365.25 * 86400.0
T_DIN = 1e-5  # yıl (~5 dk): bundan kısa sürede kararsızlaşan hücre kırılmaya anında katılır


def dieterich_sure(t0, dtau, Asig, r):
    """Dieterich (1994): sabit yükleme hızı r altında kırılmaya t0 kalmış hücreye dtau basamağı
    gelince yeni kalan süre. Taşmasız biçim: ta·logaddexp(0, x − y + log1p(−e^{−x})), x = t0/ta."""
    ta = Asig / r
    x = np.maximum(t0, 0.0) / ta
    y = dtau / Asig
    with np.errstate(divide="ignore"):
        return ta * np.logaddexp(0.0, x - y + np.log1p(-np.exp(-x)))


KRIP_TOL = 0.01  # tek ağ: krip hızı artımlı güncelleme payı (levha hızının oranı)


@dataclass
class Parametreler:
    mu_eff: float = 0.4            # efektif sürtünme (Coulomb)
    dtau0: float = 4.0e6           # Pa, ortalama gerilme düşümü (derin kısım)
    sigma_h: float = 0.35          # dayanım heterojenliği (lognormal)
    eta_dyn: float = 0.5           # dinamik zayıflama (0: yok, 1: çok güçlü)
    asiri: float = 0.1             # kayma aşımı (overshoot)
    kayma_ref: float = 1.0         # m; komşu kayması bu düzeye ulaşınca dinamik zayıflama tam etkili
    zayif: float = 0.0             # kaydıkça zayıflama: kayan hücrenin indiği gerilme düzeyi,
                                   # kayma kayma_ref'e ulaşınca ek olarak zayif·dtau kadar düşer
                                   # (Di Toro vd. 2011; 0 = birinci/ikinci turdaki kural)
    a_rs: float = 0.0              # gecikmeli tetiklenme (Dieterich 1994): hız-durum sürtünmesinin a'sı.
                                   # 0 = eski kural (eşiği aşan anında kırılır, aşmayan yükleme hızıyla).
                                   # >0: bir deprem komşu hücreye Δτ bindirince kırılmaya kalan süre
                                   # t' = ta·ln(1 + (e^{t/ta} − 1)·e^{−Δτ/aσ}), ta = aσ/τ̇ olur;
                                   # yalnız t' < T_DIN olan hücreler depreme anında katılır, diğerleri
                                   # gecikmeyle (Omori benzeri artçılar) kırılır.
    sigma_grad: float = 2.5e6      # Pa/km, efektif normal gerilme artışı (yüksek gözenek basıncı)
    sigma_cap: float = 60e6        # Pa
    tM_ref: float = 20.0           # yıl, 500 °C'de Maxwell zamanı
    krip_carpan: float = 1.0       # (a-b)σ ölçeği
    isi_akisi: np.ndarray | float = 0.075  # W/m², hücre başına veya sabit
    v_pl: np.ndarray | float = 0.020       # m/yıl, hücre başına veya sabit
    sig_kirilma_mw: float = 6.8    # "büyük deprem" eşiği (kayıt için)
    mu_kayma: float = 3.0e10       # Pa, kayma modülü (moment için; ikinci tur 33 GPa)
    seed: int = 0
    extra: dict = field(default_factory=dict)


class Model:
    def __init__(self, cells: pd.DataFrame, Kt: np.ndarray, Kn: np.ndarray, p: Parametreler,
                 ek_krip: np.ndarray | None = None, K: np.ndarray | None = None):
        self.c = cells.reset_index(drop=True)
        self.p = p
        n = len(self.c)
        self.n = n
        if K is None:
            K = np.asfortranarray((Kt + np.float32(p.mu_eff) * Kn).astype(np.float32))
        self.K = K
        self.seyrek = hasattr(K, "sutun_carp")  # tek ağın sıkıştırılmış işleci (seyrek.SeyrekK)
        self.kself = -(K.diagonal() if self.seyrek else np.diag(self.K)).astype(float)
        z = self.c["z_km"].to_numpy()
        q = np.broadcast_to(np.asarray(p.isi_akisi, float), (n,))
        self.T = termal.sicaklik(z, q)
        ab = termal.a_eksi_b(self.T)
        sun = (self.c["katman"].to_numpy() == "sunek") | (self.T > 450.0)
        self.viskoz = sun
        ek = np.zeros(n, bool) if ek_krip is None else np.asarray(ek_krip, bool)
        ab = np.where(ek & ~sun, np.maximum(ab, 0.004), ab)
        self.vs = (ab > 0) & ~sun                 # yavaş kayan sürtünmeli
        self.vw = (ab <= 0) & ~sun                # kilitli, deprem üreten
        self.creep = self.vs | self.viskoz
        self.ic = np.flatnonzero(self.creep)
        self.iw = np.flatnonzero(self.vw)
        sig = np.minimum(p.sigma_grad * np.maximum(z, 0.5), p.sigma_cap)
        self.A = np.where(self.vs, np.maximum(np.maximum(ab, 1e-3) * sig, 1e5) * p.krip_carpan, np.inf)
        self.tM = np.where(self.viskoz, termal.maxwell_zamani(self.T, p.tM_ref), np.inf)
        self.v_pl = np.broadcast_to(np.asarray(p.v_pl, float), (n,)).copy()
        self.alan = self.c["alan_m2"].to_numpy()
        self.x = self.c["x_km"].to_numpy()
        kab = (self.c["katman"].to_numpy() == "kabuk") if "katman" in self.c else np.ones(n, bool)
        self.h_kirilgan = float(np.median(self.c["W_km"].to_numpy()[kab])) if "W_km" in self.c else 1.0
        self.z = z
        rng = np.random.default_rng(p.seed)
        # dayanım ve gerilme düşümü (yalnız kilitli hücreler anlamlı)
        zfac = np.clip(z / 6.0, 0.25, 1.0)
        self.dtau = p.dtau0 * zfac * rng.lognormal(-0.5 * p.sigma_h ** 2, p.sigma_h, n)
        self.S_fail = self.dtau.copy()            # göreli: kırılma eşiği dtau, durma 0 civarı
        self.S = rng.uniform(0, 1, n) * self.S_fail
        self.S[self.creep] = 0.0
        self.S_ref = np.zeros(n)
        self.slip = np.zeros(n)
        self.t = 0.0
        self.rng = rng
        # sabit yükleme hızı: -K v_pl
        self.r0 = -(self.K @ self.v_pl.astype(np.float32)).astype(np.float64)
        self.Kc = self.K[:, self.ic] if self.seyrek else np.ascontiguousarray(self.K[:, self.ic])
        self.v = np.zeros(n)
        self.v[self.ic] = self.v_pl[self.ic]
        self.grup = self.seyrek and hasattr(K, "cm")
        if self.grup:
            self._grupla()
        self._kararli_baslangic()
        self.olaylar: list[dict] = []
        self.son_kendi = np.full(n, -np.inf)  # her hücrenin en son kendiliğinden kırıldığı an
        self.kayit_slip = None  # isteğe bağlı: olay kayma haritaları
        self.dt_prev = 1e-3
        self.krip_dt = 0.5
        self.tM_adim_alt = 0.0  # ikinci tur: 0,05 yıl (birinci tur davranışı: 0)

    # ------------------------------------------------------------- krip grupları (tek ağ)
    def _grupla(self):
        """Tek ağ: krip (deprem üretmeyen, yavaş kayan ya da sünek) hücreler 2 km'lik kaba hücreler
        içinde gruplanır; bir gruptaki hücreler aynı hızla kayar. Kilitli (deprem üreten) hücreler
        200 m - 1 km çözünürlükte kalır. 200 m'lik krip hücrelerinin komşu etkileşimi çok sert
        olduğundan açık zaman adımında kararsızlaşıp kendi kendini besleyen kayma üretiyordu;
        krip hızı 2 km ölçeğinde zaten düzgündür (Chartier vd. 2021'de de krip derinlik bandı ölçeğinde)."""
        ic = self.ic
        key = self.K.cm[ic].astype(np.int64) * 2 + self.viskoz[ic].astype(np.int64)
        _, gid = np.unique(key, return_inverse=True)
        self.gid = gid
        G = int(gid.max()) + 1
        a = self.alan[ic]
        Ag = np.bincount(gid, a, G)
        self.g_alan = Ag
        ort = lambda x: np.bincount(gid, a * x, G) / Ag  # noqa: E731
        self.g_vs = np.bincount(gid, self.vs[ic].astype(float), G) > 0
        self.g_vpl = ort(self.v_pl[ic])
        self.g_A = np.where(self.g_vs, ort(np.where(self.vs[ic], self.A[ic], 0.0)), np.inf)
        self.g_tM = np.where(~self.g_vs, np.exp(ort(np.log(np.where(self.vs[ic], 1.0, self.tM[ic])))), np.inf)
        # grubun kendi sertliği: gruba düzgün birim kaymanın grup içi ortalama gerilmesi (tam etkileşimle)
        uy = np.argsort(gid, kind="stable")
        sinir = np.searchsorted(gid[uy], np.arange(G + 1))
        kg = np.empty(G)
        for g in range(G):
            uyeler = ic[uy[sinir[g]:sinir[g + 1]]]
            B = np.asarray(self.K.blok(uyeler, uyeler), float)
            w = self.alan[uyeler]
            kg[g] = -float(w @ B.sum(1)) / w.sum()
        self.g_k = np.maximum(kg, 1e-6 * np.median(kg[kg > 0]))
        self.g_uye = (uy, sinir)

    def _g_ort(self, x_ic):
        return np.bincount(self.gid, self.alan[self.ic] * x_ic, len(self.g_alan)) / self.g_alan

    def _g_krip_hizi(self, Sg):
        vs = self.g_vs
        v = np.empty(len(Sg))
        dS = Sg - self.g_Sref
        v[vs] = self.g_vpl[vs] * np.exp(np.clip(dS[vs] / self.g_A[vs], -50, 30))
        v[~vs] = self.g_vpl[~vs] + dS[~vs] / (self.g_k[~vs] * self.g_tM[~vs])
        return v

    def _kararli_baslangic(self):
        """Kilitli hücreler dururken krip hücrelerinin gerilmesini sabit tutan hızlar.

        K_CC (v_C - v_pl,C) = -K_CW (0 - v_pl,W)  ->  v_C; S_ref buna göre seçilir.
        Böylece başlangıçta krip kuşağı yapay biçimde hızlanıp kilitli kısmı aşırı yüklemez.
        """
        ic, iw = self.ic, self.iw
        if self.grup:
            gid, G = self.gid, len(self.g_alan)
            rhs = self._g_ort(self.K.sutun_carp(iw, self.v_pl[iw])[ic].astype(float))
            dv = _iteratif_coz(lambda x: self._g_ort(self.K.sutun_carp(ic, x[gid])[ic].astype(float)), rhs, self.g_k)
            vC = np.clip(self.g_vpl + dv, 0.02 * self.g_vpl, 20 * self.g_vpl)
            vs = self.g_vs
            Sr = np.zeros(G)
            Sr[vs] = -self.g_A[vs] * np.log(vC[vs] / self.g_vpl[vs])
            Sr[~vs] = -(vC[~vs] - self.g_vpl[~vs]) * self.g_k[~vs] * self.g_tM[~vs]
            self.g_Sref = Sr
            self.S_ref[ic] = Sr[gid]
            self.v[ic] = vC[gid]
            return
        if self.seyrek and len(ic) > 3000:
            rhs = self.K.sutun_carp(iw, self.v_pl[iw])[ic].astype(float)
            dv = _iteratif_coz(lambda x: self.K.sutun_carp(ic, x)[ic].astype(float), rhs, self.kself[ic])
        else:
            Kcc = np.asarray(self.K[np.ix_(ic, ic)], float)
            rhs = np.asarray(self.K[np.ix_(ic, iw)], float) @ self.v_pl[iw]
            dv = np.linalg.solve(Kcc, rhs)
        vC = np.clip(self.v_pl[ic] + dv, 0.02 * self.v_pl[ic], 20 * self.v_pl[ic])
        vs = self.vs[ic]
        S_ref = np.zeros(len(ic))
        S_ref[vs] = -self.A[ic][vs] * np.log(vC[vs] / self.v_pl[ic][vs])
        S_ref[~vs] = -(vC[~vs] - self.v_pl[ic][~vs]) * self.kself[ic][~vs] * self.tM[ic][~vs]
        self.S_ref[ic] = S_ref
        self.v[ic] = vC

    # ------------------------------------------------------------- durum
    def durum(self):
        return {k: getattr(self, k).copy() for k in ("S", "S_ref", "slip", "v", "S_fail", "dtau", "son_kendi", "_vc_uyg", "_Kcv")
                if hasattr(self, k)} | {"t": self.t, "dt_prev": self.dt_prev}

    def yukle(self, d):
        for k, val in d.items():
            setattr(self, k, val.copy() if isinstance(val, np.ndarray) else val)

    def dayanimi_yenile(self, seed):
        """Bilinmeyen küçük ölçekli dayanım farklarını yeniden çek (topluluk üyesi çeşitliliği)."""
        rng = np.random.default_rng(seed)
        z = self.z
        zfac = np.clip(z / 6.0, 0.25, 1.0)
        frac = np.clip(self.S / np.maximum(self.S_fail, 1), -2, 1.0)
        self.dtau = self.p.dtau0 * zfac * rng.lognormal(-0.5 * self.p.sigma_h ** 2, self.p.sigma_h, self.n)
        self.S_fail = self.dtau.copy()
        self.S[self.vw] = frac[self.vw] * self.S_fail[self.vw]
        self.rng = rng

    # ------------------------------------------------------------- krip hızları
    def _krip_hizi(self, S):
        ic = self.ic
        v = np.empty(len(ic))
        vs = self.vs[ic]
        dS = S[ic] - self.S_ref[ic]
        v[vs] = self.v_pl[ic][vs] * np.exp(np.clip(dS[vs] / self.A[ic][vs], -50, 30))
        vis = ~vs
        v[vis] = self.v_pl[ic][vis] + dS[vis] / (self.kself[ic][vis] * self.tM[ic][vis])
        return v

    def _oran(self):
        if self.grup:
            vg = self._g_krip_hizi(self._g_ort(self.S[self.ic]))
            vc = vg[self.gid]
            self._vg = vg
        else:
            vc = self._krip_hizi(self.S)
        self.v[self.ic] = vc
        if self.seyrek:
            # tek ağ: krip katkısı artımlı güncellenir. Yalnız hızı uygulanan değerden belirgin
            # (> KRIP_TOL × levha hızı) değişen krip hücrelerinin sütunları çarpılır; diğerlerinin
            # hatası hücre başına bu payla sınırlı (bütün krip hücreleri her adımda çarpılmaz).
            if not hasattr(self, "_vc_uyg"):
                self._vc_uyg = np.zeros(len(self.ic))
                self._Kcv = np.zeros(self.n)
            d = vc - self._vc_uyg
            sec = np.abs(d) > KRIP_TOL * np.maximum(self.v_pl[self.ic], 1e-3)
            if sec.any():
                self._Kcv += self.K.sutun_carp(self.ic[sec], d[sec]).astype(np.float64)
                self._vc_uyg[sec] = vc[sec]
            return self.r0 + self._Kcv, vc
        rate = self.r0 + self.Kc @ vc.astype(np.float32)
        return rate, vc

    # ------------------------------------------------------------- zaman adımı
    def ilerle(self, t_son: float, max_dt: float = 1.0, deprem=True, maske_kirilma=None):
        """t_son'a kadar ilerle; kendiliğinden depremlere izin ver."""
        while self.t < t_son - 1e-9:
            rate, vc = self._oran()
            if self.grup and self.g_vs.any() and np.max(self._vg[self.g_vs]) > 2.0:
                # tek ağ: art kaymada krip grubu hızı v_max'ı (1 m/yıl) aşınca fazlası hemen boşalır (sig_rahatla).
                # Yapılmazsa küçük olaylar (M < 5) arasında hız 1e4 m/yıla çıkar, kararlılık adımı 1e-6 yıl
                # tabanının altına düşer ve açık bağlaşım kendini besleyen kayma fırtınası üretir (29.11.2026:
                # 1999 İzmit sonrası aynı 1 km hücreler günler içinde yüzlerce kez kırıldı).
                self.sig_rahatla()
                import time as _tm
                if _tm.time() - getattr(self, "_tazele", 0.0) > 600:  # artımlı krip toplamının birikmiş hatası
                    self._tazele = _tm.time()
                    self._vc_uyg = self._g_krip_hizi(self._g_ort(self.S[self.ic]))[self.gid]
                    self._Kcv = self.K.sutun_carp(self.ic, self._vc_uyg.astype(np.float32)).astype(np.float64)
                rate, vc = self._oran()
            # kararlılık: sürtünmeli krip için A/(k v), ağdalı için t_M
            ic = self.ic
            vs = self.vs[ic]
            lim = np.inf
            if self.grup:
                gv, vg = self.g_vs, self._vg
                if gv.any():
                    lim = np.min(self.krip_dt * self.g_A[gv] / (self.g_k[gv] * np.maximum(vg[gv], 1e-12)))
                tmv = self.g_tM[~gv]
                tmv = tmv[tmv >= self.tM_adim_alt]
                if len(tmv):
                    lim = min(lim, self.krip_dt * np.min(tmv))
                vs = np.ones(len(ic), bool)  # aşağıdaki hücre sınırları atlanır
            elif vs.any():
                lim = np.min(self.krip_dt * self.A[ic][vs] / (self.kself[ic][vs] * np.maximum(vc[vs], 1e-12)))
            if (~vs).any() and not self.grup:
                # ağdalı hücrelerin kendi geri beslemesi _adim'de üstel olarak tam çözülür; çok kısa
                # Maxwell zamanlı (aşırı sıcak, fiilen anında gevşeyen) hücreler adımı sınırlamaz
                tmv = self.tM[ic][~vs]
                tmv = tmv[tmv >= self.tM_adim_alt]
                if len(tmv):
                    lim = min(lim, self.krip_dt * np.min(tmv))
            dt = min(max_dt, lim, self.dt_prev * 1.6, t_son - self.t)
            dt = max(dt, 1e-6)
            if self.seyrek:  # tek ağ: uzun koşularda ilerleme izi (5 dakikada bir)
                import time as _tm
                if _tm.time() - getattr(self, "_iz", 0.0) > 300:
                    self._iz = _tm.time()
                    print(f"  [model] t={self.t:.3f} dt={dt:.2e} olay={len(self.olaylar)}", flush=True)
            # adım içinde yükleme hızı donuk; kırılmalar analitik zamanlarında işlenir
            kalan = dt
            buyuk = False
            while kalan > 0:
                k, t_fail = (-1, np.inf)
                if deprem:
                    k, t_fail = self._ilk_kirilma(rate, maske_kirilma)
                if t_fail <= kalan:
                    self._adim(t_fail, rate, vc)
                    kalan -= t_fail
                    ev = self.kirilma(int(self.iw[k]), maske=maske_kirilma)
                    if ev is not None and ev["mw"] >= 5.0:
                        self.sig_rahatla()
                    if ev is not None and ev["mw"] >= 5.5:
                        buyuk = True  # krip hızları değişti: hızı yeniden hesapla
                        break
                else:
                    self._adim(kalan, rate, vc)
                    kalan = 0.0
            self.dt_prev = 1e-4 if buyuk else dt

    def _ilk_kirilma(self, rate, maske):
        iw = self.iw
        r = rate[iw]
        pos = r > 0
        if not pos.any():
            return -1, np.inf
        gap = self.S_fail[iw] - self.S[iw]
        tf = np.where(pos, gap / np.where(pos, r, 1), np.inf)
        if maske is not None:
            tf = np.where(maske[iw], tf, np.inf)
        k = int(np.argmin(tf))
        return k, max(tf[k], 0.0)

    def _adim(self, dt, rate, vc):
        """Kilitli hücreler: donuk hız. Krip hücreleri: kendi geri beslemesi kapalı çözümle
        (kararlılık için örtük), diğer hücrelerden gelen yük adım başındaki hızla."""
        if self.grup:
            self._g_adim(dt, rate)
            return
        ic = self.ic
        k = self.kself[ic]
        R = rate[ic] + k * vc               # kendi katkısı çıkarılmış dış yükleme
        S0 = self.S[ic] - self.S_ref[ic]
        vpl = self.v_pl[ic]
        dS = np.empty(len(ic))
        vs = self.vs[ic]
        if vs.any():
            A = self.A[ic][vs]
            x0 = S0[vs] / A
            a_ = R[vs] / A
            b_ = k[vs] * vpl[vs] / A
            y0 = np.exp(-np.clip(x0, -60, 60))
            ad = a_ * dt
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                y = np.where(np.abs(ad) < 1e-9, y0 + b_ * dt,
                             b_ / a_ + (y0 - b_ / a_) * np.exp(-np.clip(ad, -60, 60)))
            y = np.maximum(y, 1e-26)
            dS[vs] = A * (-np.log(y) - x0)
        vis = ~vs
        if vis.any():
            tM = self.tM[ic][vis]
            Sinf = (R[vis] - k[vis] * vpl[vis]) * tM
            Sn = Sinf + (S0[vis] - Sinf) * np.exp(-dt / tM)
            dS[vis] = Sn - S0[vis]
        dslip = (R * dt - dS) / k
        self.S += rate * dt
        self.S[ic] = self.S_ref[ic] + S0 + dS
        self.slip[ic] += dslip
        self.t += dt

    def _g_adim(self, dt, rate):
        """_adim'in krip grubu sürümü: grup ortalama gerilmesi kendi geri beslemesiyle kapalı çözülür;
        grup içindeki hücreler aynı düzeltmeyi alır (grup ortalaması tutarlı)."""
        ic, gid = self.ic, self.gid
        vg = self._vg
        k = self.g_k
        rg = self._g_ort(rate[ic])
        R = rg + k * vg
        S0 = self._g_ort(self.S[ic]) - self.g_Sref
        vpl = self.g_vpl
        dS = np.empty(len(k))
        vs = self.g_vs
        if vs.any():
            A = self.g_A[vs]
            x0 = S0[vs] / A
            a_ = R[vs] / A
            b_ = k[vs] * vpl[vs] / A
            y0 = np.exp(-np.clip(x0, -60, 60))
            ad = a_ * dt
            with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
                y = np.where(np.abs(ad) < 1e-9, y0 + b_ * dt,
                             b_ / a_ + (y0 - b_ / a_) * np.exp(-np.clip(ad, -60, 60)))
            y = np.maximum(y, 1e-26)
            dS[vs] = A * (-np.log(y) - x0)
        vis = ~vs
        if vis.any():
            tM = self.g_tM[vis]
            Sinf = (R[vis] - k[vis] * vpl[vis]) * tM
            Sn = Sinf + (S0[vis] - Sinf) * np.exp(-dt / tM)
            dS[vis] = Sn - S0[vis]
        dslip = (R * dt - dS) / k
        self.S += rate * dt
        self.S[ic] += (dS - rg * dt)[gid]
        self.slip[ic] += dslip[gid]
        self.t += dt

    def sig_rahatla(self, v_max=1.0):
        """Kararlı (yavaş kayan) hücrelerde hız v_max'ı aşacak gerilme fazlası hemen kayarak boşalır
        (depremin sığ ve derin kenarlara sızması ve ilk saatlerdeki art kayma)."""
        if self.grup:
            ic, gid = self.ic, self.gid
            gv = self.g_vs
            lim = self.g_Sref + self.g_A * np.log(v_max / self.g_vpl)
            # yineleme boyunca yalnız krip hücrelerinin gerilmesi okunur: kısıtlı işleçle (bir kez kurulur)
            # güncellenir; kilitli hücrelere toplam etki sonda tek seferde tam hesapla eklenir (sonuç aynı)
            if getattr(self, "_alt_ic", None) is None:
                self._alt_ic = self.K.alt_islec(ic)
            top = np.zeros(len(ic))
            for _ in range(50):
                ex = self._g_ort(self.S[ic]) - lim
                j = gv & (ex > 0)
                if not j.any():
                    break
                d = np.where(j, ex / self.g_k, 0.0)[gid]
                self.S[ic] += self._alt_ic.carp(d.astype(np.float32))
                self.slip[ic] += d
                top += d
            nz = np.flatnonzero(top)
            if len(nz):
                tam = self.K.sutun_carp(ic[nz], top[nz].astype(np.float32)).astype(np.float64)
                dis = np.ones(self.n, bool)
                dis[ic] = False
                self.S[dis] += tam[dis]
            return
        ic = self.ic[self.vs[self.ic]]
        if len(ic) == 0:
            return
        lim = self.S_ref[ic] + self.A[ic] * np.log(v_max / self.v_pl[ic])
        for _ in range(50):
            ex = self.S[ic] - lim
            j = ex > 0
            if not j.any():
                break
            d = ex[j] / self.kself[ic][j]
            self.S += self.K[:, ic[j]] @ d.astype(np.float32)
            self.slip[ic[j]] += d

    # ------------------------------------------------------------- kırılma
    def kirilma(self, baslangic: int | np.ndarray, maske=None, zorla=False, kayit=True,
                tarih: str | None = None):
        """Çığ kırılması. ``maske``: kırılabilecek hücreler (zorla modunda kırık alanı).

        zorla=True: tarihsel deprem; maske içindeki tüm kilitli hücreler
        biriktirdiği gerilmeyi (eşiğe ulaşmamış olsa bile) boşaltır, kırık
        maske dışına taşmaz. Kayma ve büyüklük modelin kendi gerilme
        durumundan çıkar; gözlenen büyüklükle karşılaştırılır.
        """
        p = self.p
        S0 = self.S.copy()
        ok = self.vw.copy() if maske is None else (self.vw & maske)
        thr = self.S_fail.copy()
        d_ev = np.zeros(self.n)
        if zorla:
            fail = ok & (self.S > 0.0)
        else:
            fail = np.zeros(self.n, bool)
            fail[np.atleast_1d(baslangic)] = True
        it = 0
        from scipy.ndimage import maximum_filter
        h = self.h_kirilgan  # kilitli hücre boyu (km); komşuluk ~2 km
        kb = np.floor((self.x - self.x.min()) / h).astype(int)
        zb = np.floor(self.z / h).astype(int)
        grid = np.zeros((kb.max() + 1, zb.max() + 1))
        fs = 2 * max(int(round(2.0 / h)), 1) + 1
        target_taban = -p.asiri * self.dtau
        target_all = target_taban
        cozuldu = 0
        alt = None  # tek ağ: büyük kırılmada kısıtlı işleç (bir kez kurulur)
        rs = bool(np.any(np.asarray(p.a_rs) > 0))
        if rs:
            if not hasattr(self, "_Asig"):
                sig = np.minimum(p.sigma_grad * np.maximum(self.z, 0.5), p.sigma_cap)
                self._Asig = np.maximum(p.a_rs * sig, 1e3)
                r0 = np.where(self.vw, self.r0, np.nan)
                self._r = np.maximum(self.r0, 0.1 * np.nanmedian(r0[r0 > 0]))
            t0 = np.maximum(thr - S0, 0.0) / self._r
        bolge = None  # tek ağ: büyük kırılmada gerilme yalnız kırık çevresinde güncellenir
        while True:
            while it < 600:
                if p.zayif > 0:
                    # kaydıkça zayıflama: hücrenin kendi kayması arttıkça indiği düzey düşer
                    target_all = target_taban - p.zayif * self.dtau * np.minimum(d_ev / p.kayma_ref, 1.0)
                if fail.any():
                    idx = np.flatnonzero(fail)
                    d = np.maximum((self.S[idx] - target_all[idx]) / self.kself[idx], 0.0)
                    d_ev[idx] += d
                    bolge = _Bolge.guncelle(self, bolge, ok, idx, d_ev)
                    if bolge is not None:
                        alt = None  # çözümde bolge.alt kullanılır; eski işleç bellekte kalmasın
                    if bolge is not None:
                        bolge.ekle(self, idx, d)
                    else:
                        self.S += self.K[:, idx] @ d.astype(np.float32)
                    np.maximum.at(grid, (kb[idx], zb[idx]), d_ev[idx])
                # kırık ucundaki dinamik gerilme yığması: 2 km komşuluktaki en büyük
                # kaymayla orantılı (büyük kırık daha güçlü iter, ince şerit itmez)
                w = np.minimum(maximum_filter(grid, size=fs)[kb, zb] / p.kayma_ref, 1.0)
                kayan = d_ev > 0
                if zorla:
                    yeni = np.zeros(self.n, bool)
                else:
                    yeni = self._yeni(ok, kayan, thr, S0, w, t0 if rs else None)
                    if bolge is not None:
                        yeni &= bolge.pos >= 0
                if not yeni.any():
                    # büyüme durdu: kırılan alanın tamamında gerilmeyi dinamik sürtünme düzeyine
                    # indiren kaymayı tam çöz (yarı-statik çatlak; Jacobi'nin yavaş yakınsamasını atlar)
                    F = np.flatnonzero(kayan & ok)
                    if len(F) == 0 or cozuldu >= 3:
                        break
                    for _ in range(3):
                        if self.seyrek and len(F) > 3000:
                            if bolge is not None:
                                alt = bolge.alt
                            if alt is None or not np.isin(F, alt.F).all():
                                alt = self.K.alt_islec(F)
                            if len(F) == alt.n:
                                carp = lambda y: alt.carp(y).astype(float)
                            else:  # F, kurulmuş kümenin alt kümesi: dışarısı sıfır kaymayla aynı işleç
                                yer = np.searchsorted(alt.F, F)
                                def carp(y, yer=yer):
                                    z = np.zeros(alt.n, np.float32)
                                    z[yer] = y
                                    return alt.carp(z)[yer].astype(float)
                            x = _iteratif_coz(carp, -(self.S[F] - target_all[F]), self.kself[F])
                        else:
                            Kff = np.asarray(self.K[np.ix_(F, F)], dtype=np.float64)
                            x = np.linalg.solve(Kff, -(self.S[F] - target_all[F]))
                        neg = x < 0
                        if not neg.any() or neg.all():
                            break
                        if _ < 2:  # son turda F'yi kırpma: x ile F aynı boyda kalmalı
                            F = F[~neg]
                    x = np.maximum(x, 0.0)
                    d_ev[F] += x
                    if bolge is not None:
                        bolge.ekle(self, F, x)
                    else:
                        self.S += self.K[:, F] @ x.astype(np.float32)
                    np.maximum.at(grid, (kb[F], zb[F]), d_ev[F])
                    cozuldu += 1
                    w = np.minimum(maximum_filter(grid, size=fs)[kb, zb] / p.kayma_ref, 1.0)
                    kayan = d_ev > 0
                    if zorla:
                        break
                    yeni = self._yeni(ok, kayan, thr, S0, w, t0 if rs else None)
                    if bolge is not None:
                        yeni &= bolge.pos >= 0
                    if not yeni.any():
                        break
                # kaymaya başlamış hücre, gerilmesi dinamik düzeyin üstünde kaldıkça kaymayı sürdürür
                fail = yeni | (kayan & ok & (self.S > target_all + 0.02 * self.dtau))
                it += 1
            if bolge is None:
                break
            # bölge dışına biriken etkiyi tam hesapla yansıt; dışarıda yeni kırılan hücre varsa sürdür
            bolge.bosalt(self)
            bolge = None
            kayan = d_ev > 0
            w = np.minimum(maximum_filter(grid, size=fs)[kb, zb] / p.kayma_ref, 1.0)
            if zorla or it >= 600:
                break
            yeni = self._yeni(ok, kayan, thr, S0, w, t0 if rs else None)
            if not yeni.any():
                break
            fail = yeni | (kayan & ok & (self.S > target_all + 0.02 * self.dtau))
        self.slip += d_ev
        if rs:
            # kaymayan kilitli hücreler: basamak Dieterich kuralıyla kalan süreye çevrilir; S, aynı kalan
            # süreyi doğrusal yüklemeyle veren eşdeğer düzeye konur (_ilk_kirilma değişmeden çalışır)
            j = self.vw & (d_ev == 0) & (self.S != S0)
            tn = dieterich_sure(t0[j], self.S[j] - S0[j], self._Asig[j], self._r[j])
            self.S[j] = thr[j] - self._r[j] * tn
        if not zorla and hasattr(self, "son_kendi"):
            self.son_kendi[d_ev > 0] = self.t
        # kırık dışındaki krip hücreleri: S_ref sabit; art kayma doğal olarak çıkar
        m0 = p.mu_kayma * float(np.sum(d_ev * self.alan))
        if m0 <= 0:
            return None
        mw = (np.log10(m0) - 9.1) / 1.5
        hit = d_ev > 0.05 * d_ev.max()
        ev = {"t": self.t, "mw": mw, "m0": m0,
              "x0": float(self.x[hit].min()), "x1": float(self.x[hit].max()),
              "ort_kayma": float(np.sum(d_ev * self.alan) / np.sum(self.alan[hit])),
              "maks_kayma": float(d_ev.max()), "alan_km2": float(self.alan[hit].sum() / 1e6),
              "x_hipo": float(self.x[np.atleast_1d(baslangic)[0]]) if not zorla else np.nan,
              "z_hipo": float(self.z[np.atleast_1d(baslangic)[0]]) if not zorla else np.nan,
              "zorla": zorla, "tarih": tarih}
        if kayit:
            self.olaylar.append(ev)
        if self.kayit_slip is not None and mw >= self.kayit_slip[0]:
            self.kayit_slip[1].append((self.t, mw, d_ev.astype(np.float32)))
        return ev

    def _yeni(self, ok, kayan, thr, S0, w, t0):
        """Kırılmaya yeni katılan hücreler. Eski kural: S + dinamik itme >= eşik. Dieterich: basamak
        (dinamik itme dahil) sonrası kalan süre T_DIN'den kısa."""
        itme = self.p.eta_dyn * self.dtau * w
        if t0 is None:
            return ok & ~kayan & (self.S >= thr - itme) & (self.S > 0)
        aday = ok & ~kayan & (self.S > 0) & (self.S + itme > S0)
        if not aday.any():
            return aday
        i = np.flatnonzero(aday)
        tn = dieterich_sure(t0[i], self.S[i] + itme[i] - S0[i], self._Asig[i], self._r[i])
        out = np.zeros(self.n, bool)
        out[i[tn < T_DIN]] = True
        return out

    def katalog(self) -> pd.DataFrame:
        return pd.DataFrame(self.olaylar)

    # ------------------------------------------------------------- tanı
    def km_doluluk(self, dx=1.0):
        """Her km için kilitli hücrelerin ortalama doluluk oranı S/S_fail (0..1)."""
        frac = np.where(self.vw, self.S / np.maximum(self.S_fail, 1), np.nan)
        b = np.floor(self.x / dx).astype(int)
        df = pd.DataFrame({"km": b, "f": frac, "w": np.where(self.vw, self.alan, 0)})
        df = df[np.isfinite(df.f)]
        g = df.groupby("km")
        return pd.DataFrame({"x_km": g.size().index * dx + dx / 2,
                             "doluluk": g.apply(lambda d: np.average(d.f, weights=d.w)).to_numpy()})


class _Bolge:
    """Tek ağda büyük kırılma: Jacobi adımlarında gerilme yalnız kırığın ±PAY km çevresindeki kilitli
    hücrelerde (kısıtlı işleçle, tam) güncellenir; dışarıya etki birikir ve bölge değişince ya da kırılma
    bitince tek seferde tam hesapla eklenir. Sonuç, her adımda her yeri güncellemekle aynıdır
    (dışarıdaki hücreler bu sürede okunmaz; bitişte dışarıda yeni kırılan çıkarsa kırılma sürer)."""
    ESIK, PAY, KENAR = 2000, 15.0, 5.0  # bellek: bölge ~±15 km (15 GB sınırı)

    def __init__(self, m, ok, kayan):
        x = m.x
        self.lo, self.hi = x[kayan].min() - self.PAY, x[kayan].max() + self.PAY
        self.R = np.flatnonzero(ok & (x >= self.lo) & (x <= self.hi))
        self.pos = np.full(m.n, -1)
        self.pos[self.R] = np.arange(len(self.R))
        self.alt = m.K.alt_islec(self.R)
        self.bek = np.zeros(m.n)

    @classmethod
    def guncelle(cls, m, b, ok, idx, d_ev):
        if not m.seyrek:
            return None
        kayan = np.flatnonzero(d_ev > 0)
        if b is None:
            return cls(m, ok, kayan) if len(kayan) > cls.ESIK else None
        xi = m.x[np.union1d(idx, kayan)]
        if (b.pos[idx] >= 0).all() and xi.min() >= b.lo + cls.KENAR and xi.max() <= b.hi - cls.KENAR:
            return b
        b.bosalt(m)
        b.alt = None  # yenisi kurulmadan eskisinin belleği boşalsın
        del b
        return cls(m, ok, kayan)

    def ekle(self, m, idx, d):
        z = np.zeros(len(self.R), np.float32)
        np.add.at(z, self.pos[idx], np.asarray(d, np.float32))
        m.S[self.R] += self.alt.carp(z)
        np.add.at(self.bek, idx, d)

    def bosalt(self, m):
        F = np.flatnonzero(self.bek)
        if len(F):
            tam = m.K.sutun_carp(F, self.bek[F].astype(np.float32))
            dis = self.pos < 0
            m.S[dis] += tam[dis]
        self.bek[:] = 0.0


def _iteratif_coz(carp, b, kself, tol=1e-5, maxiter=20):
    """Büyük kümelerde K_FF x = b (tek ağ): köşegen önkoşullu GMRES; yoğun çözüm belleğe sığmaz."""
    from scipy.sparse.linalg import LinearOperator, gmres
    n = len(b)
    A = LinearOperator((n, n), matvec=lambda y: carp(np.asarray(y, float)), dtype=float)
    M = LinearOperator((n, n), matvec=lambda y: -np.asarray(y) / np.maximum(kself, 1e-30), dtype=float)  # K köşegeni = -kself
    # işleç float32: göreli kalan ~1e-6 altına inemez; 1e-5 (kırılmada ~0,001 bar) yeterli ve yakınsar
    x, _ = gmres(A, b, M=M, rtol=tol, maxiter=maxiter, restart=100)
    return x
