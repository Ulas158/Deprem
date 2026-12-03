# Ön kayıt: Marmara faylarını küçük parçalara bölerek orta büyüklükte deprem tahmini

*Yazılış: 3 Aralık 2026. Bu dosya, hiçbir sonuç hesaplanmadan (katalog henüz indirilirken) depoya işlenir.
Aşağıdaki kurallar sonuç görüldükten sonra değiştirilmez; değişiklik gerekirse en alttaki "sapmalar"
bölümüne tarihle ve gerekçesiyle yazılır.*

## 0. Neden yeni bir deneme? Öncekilerden farkı ne?

Daha önce denenenler (tekrar edilmeyecek):

- `reports/fault_energy.md`: Türkiye fayları 1 km parçalara bölündü, her parçada biriken yük, b-değeri ve
  yüklü komşu zinciri hesaplandı; hedef **M≥5,5, Türkiye 1900-2025 (421 deprem)**. Katkı yok.
- `reports/fault_memory.md`, `reports/fay_hafizasi_duzeltme.md`: ~10 km parçalar, belirsiz hafıza;
  hedef **M≥6,5 (38 deprem)** ve Marmara 1500-2025 (8 deprem yılı). Gerçekçi p ≈ 0,15.
- `reports/faultwalk.md`: fay fay öğrenen model; ETAS'ı geçmedi.

Ortak sorun: büyük depremler çok az olduğu için sınamanın gücü çok düşük. Bu çalışmada farklı olanlar:

1. **Hedef orta büyüklükte depremler (M≥4, ikincil M≥3,5), yalnız Marmara, 2010-2025.** Yüzlerce olay
   olduğu için "küçük parça işe yarıyor mu?" sorusu ilk kez yeterli istatistik güçle sınanabilir.
2. **Parça boyunun kendisi sınanır:** 1, 2, 5, 10, 20, 50 km ve bütün fay. Aynı olaylarla aynı puanla.
3. **Fay geometrisi MTA Türkiye Diri Fay Haritası 2026 (TDFH_2026)**; önceki çalışmalar GEM izlerini kullanıyordu.
4. **Parça başına küçük deprem sinyalleri** (son bir yılın sessizleşmesi/hareketlenmesi, b-değeri) ve
   **fay boyunca etkileşim** (bir parçadaki deprem, aynı fay üzerindeki komşu parçaları düz çizgi
   uzaklığından daha mı çok etkiliyor?) ETAS'a **ek** olarak sınanır.

## 1. Veri

- Katalog: `scripts/fetch_catalogs.py` birleşik kataloğu (AFAD/ISC > EMSC > USGS önceliği, `mw_best`),
  3 Aralık 2026'da indirilen sürüm. Derinlik ≤ 40 km.
- Bölge: Marmara kutusu 40,0-41,3 K, 26,0-30,5 D (`deprem.region`). Özellikler için olaylar kutunun
  20 km dışına kadar kullanılır; hedef olaylar yalnız kutu içi.
- Faylar: TDFH_2026 izleri, kutu + 20 km içinde, 1 km aralıkla yeniden örneklenmiş "atomlar".
  İki atom 1,5 km'den yakınsa bağlı sayılır (fay ağı). Kayma hızı: en yakın GEM izinden (≤ 5 km),
  yoksa 1 mm/yıl.
- Hedef olay: kutu içinde, en yakın atoma ≤ 10 km, M≥4,0 (ikincil M≥3,5). Fay dışı kalan hedef
  olayların oranı raporlanır.
- Küçük deprem eşiği Mc_f: 2003-2009 yıllarının her biri için Marmara kutusunda en çok olaylı
  büyüklük + 0,2; bunların en büyüğü. Yalnız 2010 öncesi veriyle bir kez hesaplanır, sonra sabit.

## 2. Sınama düzeni (donduruldu)

- Pencere: 3 ay. Sınama pencereleri 2010-01 → 2025-12 (64 pencere).
- Her sınama yılı Y için model parametreleri 2003-01 → (Y-1)-12 pencerelerinde, yalnız o pencerelerin
  başından önceki veri bilinerek uydurulur (genişleyen eğitim). Özellikler her pencere başından önce
  bilinen veriden hesaplanır.
- Puan (nokta süreç log-olabilirliği, fay boyu × zaman):
  `LL = Σ_olay log Λ(atom, pencere) − Σ_atom,pencere Λ`. Λ: atomdaki (1 km) beklenen olay sayısı.
  Parça modelinde parçanın beklenen sayısı parçanın atomlarına eşit dağıtılır.
- Kazanç: iki model arasında `(LL_A − LL_B) / olay sayısı` (olay başına bilgi kazancı, nat).
- Kazanç ayrıca "toplam sayı" (zaman) ve "yer" bileşenlerine ayrılır.

## 3. Modeller

- **R0 (başvuru, ETAS-fay):** `Λ = (μ·u_a + Σ_j K e^{α(m_j−4)} G_w(t_j) f(d_aj)) ` — u_a: pencere
  başından önceki tüm M≥Mc_f olaylardan 5 km Gauss çekirdekle atomlara yayılmış, toplamı 1'e
  normalize uzun dönem yoğunluk; G_w: Omori-Utsu `(c+t)^-p`'nin pencere üzerindeki integrali;
  f: `(q−1)/(π d0²) (1 + d²/d0²)^-q`, q = 1,5 sabit. Tetikleyici olaylar: M≥Mc_f, son 5 yıl.
  Parametreler (μ, K, α, c, p, d0) pencere sayıları üzerinden Poisson olabilirliğiyle uydurulur.
- **P_L (parça modeli):** R0'daki u_a yerine parça sayımı:
  `u_a ∝ (n_parça + 0,5·L/L_toplam·N) / L`, L ∈ {1, 2, 5, 10, 20, 50 km, bütün fay bileşeni}.
  Tetiklenme terimi R0 ile aynı biçim, kendi parametreleriyle yeniden uydurulur.
- **H2 (fay boyunca etkileşim):** R0'da `f = (1−w)·f_düz + w·f_fay`; f_fay, atom ağı üzerinde fay boyunca
  ölçülen uzaklıkla aynı biçimde (aynı d0) ve yalnız ağa ≤ 5 km tetikleyiciler için; w ∈ [0,1] uydurulur.
- **H3 (sessizleşme/hareketlenme):** 10 km parçada son 365 gündeki M≥Mc_f sayısı n ile parçanın
  uzun dönem beklentisi e (aynı parçanın pencere öncesi tüm geçmişinden, 365 güne ölçekli):
  `z = log((n+1)/(e+1))`. Model: `Λ_R0 · exp(β z − c_β)`; c_β, toplam beklentiyi değiştirmeyecek
  biçimde değil, serbest bırakılır (β tek parametre, toplam ölçek R0'dan). β iki yönlü.
- **H4 (b-değeri):** atomun ±15 km çevresinde son 5 yılda ≥ 30 olay varsa Aki-Utsu b ve standart hatası;
  `z = (b_bölge − b)/σ_b`, yoksa 0. Model: `Λ_R0 · exp(β z)`.
- **H5 (biriken yük):** 1900'den beri M≥5,5 depremlerin kırık boyu (Wells & Coppersmith 1994) kadar
  fay boyunca kırdığı varsayılan atomlar için son kırılmadan beri geçen süre × kayma hızı (kırılmamışsa
  1900'den); `z = standartlaştırılmış log(1 + açık_m)`. Model: `Λ_R0 · exp(β z)`.
- β'lar için Gauss öncül N(0, 1). Uydurma: eğitim pencerelerinde en çok olabilirlik.

## 4. Kararlar (donduruldu)

Birincil hedef M≥4,0. Altı birincil test (K1, K2, K3-K6); her biri için α = 0,01 (6 testte toplam yanlış alarm ≤ %6).

- **K1 (küçük parça işe yarıyor mu?):** P_5'in P_20'ye göre olay başına kazancı > 0 ve sınama yılları
  üzerinden blok bootstrap (10.000) %99 güven aralığının alt ucu > 0.
- **K2 (en iyi parça boyu ETAS'ı geçiyor mu?):** Her sınama yılında L, yalnız önceki yılların puanıyla
  seçilir (uyarlamalı P_L*). P_L*'ın R0'a göre kazancı > 0 ve %99 bootstrap alt ucu > 0.
- **K3-K6 (sırasıyla H2, H3, H4, H5):** R0'a göre kazanç > 0, %99 bootstrap alt ucu > 0 **ve** karıştırma testi p < 0,01:
  özellik z, her pencerede parçalar arasında rastgele karıştırılır (H2 için fay ağı yerine rastgele
  karıştırılmış atom sırasıyla uzaklık), 200 kez yeniden uydurulup puanlanır.
- Bir hipotez yalnız bu koşulların hepsini sağlarsa "bu veride destek buldu" denir; yine de doğrulanmış
  sayılmaz (tek bölge, tek dönem). Sağlamıyorsa "desteklenmedi" denir; "çürütüldü" denmez.

İkincil, karar vermeyen çıktılar: M≥3,5 için aynı tablolar; 1 aylık ve 1 yıllık pencere duyarlılığı;
2010-2025 M≥5 depremlerinin (ör. 2019 ve 2025 Silivri) gerçekleştiği atomun, her modelde bir önceki
pencere başındaki sıralaması (şans: ortanca %50). Büyük depremlerin zamanı için bu çalışma bir iddiada
bulunmaz; Marmara'da M≥6,5 sayısı bu sınama için yetersizdir.

## 5. Sapmalar

*Aşağıdakiler 3 Aralık 2026'da, ana sonuçlar görüldükten sonra yazıldı. Hiçbiri karar kurallarını değiştirmez;
yalnız uygulamada yapılan seçimleri ve sayıları açıkça kaydeder.*

1. **Olay sayısı.** Bölüm 0'daki "yüzlerce olay" ifadesi M≥4 için abartılıydı: 2010-2025 sınamasında faya
   ≤ 10 km M≥4 olay sayısı 89 (kutudaki 128 M≥4'ün çoğu; 2003-2025 toplam 102), M≥3,5 için 234.
   Mc_f = 3,1 (2003-2009 yıllık değerler 3,1 / 3,1 / 3,0 / 2,9 / 2,9 / 2,9 / 2,8).
2. **Uydurma yöntemi.** (α, c, p, d0) bir ızgarada (α ∈ {0,8; 1,2; 1,6; 2,0}, c ∈ {0,01; 0,1} gün,
   p ∈ {1,0; 1,15; 1,3}, d0 ∈ {1; 3; 8} km), (μ, K) her ızgara noktasında L-BFGS ile en çok olabilirlikle
   bulundu (profil olabilirlik). Parça modelleri kendi ızgara noktalarını ayrı seçti.
3. **H2-H5 tetiklenme çekirdeği.** H2-H5'te tetiklenme biçimi (α, c, p, d0), o yıl R0'ın seçtiği ızgara
   noktasında sabit tutuldu; yalnız μ, K ve hipotezin kendi parametresi (w ya da β) uyduruldu.
4. **Karıştırma ayrıntıları.** H3-H5: her karıştırmada 10 km parçalar bir permütasyonla eşlendi; her atom,
   eşlendiği parçanın rastgele bir atomunun z değerini aldı (bütün pencerelerde aynı eşleme, zaman yapısı
   korunur). H2: her tetikleyici için "fay boyu uzaklık / düz uzaklık" oranları o tetikleyicinin atomları
   arasında karıştırıldı (uzaklık dağılımı korunur, hangi atomun bağlı olduğu bozulur).
5. **Sonradan eklenen denetimler (karar vermez).** `scripts/ince_parca_ek.py`: R0'a parça modelleriyle aynı
   düzgün taban eklenmiş sürüm (R0_taban), 2 ve 10 km Gauss genişliği, fay boyunca düzgün Poisson ve
   düzgün arka planlı ETAS. Amaç: K2'deki kazancın R0'ın zayıf arka planından mı geldiğini görmek.

---

# Ek deneme 2 (ön kayıt dışı istek, ayrı kurallar): "tutturana kadar ayar ara"

*Yazılış: 3 Aralık 2026, aramanın hiçbir sonucu görülmeden önce. Yukarıdaki K1-K6 kararlarını değiştirmez.*

**İstek (Ulas):** En eski depremden başlayıp sırayla ilerle; bir depremi tutturamazsan geri dönüp o ana kadarki bütün
depremleri tutturan başka bir parametre bileşimi ara; parçaları 1 km'nin altına indir; bütün parametreleri dene.

**Tutturma tanımı.** Model her 3 aylık pencerede her fay noktası (0,5 km atom) için beklenen M≥4 yoğunluğu verir.
Yoğunluk eşiğin üstündeyse o nokta o 3 ay "alarm"dadır. Eşik, eğitim döneminde fay boyu × zamanın **%5'i**
alarmda olacak biçimde seçilir ve sınamada değiştirilmez. Bir deprem, en yakın atomu o pencerede alarmdaysa
"tutturuldu" sayılır. Şansla beklenen tutturma oranı alarm oranıdır (~%5).

**Arama uzayı (sabit, 87.480 bileşim).** Arka plan: 0,5 / 1 / 2 / 5 / 10 / 20 km parça veya 2 / 5 / 10 km
düzleştirme (9); ETAS biçimi α×c×p×d0 (72, ilk turdaki ızgara); tetiklenme/arka plan oranı ρ ∈ {0,1; 0,3; 1; 3; 10}
(göreli; eşik sıralamaya dayandığı için toplam ölçek önemsiz) (5); sessizleşme (H3), b-değeri (H4), biriken yük (H5)
katsayıları her biri {−1, 0, +1} (27). 9 × 72 × 5 × 27 = 87.480.

**Yöntem (adım adım geri dönüşlü arama).** Eğitim: 2003-2019. Depremler sırayla gelir; o ana kadarki depremlerin
en çoğunu tutturan bileşim kullanılır; sıradaki deprem ıskalanırsa geri dönülüp o ana kadarki bütün depremleri
en çok tutturan bileşime geçilir (eşitlikte önce gelen). Her bileşimin tahmini yalnız pencere başından önceki
veriyi kullanır. Ayrıca adım adım "o an seçili bileşimle sıradaki depremi tuttu mu?" kaydı tutulur (bu, aramanın
kendi ileriye dönük başarısıdır).

**Kilitli sınama: 2020-2025.** Bu yıllar aramaya hiç girmez. 2019 sonundaki en iyi bileşim (ve en iyi 10)
eşikleriyle birlikte dondurulur, yalnız 2020-2025'te bir kez puanlanır.

**Ezber denetimi.** Aynı arama 10 sahte katalogda tekrarlanır: her sahte katalogda M≥Mc depremlerin yerleri ve
büyüklükleri korunur, zamanları 1998-2025 içinde rastgele dağıtılır (zaman bilgisi yok edilir). Sahte kataloglarda
eğitimde bulunan "en iyi" tutturma oranı, gerçek katalogdakiyle karşılaştırılır.

**Karar.** Aramayla bulunan bileşim ancak (a) 2020-2025'te tutturma oranı alarm oranından anlamlı yüksekse
(binom, p < 0,01) **ve** (b) aynı alarm oranında, zamanı hiç kullanmayan sabit haritadan (ilk turun 5 km parça
modeli, yalnız arka plan, eğitim sonu sayımlarıyla dondurulmuş) daha çok deprem tutturuyorsa "zaman bilgisi
taşıyor" denir. (b) sağlanmazsa başarı yalnız
"nerede" bilgisidir. Eğitimdeki tutturma oranı başarı sayılmaz (87.480 deneme yapıldı).
