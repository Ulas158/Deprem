# GPS sinyalleri Marmara'da M≥4 depremlerin zamanı hakkında bilgi taşıyor mu?

*4 Aralık 2026. Ön kayıt: [`docs/onkayit_gps_zaman.md`](../docs/onkayit_gps_zaman.md) (sapma 1 ve 2 dahil,
hepsi sonuçlardan önce işlendi). Kod: `src/deprem/gps_zaman.py`, `scripts/gps_zaman.py`.
Sayılar: `reports/gps_zaman/`.*

## Kısa sonuç

- **Birincil sonuç olumsuz.** Kilitli sınamada (2012-2016, 19 deprem) depremlerin yalnız 3'ü GPS
  indeksinin en yüksek %10'luk günlerine düştü (şansta beklenen 1,9). Kazanç 1,6, kaydırma p = 0,22.
  Eşik p < 0,025 idi. **GPS yavaş kayma sinyali, M≥4 depremlerin gününü şanstan iyi göstermedi.**
- **Fay iki yanı kayma açığı (S2): yetersiz veri.** Fay parçasına 30 km içinde ve GPS'i olan yalnız
  6 deprem var (kural: en az 10).
- **İlk ön kayıttaki 2017-2026 sınaması yapılamadı:** Nevada Geodetic Lab'daki açık Marmara GPS'i
  2016'dan sonra neredeyse yok (48 hedef depremden yalnız 2'sinde geçerli GPS).
- **Yöntem kör değil.** Gerçek kayıtlara yapay yavaş kayma eklendiğinde, 30 günde 4 mm'lik bir
  kayma %98, 2 mm'lik %72 oranında en yüksek %10'da yakalandı. Yani deprem öncesi ≥ 4 mm'lik
  yavaş kayma olsaydı büyük olasılıkla görülürdü; M≥4 depremlerden önce böyle bir şey düzenli olarak yok.
- **Zayıf ipucu (karar vermez):** ikincil ölçü olan ortalama sıra 0,65 (şansta 0,50; kaydırma
  p = 0,0005). Ama bu neredeyse tamamen 2015 depremlerinden geliyor: 2015 çıkarılınca 0,57, p = 0,16.
  2015'te NGL'deki istasyon sayısı azalıyordu; ağ değişimi gibi bir yan etki dışlanmadı.
  Ancak yeni, görülmemiş veriyle ve ön kayıtla sınanırsa anlam taşıyabilir.

## Veri

| | |
|---|---|
| GPS | Nevada Geodetic Laboratory, IGS20, Avrasya sabit, günlük; 39,3-41,8 K, 25,5-31,5 D; 75 istasyon, 64'ü kullanılabilir |
| Katalog | USGS + EMSC + AFAD (ISC) birleşik, M≥3 Gardner-Knopoff ayıklama; hedef: 39,5-41,5 K, 25,5-31,0 D, ≤ 40 km, bağımsız M≥4 |
| Kapsam | 2011-2015 yoğun (13-22 istasyon-yıl geçerli sinyal), 2016-2021 boş, 2022-2026 çok seyrek |

TUSAGA-Aktif'in kendi arşivi açık değil; NGL'deki kopya 2015 sonunda büyük ölçüde kesiliyor.

## Yöntem (özet)

1. Her istasyonun uzun dönem hareketi (hız + mevsim + bilinen adımlar) yalnız geçmiş 4 yılla, 30
   günde bir yeniden uydurulur; artık = ölçülen − beklenen. Adımdan sonraki 90 gün atılır.
2. Bölge genelindeki ortak hata (günlük ortanca) çıkarılır.
3. Son 60 günün artık eğimi = geçici hız; istasyonun kendi geçmişine göre z-puanı.
4. **S1:** depreme 75 km içindeki istasyonların z ortalaması. **S2:** 9 Marmara fay parçasının iki yanı
   arasındaki faya paralel geçici hız farkının |z|'si.
5. Her deprem için deprem günündeki (veri bir gün öncesine kadar) değerin aynı yerin diğer
   günleri arasındaki sırası. Şansta bu sıra tekdüzedir.
6. p değeri: tüm deprem günlerini birlikte rastgele kaydırma (2000 tekrar).

## Sonuçlar

### Kilitli sınama 2012-2016 (birincil)

| sinyal | geçerli deprem | en yüksek %10'da | kazanç | kaydırma p | binom p | ort. sıra | karar |
|---|---|---|---|---|---|---|---|
| S1 yavaş kayma | 19 | 3 | 1,58 | 0,223 | 0,295 | 0,649 | şanstan farklı değil |
| S2 kayma açığı | 6 | 1 | 1,67 | 0,332 | 0,469 | 0,596 | yetersiz veri |
| S1, son 30 günün en yükseği (ikincil) | 19 | 2 | 1,05 | 0,467 | | 0,587 | |
| S1, yalnız M≥4,5 (ikincil) | 8 | 2 | 2,50 | 0,166 | | 0,652 | |

Deprem deprem tablo: `reports/gps_zaman/depremler_sinav.csv`.

### Diğer dönemler

| dönem | hedef deprem | S1 geçerli | sonuç |
|---|---|---|---|
| 2009-2011 (ayar) | 16 | 3 | yetersiz (sinyal 2011 ortasında başlıyor) |
| 2017-2026 (ilk ön kayıt) | 48 | 2 | yetersiz veri |

### Duyarlılık: yapay yavaş kayma

200 rastgele yer ve gün (2009-2016), 75 km içindeki istasyonlara 30 günde doğrusal artan yatay kayma.

| kayma büyüklüğü | en yüksek %10'da yakalanma |
|---|---|
| 2 mm | %72 |
| 4 mm | %98 |
| 8 mm | %99,5 |

### Keşif: farklı uyarı süreleri (sınamadan sonra; karar vermez)

Ulas'ın "zamanı tutturalım" isteği üzerine, depremden önceki 1, 7, 14, 30, 60, 90 günün en yüksek
ya da ortalama değeri denendi (`reports/gps_zaman/kesif_uyari_suresi.csv`). 11 denemenin en iyisi
(son 14 günün ortalaması: 19 depremden 4'ü, kazanç 2,1, p = 0,041) çoklu deneme düzeltmesinden
sonra anlamlı değil ve 2009-2016'nın tamamında zayıflıyor (p = 0,10). Hiçbir uyarı süresi tutarlı
biçimde öne çıkmadı.

## Yorum

- Bu veriyle, GPS'te görülebilen büyüklükte (birkaç mm) bir yavaş kaymanın Marmara'daki M≥4
  depremlerden önce düzenli olarak ortaya çıktığına dair kanıt yok. Bu, literatürle uyumlu:
  M4-5 depremlerin hazırlık deformasyonu, yüzeyde 20-50 km aralıklı istasyonların ölçebileceğinden
  çok küçüktür.
- Asıl sınır veri: Marmara'nın 2016 sonrası sürekli GPS kaydı açık arşivde yok. TUSAGA-Aktif
  (Harita Genel Müdürlüğü) arşivi araştırma başvurusu ile alınabilirse, 2016-2026 dönemi bu
  çalışmadaki ipucunu sınamak için kullanılabilir. Ön kayıt kuralları hazır; yalnız veri eksik.
- Hiçbir sonuç deprem tahmini değildir.
