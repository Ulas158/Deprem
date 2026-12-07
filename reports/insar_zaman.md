# Uydu radarı (InSAR) yer hareketi Marmara'da M≥4 depremlerin zamanı hakkında bilgi taşıyor mu?

*7 Aralık 2026. Ön kayıt: [`docs/onkayit_insar_zaman.md`](../docs/onkayit_insar_zaman.md) (veri
indirilmeden önce işlendi; sapma 1 sonuçlardan önce). Kod: `src/deprem/insar_zaman.py`,
`scripts/insar_indir.py`, `scripts/insar_zaman.py`. Sayılar: `reports/insar_zaman/`.*

## Kısa sonuç

- **Kilitli sınama olumsuz.** 2020-2025'te 31 bağımsız M≥4 depremin yalnız 2'si InSAR indeksinin
  en yüksek %10'luk günlerine düştü (şansta 3,1). Kazanç 0,65, kaydırma p = 0,85.
  **Şanstan farklı değil.**
- **GPS'teki zayıf ipucu tekrarlanmadı.** GPS çalışmasında 2015'e bağlı görünen "ortalama sıra
  yüksek" ipucu burada yok: ortalama sıra 0,48 (şansta 0,50), p = 0,64.
- **2025-04-23 Silivri açıkları M6,2:** depremden önceki gün indeks o yerin olağan günlerinin
  alt %13'ündeydi, yani olağan dışı bir şey yok. (Deprem denizde; ölçüm en yakın karalardan.)
- **Ama yöntem büyük ölçüde kör.** Gerçek görüntülere eklenen yapay yavaş kayma 5-20 mm iken
  yalnız şans düzeyinde (%10-13), 50 mm iken %26 yakalandı. Atmosfer gürültüsü 60 günlük hızda
  ~40-100 mm/yıl. Yani bu olumsuz sonuç "depremden önce yavaş kayma yok" demek değildir;
  "açık InSAR ile bu ölçekte görülemez" demektir. GPS ise 4 mm'yi %98 görüyordu.

## Veri

| | |
|---|---|
| InSAR | COMET LiCSAR, Sentinel-1, inen yörünge çerçeveleri 036D_04976 (batı-orta Marmara) ve 138D_04954 (doğu Marmara); ≤ 48 gün aralıklı 3.091 girişim görüntüsü, 2.921'i kalite eşiğini geçti |
| Kaynak | 2024-2025: JASMIN açık deposu; 2015-2023: CEDA arşivi |
| Izgara | 0,02° (~2 km) bloklar; 10.339 + 8.045 kara bloğu |
| Kapsam | 2017-2025 her yıl karaların %75-100'ü geçerli indeks |
| Katalog | GPS çalışmasıyla aynı: USGS + EMSC + AFAD, bağımsız M≥4, 39,5-41,5 K, 25,5-31,0 D |

## Yöntem (özet)

Her girişim görüntüsünden düzlem ve yükseklik etkisi (yörünge hatası, tabakalı atmosfer)
çıkarılır. t günü için son 60 günde tamamen kalan görüntülerden hız, önceki 3 yılın hızından
çıkarılır (geçici hız); bu değerin o bloğun kendi geçmişine göre z-puanı alınır. İndeks: depreme
30 km içindeki blokların ortalaması. Test GPS çalışmasıyla aynı: deprem gününün aynı yerin diğer
günleri arasındaki sırası, deprem günlerinin topluca kaydırılmasıyla p.

## Sonuçlar

| dönem | deprem | en yüksek %10'da | kazanç | kaydırma p | ort. sıra | karar |
|---|---|---|---|---|---|---|
| 2017-2019 (ayar) | 14 | 2 | 1,43 | 0,48 | 0,40 | (karar vermez) |
| **2020-2025 (kilitli)** | **31** | **2** | **0,65** | **0,85** | **0,48** | **şanstan farklı değil** |
| 2020-2025, son 30 günün en yükseği (ikincil) | 31 | 0 | 0 | 1,00 | 0,42 | |
| 2020-2025, yalnız M≥4,5 (ikincil) | 9 | 0 | 0 | 1,00 | 0,47 | |

Deprem deprem tablo: `reports/insar_zaman/depremler_sinav.csv`.

### Duyarlılık: yapay yavaş kayma (2017-2019, 197 deneme)

| merkezdeki kayma (30 günde, σ = 10 km) | en yüksek %10'da yakalanma |
|---|---|
| 5 mm | %10 (şans düzeyi) |
| 10 mm | %11 |
| 20 mm | %13 |
| 50 mm (ön kayıt dışı, bilgi için) | %26 |

## Yorum

- İki bağımsız veri türü (GPS 2012-2016, InSAR 2020-2025) Marmara'da M≥4 depremlerin gününü şanstan
  iyi göstermedi.
- GPS duyarlıydı ama 2016 sonrası verisi yok; InSAR'ın verisi var ama duyarlı değil. Zaman
  tahmini için gereken, sürekli ve mm duyarlı ölçüm (yoğun GPS, kuyu gerinimi) 2016 sonrası
  Marmara için açık arşivde yok.
- InSAR'ı daha duyarlı yapmak mümkün (atmosfer modeli GACOS, çok çerçeve birleştirme, daha
  uzun pencere), ama 50 mm'de bile %26 olan duyarlılığın M4 öncesi beklenen mm altı sinyale
  inmesi beklenmez. Bu yol zaman tahmini için verimli görünmüyor.
- Hiçbir sonuç deprem tahmini değildir.
