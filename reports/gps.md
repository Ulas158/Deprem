# GPS gerilme verisinin fay parçası tahminine eklenmesi (dördüncü tur)

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Ön kayıt: `docs/onkayit_gps.md`.
> Kod: `scripts/gps_ozellik.py`, `scripts/gps_panel.py`, `scripts/gps_iterasyon.py`. Tablolar: `reports/tables/gps/`.

## Kısa özet (sade dille)
- NGL'den 270 GPS istasyonunun günlük konumları indirildi; her ay başı için istasyon hızı ve son bir yıldaki
  "olağan dışı" hareket (geçici sinyal) hesaplandı; her 5 km fay parçasına gerinim hızı, değişimi ve yakındaki
  geçici sinyaller eklendi. Not: NGL'de Türkiye istasyonlarının 2017-2022 verisi büyük ölçüde yok; parça-ayların
  ancak ~%30'unda GPS bilgisi var.
- Geliştirme (Marmara, KAF orta, Ege; doğrulama 2020-2025, 70 ana şok): en iyi GPS'li model 21, GPS'siz 19,
  sabit harita 19 tutturdu. Ölçüt sağlanmadı (p = 0,36).
- **Kilitli sınav (Doğu Anadolu Fay Zonu + Van-Kars, 2012-2025, 111 ana şok):** GPS'li model 26, GPS'siz model 26,
  sabit harita 31. **GPS hiçbir ana şoku fazladan tutturmadı; ölçüt sağlanmadı.**

## Doğrulama (geliştirme bölgeleri, 2020-2025, eşit %5 alarm)
| iterasyon | tuttu / 70 | sabit | GPS'siz | McNemar p (sabite karşı) |
|:--|--:|--:|--:|--:|
| G0 GPS'siz | 19 | 19 | — | 0,66 |
| G1 ağaç + GPS | **21** | 19 | 19 | 0,36 |
| G2 doğrusal + GPS | 15 | 19 | 19 | 0,95 |
| G3 sabit + GPS | 19 | 19 | 19 | 0,75 |
| G4 ağaç + GPS, bütün M≥4 ile | 14 | 19 | 19 | 0,99 |
| G5 yalnız geçici GPS | 20 | 19 | 19 | 0,50 |

## Kilitli sınav (G1)
| bölge | ana şok | GPS'li | GPS'siz | sabit | McNemar p |
|:--|--:|--:|--:|--:|--:|
| Doğu Anadolu Fay Zonu | 67 | 15 | 15 | 15 | 0,64 |
| Van-Kars | 44 | 12 | 12 | 17 | 1,00 |
| toplam | 111 | 26 | 26 | 31 | 0,94 |
