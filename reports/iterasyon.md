# "Doğru tahmin edene kadar" iterasyon (üçüncü tur)

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Ön kayıt: `docs/onkayit_iterasyon.md` (sapma 1 dahil).
> Kod: `src/deprem/iterasyon.py`, `scripts/iterasyon.py`. Tablolar: `reports/tables/iterasyon/`.

## Kısa özet (sade dille)
- Ölçüt (önceden kilitlendi): fay 5 km parça × 1 ay; her ay parça-ayların %5'ine alarm; hedef **ana şok** M≥4
  (artçılar hariç). Model, zamanı hiç kullanmayan sabit haritadan (yalnız "geçmişte nerede deprem olmuş")
  anlamlı derecede çok ana şok tutturursa "zaman bilgisi var" denecekti.
- Marmara'da 8 farklı fikir denendi (ETAS, son 7/30/90/365 günün hareketlenme/sessizleşmesi, çevredeki son büyük
  deprem, b-değeri, biriken yük, doğrusal model, karar ağaçları, karma). **Hiçbiri doğrulamada ölçütü geçmedi.**
  En iyisi 2016-2025'teki 25 ana şoktan 9'unu tutturdu, sabit harita 7'sini (fark şansla açıklanabilir, p = 0,36).
- Bu model donduruldu ve hiç görülmemiş üç bölgede bir kez sınandı. **Ana şoklarda üç bölgede de sabit haritadan
  kötü:** Ege 22/105 (sabit 33), Doğu Anadolu 13/74 (17), KAF orta 5/40 (8).
- Artçılar dahil bütün M≥4'te Ege'de model daha iyi (198/391, sabit 169; p = 0,009): bu, "deprem depremi doğurur"
  etkisidir (ETAS), ilk depremi önceden bilmek değildir.
- **Sonuç: doğru tahmin edilemedi.** Mevcut katalog verisiyle bir sonraki ana şokun zamanı, yerin geçmiş
  etkinliğinden öte bir bilgiyle öngörülemiyor.

## Doğrulama (Marmara 2016-2025, 25 ana şok, eşit %5 alarm)
| iterasyon | model tuttu | sabit harita tuttu | yalnız model / yalnız sabit | McNemar p |
|:--|--:|--:|:--|--:|
| I1 ETAS + sabit | 8 | 7 | 1 / 0 | 0,50 |
| I2 doğrusal, bütün özellikler | 5 | 7 | 1 / 3 | 0,94 |
| I3 karar ağacı | 2 | 7 | 1 / 6 | 0,99 |
| I4 ağaç, bütün M≥4 ile eğitim | 1 | 7 | 0 / 6 | 1,00 |
| I5 doğrusal, bütün M≥4 ile | 8 | 7 | 2 / 1 | 0,50 |
| I6 sığ, düzenlileştirilmiş ağaç | **9** | 7 | 5 / 3 | 0,36 |
| I7 karma | 6 | 7 | 2 / 3 | 0,81 |
| I8 zaman özellikleri + sabit | 8 | 7 | 2 / 1 | 0,50 |

## Kilitli sınav (I6, Marmara'nın tamamıyla eğitilip donduruldu; 2010-2025)
| bölge | ana şok | model | sabit | McNemar p | bütün M≥4: model / sabit |
|:--|--:|--:|--:|--:|:--|
| Batı Anadolu-Ege | 105 | 22 | 33 | 0,98 | 198 / 169 (p = 0,009) |
| Doğu Anadolu Fay Zonu | 74 | 13 | 17 | 0,87 | 152 / 153 |
| KAF orta | 40 | 5 | 8 | 0,91 | 8 / 18 |

Kilitli bölgeler artık görüldü; bundan sonra aynı bölgelerde yapılacak ayar yeni bir sınav sayılamaz.
Gerçek bir sonraki adım ancak yeni tür veri (ör. GPS/InSAR ile parça başına gerilme birikimi) ya da ileriye dönük
canlı kayıtla mümkündür.
