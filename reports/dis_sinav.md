# Haftalık öncü modelinin Türkiye dışında sınanması (altıncı ve yedinci tur)

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Ön kayıtlar: `docs/onkayit_dis_sinav.md`,
> `docs/onkayit_kaliforniya.md`. Kod: `scripts/oncul.py`, `scripts/dis_katalog.py`. Tablolar: `reports/tables/dis_sinav/`.

## Kısa özet (sade dille)
- Tur 5'teki haftalık model (O2) **hiç değiştirilmeden**, yalnız Türkiye verisiyle eğitilip üç ülkede sınandı.
  Kural: fay 5 km parça × 1 hafta, parça-haftaların %1'ine alarm, hedef ana şok M≥4; karşı model "geçmişte nerede
  deprem olmuş" sabit haritası.
- **Kaliforniya (önceden kayda geçirilmiş son sınav): ölçüt geçildi.** 237 ana şoktan 56'sı alarm altında geldi;
  sabit harita 34'ünü yakaladı. Modelin tek başına yakaladığı 23, sabitin tek başına yakaladığı 1 (p = 0,0000015).
  Model yalnız artçı yoğunluğuna (ETAS) dayalı alarmı da geçti (56'ya 31).
- Yunanistan 18'e 13, İtalya 10'a 3 (aynı yönde, eşiğin altında). Bütün yeni bölgelerde yön aynı.
- **Ama bu "ilk büyük depremi önceden bilmek" değil.** Sonradan yapılan denetim (karar vermez): son bir yılda
  20 km içinde M≥4 olmamış "yalnız" ana şoklarda Kaliforniya'da kazanç 15'e 9'a düşüyor (p = 0,035); son 30 günde
  hiç küçük deprem olmayanlarda 22'ye 17 (p = 0,06). Kazancın çoğu, etkinliğin sürdüğü yerlerde gelen ana şoklardan
  (öncü kümeler, sürüler, uzun süren artçı bölgeleri) geliyor.
- Sonuç: haftalık alarm, ana şokların bir kısmının **ne zaman** geleceği hakkında sabit haritadan daha fazla bilgi
  taşıyor ve bu Kaliforniya'da güçlü biçimde tekrar edildi. Ana şokların dörtte üçü uyarısız geliyor; sessiz bölgede
  başlayan depremler için kazanç zayıf. Doğrulanmış sayılmaz; canlı kayda alınmalı.

| sınav | ana şok | model | sabit harita | yalnız model / yalnız sabit | McNemar p |
|:--|--:|--:|--:|:--|--:|
| Orta Anadolu (tur 5, kilitli) | 28 | 8 | 3 | 5 / 0 | 0,031 |
| Akdeniz (tur 5, tekrar) | 21 | 2 | 3 | 1 / 2 | 0,88 |
| Yunanistan (tur 6) | 303 | 18 | 13 | 17 / 12 | 0,23 |
| İtalya (tur 6) | 176 | 10 | 3 | 9 / 2 | 0,033 |
| **Kaliforniya (tur 7, ön kayıtlı son sınav)** | 237 | **56** | 34 | **23 / 1** | **0,0000015** |

Notlar: Yunanistan ve İtalya'da harita izdüşümü Marmara merkezli kaldı (uzaklıklarda ~%2-3 hata); Kaliforniya'da
yerel izdüşüm kullanıldı. Faylar GEM veritabanından; katalog Yunanistan/İtalya için EMSC, Kaliforniya için USGS.
