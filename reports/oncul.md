# Haftalık alarm ve öncü örüntüsü (beşinci tur, mantık güncellemesi)

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Ön kayıt: `docs/onkayit_oncul.md` (sapma ve ek dahil).
> Kod: `scripts/oncul.py`. Tablolar: `reports/tables/oncul/`.

## Kısa özet (sade dille)
- Mantık değişti: aylık yerine **haftalık** alarm; alarm, parçanın çevresindeki son 1-30 günlük küçük depremlere
  (sayı, hızlanma, en büyük büyüklük) bakıyor. Alarm payı parça-haftaların %1'i. Hedef yine ana şok M≥4.
- Geliştirmede (Marmara, KAF orta, Ege; 2020-2025, 70 ana şok) kısa süreli ağaç modeli 10 ana şok tutturdu, sabit
  harita 3 (p = 0,03): ilk kez doğrulama ölçütünü geçen model.
- **Kilitli sınav (hiç kullanılmamış Orta Anadolu, 2005-2025):** 28 ana şoktan 8'i (sabit harita 3). Yön doğru ama
  ölçüt p < 0,01 iken p = 0,031; **geçmedi**.
- Model hiç değiştirilmeden iki yeni bölgede daha sınandı: Akdeniz kıyısı 21 ana şoktan 2 (sabit 3); Karadeniz'de
  ana şok yok. Üç yeni bölge birlikte: modelin tek başına tutturduğu 6, sabitin tek başına tutturduğu 2 (p = 0,14).
- Tutturulan ana şokların hemen hepsinden önceki 30 günde çevrede küçük depremler vardı; ana şokların çoğu (Orta
  Anadolu'da 28'in 20'si) hiçbir küçük öncü olmadan geldi. Bu tür sessiz başlayan depremleri bu veri öngöremiyor.
- **Sonuç: umut verici bir eğilim, ama kanıt değil.**

| bölge (sınav) | ana şok | model | sabit | yalnız model / yalnız sabit | McNemar p |
|:--|--:|--:|--:|:--|--:|
| Orta Anadolu (kilitli, yeni) | 28 | 8 | 3 | 5 / 0 | 0,031 |
| Akdeniz-Güneybatı (yeni) | 21 | 2 | 3 | 1 / 2 | 0,88 |
| Karadeniz (yeni) | 0 | — | — | — | — |
| Doğu Anadolu Fay Zonu (daha önce görülmüş) | 74 | 6 | 2 | 6 / 2 | 0,14 |
| Van-Kars (daha önce görülmüş) | 50 | 8 | 10 | 3 / 5 | 0,86 |
