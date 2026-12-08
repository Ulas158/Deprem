# Havuzlanmış eğitimle haftalık öncü modeli (onuncu tur)

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Ön kayıt: `docs/onkayit_havuz.md`. Kod: `scripts/oncul.py` (sinav10).

## Kısa özet (sade dille)
- Haftalık model dört ülkenin (Türkiye, Yunanistan, İtalya, Kaliforniya) verisiyle birlikte eğitildi ve hiç
  kullanılmamış İran, Kafkasya ve Balkanlar'da sınandı (2010-2025, 725 ana şok M≥4).
- **Hiçbir karar sağlanmadı.** Havuzlanmış model 46, Türkiye-yalnız model 51, sabit harita 52 ana şok yakaladı.
  İran'da (621 ana şok) iki model de sabit haritadan kötü; Balkanlar'da modeller önde ama olay az.
- Kaliforniya'daki başarı burada tekrar etmedi. Olası neden: İran ve Kafkasya'da kataloğa giren küçük deprem sayısı
  çok daha az (EMSC'de M≥3,1 tam değil); model küçük depremlere dayandığı için bu bölgelerde "kör" kalıyor. Bu bir
  açıklama önerisidir, sınanmadı.

| bölge | ana şok | havuz | Türkiye-yalnız | sabit |
|:--|--:|--:|--:|--:|
| İran | 621 | 37 | 41 | 47 |
| Kafkasya | 56 | 4 | 4 | 4 |
| Balkanlar | 48 | 5 | 6 | 1 |
| McNemar (yalnız biri / yalnız diğeri) | | havuz-sabit 13/19 (p = 0,89) | Türkiye-sabit 14/15 (p = 0,64) | havuz-Türkiye 2/7 |
