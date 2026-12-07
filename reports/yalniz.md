# Uyarısız gelen "yalnız" ana şoklar (sekizinci tur)

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Ön kayıt: `docs/onkayit_yalniz.md` (iki sapma dahil).
> Kod: `scripts/oncul.py` (iterasyon8, sinav8). Tablolar: `reports/tables/yalniz/`.

## Kısa özet (sade dille)
- Hedef: son bir yılda 20 km çevresinde M≥4 olmamış yerde gelen ana şok (M≥4). Alarm, iki model için de yalnız bu
  koşulu sağlayan parça-haftalar arasında %1.
- Geliştirme sırasında iki hata yakalanıp kilitli sınavdan önce düzeltildi (hedefin özelliklere sızması; sabit
  haritanın uygunsuz birimlere alarm vermek zorunda kalması).
- Doğrulama (Türkiye, Yunanistan, İtalya, Kaliforniya; 2020-2025; 296 yalnız ana şok): en iyisi değiştirilmemiş
  haftalık model, 41'e 17 (p = 0,00002). Ancak bu bölgeler daha önce görülmüştü.
- **Kilitli sınav (Utah-Montana kuşağı ve güney-orta Alaska, 2010-2025): yalnız 25 yalnız ana şok; model 2, sabit
  harita 3. Ölçüt sağlanmadı.** Sınav küçük kaldı (GEM fay izlerine 10 km içinde az deprem); "işe yaramıyor" da
  "işe yarıyor" da denemez.

| | yalnız ana şok | model | sabit | yalnız model / yalnız sabit | p |
|:--|--:|--:|--:|:--|--:|
| doğrulama (görülmüş bölgeler) | 296 | 41 | 17 | 29 / 5 | 0,00002 |
| Intermountain (kilitli) | 4 | 2 | 1 | 1 / 0 | 0,50 |
| Alaska (kilitli) | 21 | 0 | 2 | 0 / 2 | 1,00 |
