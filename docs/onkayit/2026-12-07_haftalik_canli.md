# Ön kayıt: Haftalık öncü modelinin Türkiye canlı kaydı

*Yazılış: 7 Aralık 2026, ilk canlı pencereden (9 Aralık 2026) önce.*

## Model (donduruldu)
Tur 5'in O2 modeli (`scripts/oncul.py`), Türkiye'nin yedi bölgesiyle 2003-2025 eğitildi ve `forecasts/haftalik/model.pkl`
olarak donduruldu. Bu model Kaliforniya'da ön kayıtlı sınavı geçti (`reports/dis_sinav.md`). Değiştirilmeyecek.

## Kayıt
- Her 7 günlük pencere (2003-01-01'den itibaren 7 günlük adımlar; ilki 2026-12-09) başlamadan önce
  `forecasts/haftalik/tahmin/<pencere_bas>.csv` yazılır: Türkiye'deki 5.667 fay parçasının (5 km, TDFH 2026) skoru,
  model alarmı ve sabit harita alarmı. Alarm eşikleri donmuş: 2010-2025 Türkiye parça-haftalarının %1'i.
- Commit zamanı, tahminin pencereden önce verildiğinin kanıtıdır. Yazılmış tahminler değiştirilmez.
- Katalog: dondurulmuş geçmiş (M≥3,0) + her çalıştırmada son 60 günün EMSC ve son 14 günün AFAD kaydı.

## Değerlendirme
- Hedef: ana şok M≥4 (Gardner-Knopoff), derinlik ≤ 40 km, bir parça merkezine ≤ 10 km.
- Ölçüt: modelin alarmlı parçalarına düşen ana şoklar ile sabit harita alarmlılarına düşenler karşılaştırılır
  (tek yönlü McNemar, p < 0,01), alarm payları raporlanır.
- Ara değerlendirme 2027-06-09, asıl değerlendirme 2027-12-08 (52 pencere); ana şok sayısı 30'dan azsa 2028-12'ye uzar.
- Hiçbir alarm deprem uyarısı değildir; kamuya duyurulmaz.
