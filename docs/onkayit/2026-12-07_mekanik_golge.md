# Ön kayıt: Mekanik gölge modelin canlı kaydı

*Yazılış: 7 Aralık 2026, gölge modelin ilk penceresinden (9 Aralık 2026) önce.*

- Gölge model (B): tur 13'ün O2 + mekanik gerilme modeli (`docs/onkayit_mekanik_haftalik.md`), 2003-2025 Türkiye
  verisiyle eğitilip `forecasts/haftalik/mekanik/model.pkl` olarak donduruldu. Eşik: 2010-2025 parça-haftalarının %1'i.
- Her pencere için `forecasts/haftalik/tahmin_mekanik/<pencere_bas>.csv` ana modelin (A) dosyasıyla aynı çalıştırmada yazılır.
  A'nın kaydı, modeli ve eşikleri değişmez; gölge modelin hatası A'yı etkilemez.
- Değerlendirme A ile aynı tarihlerde (ara 2027-06-09, asıl 2027-12-08) ve aynı hedefle (M≥4 ana şok, ≤ 10 km):
  B'nin yakaladığı ana şoklar A'nınkilerle karşılaştırılır (tek yönlü McNemar, p < 0,01). Ancak bu sağlanırsa
  "mekanik gerilme canlı kayıtta katkı yaptı" denir.
- Not: tarihsel sınavda (2017-2025) B geçemedi (22'ye 23). Gölge kayıt, bu sonucu ileriye dönük veriyle yeniden sınamak içindir.
