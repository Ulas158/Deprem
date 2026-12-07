# Ön kayıt: Uyarısız gelen "yalnız" ana şoklar (sekizinci tur)

*Yazılış: 7 Aralık 2026, bu turun hiçbir sonucu ve sınav bölgelerinin verisi görülmeden önce.*

## Neden
Tur 7'de haftalık model kilitli ölçütü Kaliforniya'da geçti, ama kazancın çoğu hareketli bölgelerden geldi.
Asıl zor soru: son bir yılda 20 km içinde M≥4 olmamış yerde gelen ana şok ("yalnız ana şok") önceden fark edilebilir mi?

## Düzen
- Hedef: yalnız ana şok = ana şok M≥4 (Gardner-Knopoff), faya ≤ 10 km ve parçanın 20 km çevresinde önceki 365 günde
  M≥4 yok.
- Birim ve ölçüt aynı: 5 km parça × 7 gün, %1 alarm (eşitlikler rastgele bozulur), sabit haritaya karşı McNemar.
- Geliştirme: Türkiye 7 bölge + Yunanistan + İtalya + Kaliforniya (hepsi daha önce görülmüş); eğitim 2003-2019,
  doğrulama 2020-2025; en çok 5 iterasyon (önce: O2 aynen; O2 yalnız-hedefle eğitilmiş; uzun ölçek özellikler
  (son 90/365 gün oranı, b-değeri, yük) ağırlıklı ağaç; doğrusal; karma).
- **Kilitli sınav (hiç kullanılmamış): Intermountain sismik kuşağı (Utah-Idaho-Montana-Wyoming, 37-46 K; 114-108 B)
  ve Güney-orta Alaska (58-63 K; 155-140 B), USGS ComCat, 2010-2025, GEM fayları, yerel izdüşüm.**
- Başarı: iki sınav bölgesi birlikte tek yönlü McNemar p < 0,01 (yalnız ana şoklarda). Ayrıca bütün ana şoklar
  için de sonuç verilir (karar vermez).

## Sapmalar (ilk iterasyon sayıları görüldükten sonra, kilitli sınav verisi indirilmeden/görülmeden önce)
1. Hedef sütunu (y_yalniz) özellik listesine sızmıştı (Y4 296/296, Y5 de etkilendi). Özellik listesinden çıkarıldı.
2. Yalnız ana şok tanımı, alarm anında zaten bilinen bir koşula (son 365 günde 20 km'de M≥4 yok) dayanıyor. Model bu
   koşulu öğrenip alarmı yalnız uygun birimlere verebiliyor, sabit harita veremiyor; bu adil değil. Düzeltme: yalnız
   hedefte iki model de yalnız uygun birimler arasında %1 alarm verir. Bütün iterasyonlar yeniden puanlandı.
