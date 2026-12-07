# Ön kayıt: Haftalık alarm ve öncü deprem örüntüsü (beşinci tur, mantık güncellemesi)

*Yazılış: 7 Aralık 2026, bu turun hiçbir sonucu görülmeden önce. Tur 4 (GPS) kilitli sınavda başarısız olduğu için,
Ulas'ın talimatıyla (tıkanınca kendiliğinden yeni veri ya da mantık ekle) başlatıldı.*

## Mantık değişikliği
Önceki turlar 1-3 aylık pencerelerle "hangi parça bu ay?" diye soruyordu. Ana şokların bir kısmından önce günler
içinde küçük depremler (öncüler) olur. Bu tur pencereyi **7 güne** indirir ve alarmı küçük depremlerin son
günlerdeki örüntüsüne bağlar: son 1/3/7/30 günde parçada ve 20 km çevresinde sayı, hızlanma, en büyük büyüklük,
uzun döneme oran, b-değeri, ETAS yoğunluğu.

## Ölçüt (üçüncü turla aynı biçim)
5 km parça × 7 gün; hedef ana şok M≥4 (Gardner-Knopoff), faya ≤ 10 km. Alarm payı **%1** (haftalık birimde
%5 çok geniş olur; tek ve önceden belirlenmiş değer). Eşik, değerlendirilen dönemin kendi skorlarından. Karşılaştırma
sabit harita (aynı %1). Başarı: kilitli sınavda tek yönlü McNemar p < 0,01 ve binom p < 0,01.

## Bölümler
- Geliştirme: Marmara, KAF orta, Batı Anadolu-Ege; eğitim 2003-2019, doğrulama 2020-2025. En çok 6 iterasyon.
- **Kilitli sınav: Orta Anadolu (37,0-40,0 K; 30,5-35,8 D), 2005-2025** — bu projede hiç kullanılmadı.
  İkincil (daha önce başka turlarda görülmüş): Doğu Anadolu Fay Zonu ve Van-Kars.
