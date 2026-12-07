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

## Sapmalar
1. (7 Aralık 2026, ilk iterasyon sonucu görüldükten sonra, kilitli sınavdan önce) Doğrusal model (O1) bütün
   parça-haftalara aynı değeri verdi; eşik eşit değerlerde bütün birimleri alarma soktu (alarm %100, "70/70" sahte
   başarı). Düzeltme: alarm sıralaması eşitlikleri rastgele bozar, böylece alarm payı her zaman tam %1'dir
   (sabit tahmin şans düzeyinde kalır). Bütün iterasyonlar bu düzeltmeyle baştan puanlandı.

## Ek: tekrar sınavı (7 Aralık 2026, kilitli sınav sonucu görüldükten sonra, yeni bölge sonuçlarından önce)
O2 Orta Anadolu'da 8/28 ana şok tutturdu (sabit harita 3/28), ama McNemar p = 0,031 ölçütü (p < 0,01) geçmedi.
Model **hiç değiştirilmeden** projede hiç kullanılmamış iki bölgede daha sınanır: Akdeniz kıyısı-Güneybatı
(35,5-37,0 K; 27,0-36,0 D) ve Karadeniz (41,2-42,5 K; 26,0-42,0 D), 2005-2025. Ölçüt aynı; üç yeni bölgenin
(Orta Anadolu dahil) birleşik McNemar testi de p < 0,01 ile raporlanır.
