# Ön kayıt: GPS gerilme verisinin fay parçası tahminine eklenmesi (dördüncü tur)

*Yazılış: 7 Aralık 2026, GPS verisi indirilmeden ve hiçbir sonuç görülmeden önce. İstek (Ulas): yeni veri olarak
GPS ile gerilme ekle; tıkanınca kendiliğinden başka veri/yöntem ekleyip devam et.*

## Veri
- NGL (Nevada Geodetic Lab) günlük GNSS zaman serileri, Avrasya sabit çerçevesi; Türkiye + 0,5° içinde en az 2,5 yıllık
  276 istasyon (çoğu 2009'da başlıyor). Özellikler yalnız ay başından önceki günlük konumlardan.
- İstasyon özellikleri (`deprem.observations.gnss.station_year_features`, her ay başı için): son 5 yılın hızı;
  geçici sinyal = son 1 yılın hızı − önceki dönemin hızı ve gürültüye oranı (tr_z).
- Parça özellikleri: parçanın merkezinde gerinim hızı (ikinci değişmez, en büyük kesme, hacim değişimi;
  Gauss 40 km); 75 km içindeki istasyonlarda en büyük tr_z ve ortanca geçici hız; ayrıca gerinim hızının
  12 ay önceki değerine göre değişimi.

## Bölümler (kilitli)
- Geliştirme: Marmara, KAF orta, Batı Anadolu-Ege; eğitim 2012-2019, doğrulama 2020-2025.
- **Kilitli sınav:** Doğu Anadolu Fay Zonu ve Doğu Anadolu platosu (Van-Kars), 2012-2025. (Doğu Anadolu Fay Zonu
  üçüncü turda yalnız GPS'siz temel modelle bir kez sınanmıştı; GPS etkisi orada hiç ölçülmedi. Van-Kars hiç kullanılmadı.)

## Ölçüt (üçüncü turla aynı)
5 km parça × 1 ay; hedef ana şok M≥4 (Gardner-Knopoff), faya ≤ 10 km; değerlendirilen dönemin kendi skorlarından
%5 alarm; sabit harita (yalnız geçmiş etkinlik) ile McNemar. Başarı: kilitli sınavda GPS'li model sabit haritayı
tek yönlü McNemar p < 0,01 ile geçer ve tutturma şanstan anlamlı yüksektir (binom p < 0,01). Ayrıca GPS'li model
GPS'siz aynı modelle karşılaştırılır (GPS'in kendi katkısı).

## İterasyon
Geliştirme verisinde en çok 6 iterasyon (GPS özelliklerinin doğrusal/ağaç modellerle farklı birleşimleri);
doğrulamada en iyi olan dondurulup kilitli sınava bir kez girer. Tıkanırsa (kilitli sınavda başarı yoksa)
bir sonraki tur başka bir veri türüyle, yeni bir ön kayıtla başlar.
