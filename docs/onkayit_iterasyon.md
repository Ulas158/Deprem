# Ön kayıt: "Doğru tahmin edene kadar" iterasyon (üçüncü tur)

*Yazılış: 6 Aralık 2026, bu turun hiçbir sonucu görülmeden önce. İstek (Ulas): fay tahminini doğru tahmin edene
kadar durmadan iterasyonla geliştir.*

## 1. Sorun ve güvence
Aynı veriye art arda ayar yapmak ezber üretir (Ek deneme 2 bunu gösterdi). Bu yüzden veri üçe ayrılır ve
iterasyon yalnız ilk ikisini görür:

| bölüm | veri | ne için |
|:--|:--|:--|
| eğitim | Marmara 2003-2015 | modeli kurmak |
| doğrulama | Marmara 2016-2025 (2020-2025 önceki turlarda görülmüştü; bu not edilir) | iterasyonları karşılaştırmak |
| **kilitli sınav** | Batı Anadolu-Ege, Doğu Anadolu Fay Zonu, KAF orta (2010-2025) | yalnız en sonda, bir kez |

Kilitli bölgelerin hiçbir sonucu iterasyon bitmeden hesaplanmaz.

## 2. "Doğru tahmin" ölçütü (kilitli)
- Birim: 5 km fay parçası × 1 ay. Fay: TDFH 2026. Hedef: **ana şok** M≥4 (Gardner-Knopoff ile artçı/öncü
  ayıklanmış), faya ≤ 10 km. (İkincil: bütün M≥4.) Ana şok seçilmesinin nedeni: artçıyı tahmin etmek kolaydır
  ama asıl soru ilk depremi önceden bilmektir.
- Model her ay parçaların bir kısmına alarm verir; eşik, eğitim döneminde parça-ayların **%5'i** alarmda olacak
  biçimde seçilir ve sonra değişmez.
- Karşılaştırma: zamanı hiç kullanmayan **sabit harita** (parçanın o ana kadarki uzun dönem deprem sayısı) aynı
  %5 alarm payıyla.
- **Başarı ("zaman bilgisi var") = kilitli sınavda, model sabit haritanın kaçırdığı ana şokları, sabit haritanın
  tutup modelin kaçırdıklarından anlamlı derecede çok tutuyor (tek yönlü McNemar kesin testi, p < 0,01), ve
  tutturma oranı şanstan (alarm payı) anlamlı yüksek (binom p < 0,01).**
- Bu sağlanmazsa "doğru tahmin edilemedi" denir. Sağlansa bile tek sınav olduğu için "doğrulanmış" denmez;
  canlı kayda alınır.

## 3. İterasyon kuralları
- En çok 8 iterasyon. Her iterasyon yeni bir fikirdir (önceden listelenenler: ETAS yoğunluğu; son 7/30/90/365
  günün hareketlenme ve sessizleşmesi; çevredeki en büyük son deprem; b-değeri; biriken yük; bunların doğrusal
  birleşimi; karar ağacı tabanlı öğrenme (gradyan artırma); ayar taraması). Doğrulamada en iyi olan seçilir.
- Doğrulamada McNemar p < 0,05 sağlanırsa iterasyon durur ve model dondurulur; 8 iterasyonda sağlanmazsa
  doğrulamada en iyi olan dondurulur ve yine kilitli sınava girer (tıkanma raporu).
- Her iterasyonun doğrulama sonucu, kaç deneme yapıldığı ile birlikte raporlanır.

## Sapmalar
1. (6 Aralık 2026, ilk iterasyon sayıları görüldükten sonra, kilitli sınavdan önce) Eğitim döneminde seçilen eşik,
   doğrulama döneminde sabit haritada %8, modellerde %4-%13 alarm payı verdi; bu iki modeli eşit olmayan koşulda
   karşılaştırıyor. Düzeltme: eşik, değerlendirilen dönemin (doğrulama ya da sınav bölgesi) kendi skor dağılımından,
   her iki model için ayrı ayrı %5 alarm payı verecek biçimde seçilir. Bu yalnız skorları kullanır, depremleri değil.
   İterasyonlar bu düzeltmeyle baştan yeniden puanlandı; iterasyon listesi değiştirilmedi.
