# Tur 13: Haftalık modele mekanik gerilme eklemek

Ön kayıt: [docs/onkayit_mekanik_haftalik.md](../docs/onkayit_mekanik_haftalik.md) (hesaptan önce commit'lendi).
Program: `scripts/mekanik_haftalik.py`. Ham sonuç: [tables/mekanik_haftalik.json](tables/mekanik_haftalik.json).

## Kısa sonuç

**Geçmedi.** Mekanik gerilme eklenen sürüm, görülmemiş dönemde (2017-2025) mevcut modelden daha fazla deprem yakalamadı.

| Model (alarm payı %1) | Yakalanan ana şok (195 içinde) |
|---|---|
| A: mevcut canlı model (yalnız kümelenme) | 23 |
| B: A + gerilme aktarımı + biriken yük | 22 |
| B': B, ama gerilme değerleri parçalar arasında karıştırılmış (denetim) | 22 |
| Sabit harita (geçmişte en çok deprem olan yerler) | 15 |

- B ile A arasında yalnız bir deprem fark var (A'nın yakalayıp B'nin kaçırdığı). p = 1.
- B, karıştırılmış denetimle aynı (2'ye 2). Yani gerilme değerinin fay üzerindeki yeri bir bilgi taşımıyor.
- Olabilirlik farkı B − A: deprem başına +0,02 nat (karıştırılmış: −0,06). Çok küçük; anlamlılık sınanmadı, kanıt sayılmaz.
- Yan bilgi: A, Türkiye'de 2017-2025 döneminde sabit haritadan iyi (23'e 15) ama ölçütümüze göre anlamlı değil (p = 0,09).

## Ne eklendi

Her 5 km fay parçası için, her haftanın başında, yalnızca o andan önceki depremlerle:

1. **Uzun dönem gerilme aktarımı:** 1904'ten beri 421 büyük (M≥5,5) depremin parçada yarattığı Coulomb gerilme değişimi.
   Örnek: 1999 İzmit depremi Adalar kesimini yükledi (bugünkü toplam değer ortalama +3 bar, literatürle uyumlu yönde).
2. **Kısa dönem gerilme aktarımı:** 2000'den beri 4.049 M≥4 depremin gerilmesi, 1 yılda sönerek.
3. **Biriken yük:** fayın kayma hızı × son büyük kırılmadan beri geçen süre.

Projenin büyük mekanik benzetimindeki "doluluk" haritası kullanılmadı: yalnız Marmara için var, gerçek depremler zorla
işlendiği için geçmişe sızıyor ve önceki sınavda kümelenmenin kopyası çıktı ([etas_fizik.md](etas_fizik.md)).

## Canlı kayda gölge model olarak eklendi

Ön kayıttaki karara göre B, tüm 2003-2025 verisiyle eğitildi ve canlı kayda **gölge model** olarak eklendi
([ön kayıt](../docs/onkayit/2026-12-07_mekanik_golge.md)). Her pazartesi ana modelle birlikte çalışır,
`forecasts/haftalik/tahmin_mekanik/` altına yazar. Ana model ve eşikleri değişmedi.
İlk pencere (9 Aralık 2026): gölge modelin 59 alarmlı parçası var, bunların 52'si ana modelinkiyle aynı.

## Sınırlar

- Kaynak depremler, en yakın GEM fayının mekanizmasıyla, büyüklükten hesaplanan dikdörtgenler olarak alındı. Büyük depremlerin
  gerçek kırık geometrisi (ör. 1999 İzmit, 2023 Kahramanmaraş) kullanılmadı.
- Sürtünme katsayısı (0,4), derinlik (10 km) ve sönüm süresi (1 yıl) önceden sabitlendi, ayarlanmadı.
