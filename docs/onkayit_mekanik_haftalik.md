# Ön kayıt: Tur 13, haftalık modele mekanik (gerilme) girdileri

*Yazılış: 7 Aralık 2026. Mekanik girdiler hesaplanmadan ve hiçbir sınav sonucu görülmeden önce yazıldı.*

## Soru
Haftalık öncü modeli (O2), yalnızca deprem kataloğundaki kümelenmeyi kullanıyor. Fiziksel gerilme bilgisi eklenince,
görülmemiş dönemde M≥4 ana şokları daha iyi yakalıyor mu?

## Mekanik girdiler (önceden sabit; ayar yok)
Her 5 km fay parçası için (canlı kayıttaki 5.667 parça, TDFH 2026), her haftanın başında, yalnızca o andan önceki depremlerle:

1. **cfs_uzun:** 1904'ten beri M≥5,5 depremlerin parçada yarattığı birikimli Coulomb gerilme değişimi (ΔCFF, bar).
   Bu, mekanik modelin "bir kırılma gerilmeyi komşularına aktarır" kısmıdır.
2. **cfs_kisa:** 2000'den beri M≥4 depremlerin ΔCFF'si, 1 yıllık üstel sönümle toplanır (oran-durum sürtünmesinde
   tetiklenmenin zamanla sönmesine karşılık gelir).
3. **yuk:** Fayın kayma hızı × son büyük kırılmadan beri geçen süre (mevcut panelde zaten hesaplı; O2'de kullanılmıyordu).

Ayrıntılar (değiştirilmeyecek):
- Kaynaklar: `deprem.faults.coulomb.build_sources` (Wells-Coppersmith boyutu, en yakın GEM fayının doğrultu/eğim/rake'i,
  30 km içinde fay yoksa düşey doğrultu atımlı), elastik yarı uzay (cutde), μ' = 0,4.
- Alıcı: parça merkezi, 10 km derinlik. Doğrultu, parçanın atomlarının ana ekseni; eğim ve rake en yakın GEM fayından
  (20 km içinde yoksa 90° ve 180°). Değerler ±50 bar ile kırpılır, modele `asinh(ΔCFF / 0,1 bar)` olarak girer.
- Projenin büyük mekanik benzetimindeki "doluluk" haritası **kullanılmaz**: yalnız Marmara için var, gerçek depremler zorla
  işlendiği için geçmişe sızıyor ve daha önceki sınavda kümelenmenin kopyası çıktı (`reports/etas_fizik.md`).

## Sınav
- Veri: Türkiye'nin yedi bölgesinin haftalık panelleri (canlı modelle aynı), hedef M≥4 ana şok.
- Eğitim 2003-2016, sınav 2017-2025 (195 ana şok). Eğitimde hedefi sıfır satırların %15'i tutulur (önceki turlardaki gibi).
- Modeller, aynı ağaç ayarlarıyla (O2: derinlik 2, öğrenme 0,03, 150 adım, yaprak ≥ 2000, l2 = 1):
  - **A:** O2 (canlı modelin özellikleri).
  - **B:** O2 + cfs_uzun + cfs_kisa + yuk.
  - **Denetim B':** B ile aynı, ama mekanik girdiler her hafta içinde parçalar arasında rastgele karıştırılmış
    (fiziksel konum bilgisi bozulur).
- Alarm: her model kendi sınav skorlarının en üst %1'i (eşitlikler rastgele bozulur).

## Başarı ölçütü
- **Asıl:** B'nin alarmlarına düşen ana şok sayısı A'nınkinden fazla; tek yönlü McNemar p < 0,01.
- **Ek koşul:** B, denetim B''den de fazla yakalamalı (yoksa kazanç fizikten değil, fazladan girdiden gelir).
- Yan bilgi: B'nin sabit haritaya karşı sonucu, A'nın sabit haritaya karşı sonucu, sınavda Poisson log-olabilirlik farkı
  (B − A, ana şok başına).

## Sonuca göre
- Sonuç ne olursa olsun B, tüm 2003-2025 verisiyle aynı ayarlarla eğitilip canlı kayda **gölge model** olarak eklenir:
  A değişmez, ikisi her hafta yan yana yazılır, canlı değerlendirmede B − A karşılaştırması da yapılır.
- "Mekanik katkı kanıtlandı" yalnızca asıl ölçüt ve ek koşul birlikte sağlanırsa denir.
