# Ön kayıt (ikinci tur): yapay zekâ ile çok küçük deprem tespiti ve Silivri kör testi

*Yazılış: 30 Kasım 2026, sürekli kayıtlar indirilmeden ve hiçbir test penceresi işlenmeden önce.
İlk tur: `2026-11-30_istanbul_izleme.md` (sonuç: başarısız; darboğaz katalog hassasiyeti).*

## Doğrulama (kurallar bu denemeyle ayarlandı, test penceresi dışı)

2025-04-26 00–04 UTC (artçı dönemi, test penceresinin dışında): katalogdaki 22 olayın 19'u bulundu,
toplam 42 olay; konum farkı birkaç km; katalog büyüklüğü ile genlik ölçüsü arasında korelasyon 0,98.

## Veri ve yöntem (sabit)

- **İstasyonlar:** KOERI SLVT, CTKS, BGKT, HH? (100 Hz). MRMT bu denemede çok az varış verdiği için
  kullanılmaz; CRLT 2024'te kapandı.
- **Varış seçici:** PhaseNet (SeisBench, `original` ağırlıklar), P ve S eşiği 0,3.
- **İlişkilendirme:** P varışı tohum, −10/+25 s pencere, istasyon-faz başına en olası varış;
  ≥2 istasyon ve ≥4 varış; 0,01° ızgarada sabit 12 km derinlik, Vp 6,0, Vs 6,0/1,73 km/s; RMS ≤ 0,5 s.
- **Büyüklük:** S penceresinin 2–15 Hz düşey genliğinden mesafe düzeltmeli log genlik + sabit;
  sabit, her pencerede katalogla (ISC, ±3 s) eşleşen olaylarda medyan(M_katalog − log genlik).
- **Tekrarlayan deprem:** her P varışının çevresinden düşey kayıt parçası saklanır; ilk turdaki
  tanım aynen (≤5 km, |ΔM| ≤ 0,5, 2–8 Hz, P−1/+9 s, CC ≥ 0,90 en az iki istasyonda, zaman farkı ≥1 saat).

## Pencereler ve hedefler

- **P2025:** 2024-04-23 – 2025-04-23 09:49 UTC. Hedef: 2025-04-23 Silivri (M6,2).
- **P2019:** 2018-09-26 – 2019-09-26 10:59 UTC. Ana hedef: 2019-09-26 Silivri (M5,7).
  İkincil hedef: 2019-09-24 (M4,7).
- **Alan:** hedef episantrının (ISC tercihli çözüm) 25 km çevresi.

## Göstergeler (her gün t için yalnız t'den önceki veriyle)

Mc: pencerenin ilk 120 gününden en büyük eğrilik + 0,2; pencere boyunca sabit. Gardner–Knopoff ayıklaması.

- **J1 hız:** son 30 gündeki ayıklanmış M≥Mc olay sayısı.
- **J2 tekrarlayan:** son 30 gündeki tekrarlayan deprem sayısı.
- **J3 b-değeri:** son 50 ayıklanmış M≥Mc olayın b-değeri.

Isınma: pencerenin ilk 120 günü alarm vermez. Sonrasında her gün, göstergenin değeri **o güne kadarki
tüm önceki günlerin** değerleriyle karşılaştırılır: J1 ve J2 için önceki değerlerin 95. yüzdeliğinden
büyükse, J3 için 5. yüzdeliğinden küçükse alarm. Birleşik alarm: herhangi biri.

## Başarı ölçütü

- Ana hedeflerde (2), hedef günü (UTC) alarm açık mı. τ = o pencerenin ısınma sonrası alarm gün oranı.
- Kazanç = (yakalanan/2) / ortalama τ; p = binom olasılığı (her pencerenin kendi τ'su ile).
- **"Umut verici":** iki ana hedef de yakalanır ve p < 0,05. Tek yakalama "belirsiz", hiç yakalama yok "başarısız".
- Ek olarak, her göstergenin hedeften önceki son 30 gündeki en yüksek yüzdeliği raporlanır (betimsel).
- Sonuç ne olursa olsun yayımlanır. İki depremle olumlu sonuç da kanıt değildir; yalnız canlı izlemeye geçişi haklı kılar.
