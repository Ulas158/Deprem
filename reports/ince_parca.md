# Marmara faylarını küçük parçalara bölerek tahmin (2010-2025 sınaması)

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Hiçbir hipotez kanıtsız doğrulanmış sayılmaz.
> Ön kayıt: [`docs/onkayit_ince_parca.md`](../docs/onkayit_ince_parca.md) (sonuçlardan önce işlendi; sapmalar en altta).
> Kod: `src/deprem/ince_parca.py`, `scripts/ince_parca.py`, `scripts/ince_parca_ek.py`. Tablolar: `reports/tables/ince_parca/`.

## Kısa özet (sade dille)

- Marmara'daki faylar (MTA Diri Fay Haritası 2026, kutu içinde 2.219 km) 1 km'lik atomlara, sonra 1, 2, 5, 10, 20,
  50 km'lik parçalara bölündü. Her 3 ayda bir, yalnız o güne kadarki verilerle her parça için "bu 3 ayda M≥4 deprem
  beklentisi" hesaplandı; model her yıl geçmişle yeniden eğitildi (ileriye doğru). Sınama: 2010-2025, faya 10 km
  içindeki 89 M≥4 deprem (ikincil: 234 M≥3,5).
- **Küçük parçalar "nerede" sorusunda gerçekten işe yarıyor.** 5 km'lik parçalar 20 km'lik parçalardan anlamlı derecede
  iyi (olay başına +0,10, %99 aralık +0,02/+0,19; ön kayıtlı K1 geçti). En riskli görünen %10'luk fay boyu, sonraki
  M≥4 depremlerin %48'ini içerdi (şans: %10; ETAS-benzeri başvuru modeli: %35).
- **"Ne zaman" sorusunda hiçbir model ilerleme göstermedi.** Kazançların tamamı yer bilgisinden geliyor; zaman
  bileşeni sıfıra yakın ya da negatif. Bu çalışma büyük depremin zamanını önceden söyleyemiyor.
- **b-değeri (küçük/büyük deprem oranı) ek bilgi taşıyor gibi görünüyor ama beklenen yönde değil:** b-değeri bölgeden
  *yüksek* olan yerlerde M≥4 daha sık oldu (K5 geçti, karıştırma p = 0,005). Yaygın "b düşerse gerilme artıyor" fikri
  bu veride desteklenmedi; bulunan etki küçük (+0,04) ve tek bölge/tek dönem; doğrulanmış sayılmaz.
- Fay boyunca etkileşim (H2), son bir yılın sessizleşmesi/hareketlenmesi (H3) ve biriken yük (H5) ön kayıtlı eşikleri
  geçemedi.

## 1. Ön kayıtlı kararlar (M≥4, 2010-2025, 89 olay)

Kazanç: olay başına log-olabilirlik farkı (nat). Aralık: yıllar üzerinden blok bootstrap %99.

| test | karşılaştırma | kazanç | %99 aralık | karıştırma p | sonuç |
|:--|:--|--:|:--|--:|:--|
| K1 | 5 km parça − 20 km parça | +0,102 | +0,020 / +0,191 | — | **geçti** |
| K2 | uyarlamalı parça boyu − R0 (ETAS-fay) | +0,324 | +0,109 / +0,561 | — | **geçti** (ama bkz. §3) |
| K3 | H2 fay boyunca etkileşim − R0 | +0,009 | −0,020 / +0,073 | 0,005 | geçmedi (aralık 0'ı içeriyor) |
| K4 | H3 sessizleşme − R0 | −0,014 | −0,135 / +0,074 | 0,81 | geçmedi |
| K5 | H4 b-değeri − R0 | +0,043 | +0,012 / +0,069 | 0,005 | **geçti** (yön ters: yüksek b → daha çok deprem) |
| K6 | H5 biriken yük − R0 | +0,023 | −0,122 / +0,128 | 0,08 | geçmedi |

Parça boyuna göre (R0'a göre kazanç): 1 km +0,33, 2 km +0,33, 5 km +0,32, 10 km +0,24, 20 km +0,21, 50 km +0,16,
bütün fay +0,08. Yani 1-5 km arası en iyi; daha küçültmek (1 km) 5 km'ye göre belirgin fark yaratmıyor.

## 2. İkincil: M≥3,5 (234 olay)

Aynı tablo eğilimi: 5 km − 20 km +0,07 (%99: −0,004 / +0,19, sınırda), uyarlamalı − R0 +0,37, H4 +0,033 (p = 0,005),
H5 +0,052 (p = 0,015), H2 ≈ 0, H3 −0,01. Tam tablo: `reports/tables/ince_parca/m3.5_3ay/`.

## 3. Sonradan denetim (karar vermez): kazanç R0'ın zayıflığından mı?

R0'a parça modelleriyle aynı düzgün taban eklendiğinde ve Gauss genişliği 2 km'ye indirildiğinde de 5 km parça modeli
olay başına +0,23/+0,26 daha iyi (%95 aralık 0'ın üstünde). Fay boyunca düzgün Poisson'a göre: 5 km parça +0,59,
R0 +0,28. Fark yer bileşeninden geliyor; zaman bileşeni bütün modellerde düzgün Poisson'a göre 0 ile −0,10 arası
(3 aylık pencerede ETAS tetiklenmesi sayıyı iyileştirmiyor).
Yorum: parça modelinin üstünlüğü büyük ölçüde depremleri en yakın fay parçasına "yansıtmasından" ve küçük ölçekte
kümelenmeyi korumasından geliyor. Bu bir yer bilgisidir, öncü sinyal değildir.

## 4. M≥5 depremler (betimsel, şans = %50)

Depremin olduğu atomun, bir önceki pencere başında kaç fay km'sinden daha riskli göründüğü (5 km parça modeli):
2010 Saroz M5,3 %76; 2011 Marmara Ereğlisi açığı M5,1 %95; 2012 M5,1 %93; 2014 Gökçeada M5,0 %80; 2019 Silivri M5,7 %93;
2023 Gemlik M5,1 %95; 2025 Silivri M6,2 %98; 2025-10 M5,0 %67. Bunlar yerin önceden aktif bilindiğini gösterir;
zaman kestirimi değildir ve 11 olayla bir sonuç çıkarılamaz.

## 5. Sınırlar
- Tek bölge, tek dönem (16 yıl); M≥4 olay sayısı 89.
- Başvuru ETAS'ı pencere sayılarıyla uydurulan basit bir sürüm; pencere içinde doğan depremlerin artçıları sayılmıyor.
- Küçük deprem eşiği Mc = 3,1 (2003-2009 kataloğuna göre); daha küçük depremler kullanılmadı.

---

# Ek deneme 2: "Tutturana kadar ayar ara" (depremden depreme, geri dönüşlü)

Kurallar aramadan önce yazıldı: `docs/onkayit_ince_parca.md`, "Ek deneme 2". Kod: `scripts/ince_parca_arama.py`.
Tablolar: `reports/tables/ince_parca/arama/`.

## Kısa özet (sade dille)

- Fay 0,5 km'lik noktalara bölündü; 87.480 farklı ayar (parça boyu 0,5-20 km, artçı ayarları, sessizleşme,
  b-değeri, biriken yük) denendi. Model her 3 ayda fay boyunun %5'ine "alarm" veriyor; deprem alarmdaki yere
  düşerse "tuttu" sayılıyor (şansla beklenen: %5).
- **Bütün depremleri tutturan ayar yok.** 2003-2019'daki 63 depremin hepsini tutturan tek bir ayar bile çıkmadı;
  en iyisi 25'ini (%40) tutturdu. Adım adım ilerlerken "sıradaki depremi" tutturma oranı %29 (18/63).
- **Bu %40 ezber.** Depremlerin zamanları karıştırılmış (zaman bilgisi olmayan) 10 sahte katalogda aynı arama
  %36-%43 buldu; yani gerçek katalogda bulunan başarı, zaman bilgisi olmayan veride de çıkıyor.
- **Kilitli 2020-2025 sınavı:** aramayla bulunan en iyi ayar 39 depremin 7'sini tutturdu (%18; şans %5).
  Zamanı hiç kullanmayan basit sabit harita (5 km parça, yalnız geçmişte nerede deprem olduğu) aynı alarm
  payıyla 15'ini tutturdu (%38). **Uzun aramayla bulunan ayar, basit haritadan daha kötü.**
- Sonuç (ön kayıtlı karar): şanstan iyi (p = 0,004) ama sabit haritayı geçemedi, yani **zaman bilgisi taşımıyor**.
  Geçmişe göre ayar aramak geleceği daha iyi bilmeyi sağlamadı; tersine bozdu.

## Ayrıntı

| katalog | eğitim depremi | aramanın en iyisi (eğitim) | adım adım sıradakini tuttu | 2020-2025 (aramanın en iyisi) | 2020-2025 (sabit harita) |
|:--|--:|--:|--:|--:|--:|
| gerçek | 63 | 25 (%40) | 18 (%29) | 7/39 (%18), alarm %5,4 | 15/39 (%38), alarm %6,0 |
| sahte 1-10 (zaman karıştırılmış) | 84-104 | %36-%43 | %25-%37 | %26-%41 | %23-%39 |

Sahte kataloglarda daha çok eğitim depremi var, çünkü 1999 İzmit artçıları zamanları karıştırılınca 2003 sonrasına dağılıyor.

**Neden 0,5 km'nin altına inilmedi?** Deprem yerlerinin belirsizliği Marmara'da birkaç km; 0,5 km'den küçük parçalar
bu belirsizliğin içinde kalıyor, ek bilgi taşıyamaz. İlk turda 1 km ile 5 km arasında fark da yoktu.
**Kaya verisi 15 parametresi** (`kaya_verisi_15_parametre.md`) fiziksel kırılma benzetiminin (mekanik model)
ayarlarıdır, bu istatistiksel modelin değil; onlar önceki "mekanik ikinci tur" işinde tarandı (5 depremin 5'i ıskalandı).
