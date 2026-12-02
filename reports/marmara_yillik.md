# Marmara yıllık olasılık modeli: olasılık + mekanik kırılma

> Deneysel araştırma çıktısıdır, resmi deprem tehlike değerlendirmesi değildir (AFAD, KOERI'nin yerini
> tutmaz). Hiçbir hipotez kanıtsız doğrulanmış sayılmaz.
> Ön kayıt (sonuçlardan önce depoya işlendi): [`docs/onkayit_marmara_yillik.md`](../docs/onkayit_marmara_yillik.md).

## Kısa özet (sade dille)

- **Ne kuruldu?** Her yıl için, o yılın 1 Ocak'ına kadar bilinenlerle "bu yıl Marmara'da en az bir
  deprem olma olasılığı"nı veren bir model. Üç parçası var: (1) depremlerin deprem doğurması (ETAS),
  (2) fay parçalarının hafızası (büyük kırılmadan sonra yükün yavaşça yeniden birikmesi, PR #24),
  (3) **mekanik kırılma**: her büyük depremin çevredeki faylarda gerilmeyi artırması ya da azaltması
  (Coulomb gerilme aktarımı). Mekanik kısım iki fiziksel yolla denendi: küçük-orta depremler için
  "gerilme artınca deprem hızı geçici artar" (hız-durum sürtünmesi), büyük depremler için "gerilme
  artışı fayın saatini ileri alır" (saat kayması). Bu ikincisi, İstanbul için yayımlanmış %41-%47'lik
  hesapların kullandığı yöntemin aynısıdır.
- **Sınav sonucu: mekanik kısım tahmini iyileştirmedi.**
  - Küçük-orta depremlerde (M≥5, 1975-2025, 46 deprem) gerilme hesabı ETAS'ı **kötüleştirdi** (olay
    başına −0,50). Sebep: depremlerin bir kısmı, modelin "gerilme düştü, burası sessiz kalır" dediği
    yerlerde oldu (örn. eski kırıkların üstü, Saros ve Silivri açıkları).
  - Büyük depremlerde (M≥6,5, Türkiye geneli 1900-2025, 38 ana şok) saat kayması fay hafızasına
    yalnız **+%0,6** ekledi; anlamlı değil (düzeltilmiş p = 0,14). Ek kontrollerde işaret bile
    tutarlı değil.
- **ETAS (kümelenme) işe yarıyor:** M≥5 için sabit hızlı modelden olay başına +1,25 daha iyi
  (p = 0,01). Yani yıllık olasılığı en çok değiştiren şey, son depremlerin artçı etkisi.
- **Önceki çalışmada bir hata bulundu (PR #24).** Fay hafızası modeli, kırılma yeri belirsiz
  depremlerde "bu parça kırıldı" diyen örnekleri neredeyse tamamen eliyordu (1999 İzmit parçalarında
  örneklerin %94'ü kırılma diyor ama ağırlığın yalnız %1'ini alıyor). Düzeltilince Diri Fay Haritası
  izleri kullanılmayan hafıza modelinin kazancı +0,038'den **+0,007'ye** düştü (p = 0,40). Yani fay
  hafızasının tek dayanağı, sızıntı şüphesi taşıyan harita izli sürüm olarak kaldı.
- **2027 için olasılıklar** (1 Aralık 2026'ya kadarki bilgiyle; mekanik kısım sınavı geçemediği
  için ana sayılara katılmadı, katılsa da sayılar en çok birkaç yüzde oynuyor):

| | Çekirdek Marmara (40,0-41,3 K; 26,0-30,5 D) | İstanbul açıkları (40,6-41,2 K; 27,9-29,4 D) |
|:--|--:|--:|
| 2027'de en az bir M≥5,0 | **%26** (son 51 yılda depremli yıl oranı %27) | **%9** (%12) |
| 2027'de en az bir M≥6,0 | **%4** (%8) | **%1,3** (%2) |
| 2027'de en az bir M≥7,0 | **%0,9** | **%0,2** |
| 30 yılda M≥6,5 başlaması (tüm faylar / ana fay) | %52 / %25 | %9 |

  Model M≥6 için geçmiş sıklığın yarısını veriyor; 1975-2025'te M≥5 sayısını da az tahmin etti
  (beklenen 29, gözlenen 46). Gerçek M≥6 olasılığı **%4-%8** aralığında düşünülmeli.
- **Sonuç:** Marmara için yıllık olasılığı belirleyen şey bugün kümelenme ve uzun dönem sıklık.
  Gerilme hesabı ve fay hafızası, bu veriyle "ne zaman" sorusuna ölçülebilir bir katkı yapmıyor.
  Bunu kanıt sayabilecek düzeyde ne olumlu ne de kesin olumsuz söyleyebiliriz: büyük deprem sayısı az.

## 1. Model

Ayrıntılar ön kayıtta. Kısaca:

| bileşen | ne yapar | veri |
|:--|:--|:--|
| ETAS | arka plan + bilinen depremlerin artçıları; 5 yılda bir yeniden uyum, M≥4,5 | USGS + EMSC birleşik katalog, 1964'ten |
| Fay hafızası (PR #24) | 1.651 fay parçasında BPT yenilenme, belirsiz geçmiş, Bayesçi ağırlık | GEM fayları, tarihsel katalog 1500-1899, aletsel 1900- |
| Coulomb ΔCFF | 1900 sonrası 120 M≥6 depremin her biri için hücrelerde ve fay parçalarında gerilme değişimi | üçgen dislokasyon (cutde); 26 depremde Diri Fay Haritası kırık izi |
| Hız-durum (H1) | Dieterich 1994: Aσ = 0,04 MPa, τ̇ = 0,01 MPa/yıl | ΔCFF hücrelerde |
| Saat kayması (H2) | Δt = ΔCFF / 3 MPa × tekrar süresi | ΔCFF fay parçalarında |

Gerilme hesabının makul olduğunu gösteren bir kontrol: 1999 İzmit depremi modelde Çınarcık-Adalar
parçalarına +0,14 ile +0,38 MPa (1,4-3,8 bar) yük bindirdi, Orta Marmara'ya +0,01-0,02 MPa. Parsons vd.
(2000)'in bulduğu değerlerle aynı büyüklükte.

## 2. Ön kayıtlı sonuçlar

Olay başına kazanç doğal log birimidir: +0,05 ≈ gerçekleşen depremlere %5 daha yüksek olasılık.
Karar kuralı: kazanç > 0 ve Holm düzeltmeli p < 0,05.

| karşılaştırma | olay | olay başına kazanç | %95 GA | p | Holm p | karar |
|:--|--:|--:|:--|--:|--:|:--|
| H1: ETAS + Coulomb hız-durum − ETAS (M≥5,0, geniş Marmara, 1975-2025) | 46 | −0,499 | [−1,05; +0,12] | 0,93 | 0,93 | desteklenmedi |
| H2: hafıza + saat kayması − hafıza (M≥6,5 ana şok, Türkiye, 1900-2025) | 38 | +0,006 | [−0,001; +0,017] | 0,068 | 0,14 | desteklenmedi |

## 3. İkincil analizler (karar vermez)

### H1: küçük-orta depremler

| analiz | olay | kazanç | %95 GA | p |
|:--|--:|--:|:--|--:|
| ETAS − sabit hızlı model (Poisson) | 46 | **+1,254** | [+0,14; +3,75] | 0,011 |
| ETAS + Coulomb − Poisson | 46 | +0,756 | [−0,66; +3,68] | 0,17 |
| Normalize edilmemiş (zaman + yer) − ETAS | 46 | −0,642 | [−1,33; +0,02] | 0,97 |
| Kırık izi yerine dikdörtgen kaynak − ETAS | 46 | −0,088 | [−0,43; +0,14] | 0,74 |
| Ayar ızgarası: 1975-1999'da en iyisi (Aσ = 0,1 MPa), 2000-2025'te − ETAS | 24 | −0,240 | [−0,71; +0,16] | 0,87 |
| Eşik M≥5,5 − ETAS | 12 | +0,016 | [−0,75; +0,39] | 0,43 |

Ayar ızgarasındaki **altı ayarın hepsi** her iki dönemde de ETAS'tan kötü. Kayıp tamamen deprem olan
hücrelerden geliyor: model bazı depremlerin olduğu yere neredeyse sıfır olasılık verdi. Örnekler (model
olasılığı / ETAS olasılığı): 7 Kasım 1999 M5,0 Mudurnu (1967 kırığının üstü) 0,00; 13 Kasım 1999 M5,0
Düzce yakını 0,04; 28 Aralık 2008 ve 3 Kasım 2010 Saros (1912 ve 1975 kırıklarının yanında) 0,10 ve
0,04; 26 Eylül 2019 Silivri M5,7 0,06. Hız-durum modelinde −1 MPa'lık bir gerilme gölgesi, yük yeniden
birikene kadar (~100 yıl) sürer; veri ise kırılmış bölgelerde M5'lerin sürdüğünü gösteriyor. Bu, PR #21'in
"depremler, modelin gerilmesi azalmış dediği yerlerde oluyor" bulgusuyla aynı yönde.

Kalibrasyon: ETAS, 1975-2025'te geniş Marmara'da 28,7 M≥5 bekledi, 46 oldu. Yılların %92'sinde gözlenen
sayı modelin %95 aralığında. Eksik büyük ölçüde 1999 İzmit artçılarından (yıllık model, yıl içinde olan
büyük depremin artçılarını önceden bilemez) ve düşük b-değerinden.

### H2: büyük depremler

| analiz | olay | kazanç | %95 GA | p |
|:--|--:|--:|:--|--:|
| Hafıza (izsiz) − hafızasız | 38 | +0,038 | [−0,001; +0,074] | 0,027 |
| Hafıza + saat kayması − hafızasız | 38 | +0,044 | [+0,011; +0,082] | 0,008 |
| Δσ = 1 MPa (daha güçlü kayma) − hafıza | 38 | +0,013 | [−0,010; +0,044] | 0,15 |
| Δσ = 10 MPa (daha zayıf kayma) − hafıza | 38 | +0,001 | [−0,001; +0,004] | 0,12 |
| Eşik M≥6,0 − hafıza | 79 | **−0,013** | [−0,029; −0,004] | 0,998 |
| Eşik M≥7,0 − hafıza | 20 | +0,017 | [+0,001; +0,049] | 0,018 |
| Geniş Marmara parçaları − hafıza | 6 | +0,010 | [+0,001; +0,033] | 0,014 |
| Kırık izi geometrili kaynaklar − hafıza (sızıntı riski) | 38 | +0,007 | [+0,001; +0,015] | 0,006 |
| Harita izli hafıza temeli (PR #24 birincili) üzerine kayma | 38 | **−0,037** | [−0,138; +0,014] | 0,66 |
| Olay terimi düzeltilmiş hafıza − hafızasız (ön kayıt sonrası) | 38 | +0,007 | [−0,062; +0,078] | 0,40 |
| Olay terimi düzeltilmiş temel üzerine kayma | 38 | −0,011 | [−0,044; +0,020] | 0,76 |

Saat kaymasının katkısı her sürümde çok küçük ve işareti temele göre değişiyor: hatalı ağırlıklı temelde
biraz olumlu, harita izli ve düzeltilmiş temelde olumsuz. M≥6'da olumsuz, M≥7'de olumlu. Bu dağınık
tablo bir sinyal değil, gürültü gibi okunmalı.

Olay olay tablo: `reports/tables/marmara_yillik_h2_olaylar.csv`. 1999 Düzce depremi, İzmit'in bindirdiği
gerilme nedeniyle saat kaymalı modelde %5 daha olası görünüyor (beklenen yön), 2002 Çay ve 2020 Samos
ise %6-8 daha az olası.

## 4. PR #24'te bulunan ağırlık hatası

Fay hafızası modeli her parçanın geçmişini 200 örnekle taşıyor ve gözlenen geçmişle uyumlu örneklere
daha çok ağırlık veriyor. Ama ağırlık **her parça için ayrı** hesaplanıyor. Kırılma yeri belirsiz bir
depremde (Diri Fay Haritası izi kullanılmadığında) bir örnek "bu parça kırıldı" diyorsa ağırlığına
"tam o yıl kırılma yoğunluğu" (≈ 1/tekrar süresi, binde birkaç), "kırılmadı" diyorsa "o yıla kadar
kırılmama olasılığı" (≈ 0,5-1) giriyor. Deprem kesin olduğu hâlde, parça tek başına bakıldığında
"kırılmadı" diyen örnek yüzlerce kat ağır basıyor. Sonuç (en olası ızgara noktası, 2000 başı):

| boylam | 1999'da kırılan örnek payı | bu örneklerin ağırlık payı |
|--:|--:|--:|
| 29,68 | %70 | %0,3 |
| 29,91 | %94 | %1,0 |
| 30,03 | %92 | %2,9 |
| 30,26 | %72 | %0,5 |

Yani harita izi kullanılmayan sürüm, aletsel dönemdeki kırılmaları büyük ölçüde görmezden geliyordu.
Ön kayıttan sonra denenen basit bir düzeltme (olay terimini tekrar süresiyle çarpmak; böylece hafızasız
durumda "kırıldı" ve "kırılmadı" örnekleri eşit ağırlık alır) hafızasız modele karşı kazancı +0,007'ye
indirdi. Harita izli sürüm (PR #24 birincili, +0,060) bu hatadan etkilenmez, çünkü orada kırık yeri
bütün örneklerde aynıdır; ama PR #24'te anlatılan sızıntı şüphesi sürüyor. Doğru çözüm, parçaları ayrı
değil birlikte ağırlıklandırmaktır (bir depremin kırdığı parçalar ortak olabilirlik terimi alır). Bu
ayrı bir çalışma ister.

## 5. 2027 olasılıkları (sınama değil, çıktı)

Kaynak: `reports/tables/marmara_yillik_2027.csv`. M≥5-6 ETAS'tan (Gutenberg-Richter, b = 0,87);
M≥6,5-7 fay parçalarındaki başlama olasılıkları + ETAS'ın artçı kısmı. M≥7, M≥6,5'in 10^−0,5 katı
(b = 1 varsayımı; Marmara ana fayında kırılmalar çoğunlukla M7 civarı olduğundan bu varsayım M≥7'yi
düşük gösterebilir).

| | Çekirdek Marmara | | İstanbul açıkları | |
|:--|--:|--:|--:|--:|
| | ana | + mekanik | ana | + mekanik |
| 2027, M≥5,0 | %26,3 | %25,1 | %9,3 | %8,2 |
| 2027, M≥5,5 | %10,6 | %10,1 | %3,5 | %3,1 |
| 2027, M≥6,0 | %4,0 | %3,8 | %1,3 | %1,1 |
| 2027, M≥6,5 | %2,8 | %2,7 | %0,6 | %0,6 |
| 2027, M≥7,0 | %0,9 | %0,9 | %0,2 | %0,2 |
| 10 yıl, M≥7,0 | %7,7 | %7,4 | %1,0 | %1,0 |
| 30 yıl, M≥6,5 | %52 | %51 | %9,0 | %8,7 |
| 30 yıl, M≥7,0 | %21 | %20 | %3,0 | %2,9 |

Duyarlılık: hafıza temeli değişince (harita izli, düzeltilmiş) 30 yıllık M≥6,5 çekirdek Marmara'da
%50-%52, İstanbul açıklarında %9-%10 arasında kalıyor. Ana Marmara fayında (Ganos-İzmit) 30 yıllık
M≥6,5 başlama olasılığı %25 (hafızasız %29), PR #24 ile aynı.

**Yayımlanmış değerlerle karşılaştırma** (`marmara_olasilik_karsilastirma.md`): İstanbul yakını M≥7,
30 yıl Poisson %21-%35, süre + gerilme %41-%47. Bizim İstanbul açıkları değerimiz çok daha düşük,
ama aynı şeyi ölçmüyor: biz yalnız **bu küçük kutuda başlayan** depremi sayıyoruz; yayımlanmış değerler
İstanbul'u etkileyen (başka yerde başlayıp buraya uzanan) kırılmaları da sayar. Ayrıca bizim
yenilenme modelimiz düzenli tekrarı (α ≈ 0,5) veriyle reddediyor ve tekrar süresini uzun seçiyor.
Bu bir sınama değil, tutarlılık kontrolüdür.

**PR #21 mekanik simülasyonu (sınavı geçemedi, ağırlığı sıfır):** İstanbul önü 30 yılda M6,8+ %8
(koşular arası %0-%42). Bizim 30 yıllık İstanbul açıkları M≥6,5 değerimiz (%9) ile aynı düzeyde.

![zaman serisi](figures/marmara_yillik_zaman.png)

Üstte: çekirdek Marmara'da yıllık M≥5 ve M≥6 olasılığı. 1999 İzmit'ten sonraki yıl en yüksek (%57);
bugün uzun dönem düzeyinde. Altta: ana Marmara fayında yıllık M≥6,5 başlama olasılığı; hafızalı
modeller hafızasızdan biraz düşük ve 1999'dan sonra çok az değişiyor (bölüm 4'teki hata nedeniyle).

## 6. Sınırlar

- Büyük deprem az: Marmara'da 1900'den beri 4 M≥6,5 ana şok. H2 bu yüzden Türkiye genelinde yapıldı.
- Katalog yalnız Türkiye kutusunu (25,5 D'nin doğusu) kapsıyor; 2014 Gökçeada (M6,9) gibi batıdaki
  depremler Coulomb kaynağı olarak girmedi. AFAD verisi bu çalışmada kullanılmadı (M≥4,5 için USGS +
  EMSC yeterli; AFAD'ın ISC arşivinden çekimi çok yavaştı).
- ETAS'ın b-değeri erken yıllarda çok düşük (1975'te 0,43) ve ilk uyumda dallanma oranı sınırsız (2,8).
  2027 uyumu makul (b = 0,87, n = 0,65).
- Yıllık model yıl içindeki zincirleme artçıları bilmez; büyük bir deprem olursa o yılın kalan kısmı
  için olasılık çok yükselir (bu, günlük canlı tahmin kaydının işidir).
- Coulomb hesabında kaynaklar basit dikdörtgen (26 depremde harita izleri); alıcı derinliği 10 km sabit;
  ±1 MPa kırpma.

## 7. Yeniden üretme

```bash
python scripts/fetch_catalogs.py --emsc-min-mag 3.0 --no-afad
python scripts/marmara_yillik.py                        # Coulomb, hız-durum, ETAS (~1 dk)
python scripts/marmara_saat.py --no-tdfh                # H2 birincil (~12 dk)
python scripts/marmara_saat.py --no-tdfh --iz-kaynak    # ikincil
python scripts/marmara_saat.py                          # ikincil (harita izli temel)
python scripts/marmara_saat.py --no-tdfh --olay-duzeltme  # ön kayıt sonrası düzeltme
python scripts/marmara_yillik_puan.py                   # tablolar, şekil
```

Kod: `src/deprem/marmara_yillik.py`. Diri Fay Haritası dosyası proje klasöründen okunur.
