# Ön kayıt: Tarihsel Marmara kırılma senaryolarının fay hafızası modeline bağlanması

*Yazılış: 1 Aralık 2026. Bu dosya, senaryolu modelin hiçbir sonucu hesaplanmadan önce depoya işlenir.
Kurallar sonuç görüldükten sonra değiştirilmez; gerekirse en alttaki "sapmalar" bölümüne tarihle yazılır.*

Dayanak: PR #26 (`docs/onkayit_fay_hafizasi_duzeltme.md`, düzeltilmiş fay hafızası),
PR #27 (`tarihsel/data/marmara_kirilmalar/`, literatür kırılma senaryoları), PR #28 (canlı kayıt).

## 1. Soru

PR #26'nın yapay dünya sınaması, fay hafızası bilgisinin en çok "eski depremler fayın tam hangi kesimini
kırdı?" sorusunda kaybolduğunu gösterdi. PR #27 bu soruya literatürden olasılıklı cevaplar derledi.
Bu çalışma iki şeyi sorar:

1. Literatür senaryoları modele girince Marmara'nın 2026 başından 30 yıllık M≥6,5 olasılıkları değişiyor mu?
2. İstanbul açığındaki Orta Yükselim (Kumburgaz) için iki ihtimal, yani **"1766'dan beri kırılmadı"** ile
   **"1894'te de kırıldı" (Çağatay ve ark. 2025)**, bu olasılıkları ne kadar farklılaştırıyor?

Bu bir duyarlılık çalışmasıdır. Ağırlıklar literatür okumasından gelen önsellerdir; sonuçlar hiçbir
senaryonun doğru olduğunu kanıtlamaz.

## 2. Yöntem (donduruldu)

Model, PR #26'daki **düzeltilmiş, haritasız** sürümdür (`METHODS["duzeltilmis"]`, ortak ağırlık +
sabit başvuru hızı). Tek değişiklik, aşağıdaki olayların örnek kırıklarıdır. Diğer her şey (parçalar,
öncüller, ızgara, K = 200, olay listesi, eşikler, BPT, τ, 30 yıllık hesap, bölge tanımları) aynıdır.

**Senaryo olayları:** `kirilma_senaryolari.csv`'deki 10 deprem (1343, 1509, 1659, 1719, 1754,
1766 Mayıs, 1766 Ağustos, 1894, 1912, 1999). Fay hafızası olay tablosuyla eşleme: 1900 öncesi için
tarihsel katalogda Marmara kutusunda (enlem 40,2-41,2, boylam 26,0-30,7) tarih farkı ≤ 0,1 yıl olan
en yakın olay; 1912 ve 1999 için aletsel katalogda tarih farkı ≤ 0,02 yıl ve M ≥ 7 olan en büyük olay.
Eşleşmeyen olay varsa çalışma durur.

**Kesim → model parçası:** Ana Marmara kolu, GEM'deki ME_TRCS996 (Saros-Ganos-Tekirdağ), ME_TRCS013
(Orta Marmara) ve ME_TRCS012 (İzmit) faylarının kayma hızı ≥ 10 mm/yıl, boylamı 26,0-30,65, enlemi
40,25-41,0 olan parçalarıdır. Her parça, orta noktasının boylamı `parcalar.csv`'deki kesim aralığına
[lon0, lon1) düşen kesime atanır (SAR, GAN, TEK, BYK, OYK, ADA, IZM, IZD). Çınarcık güney kenarı (CGN)
modelin fay ağında yoktur: bu kesimi seçen örnekler modelde hiçbir parçayı kırmaz.

**Örnek başına kırık:** K örneğin her biri için senaryo ağırlıklarına göre bir senaryo çekilir;
uzunluk L ~ Tekdüze(min, max); kırılan parça sayısı n = round(L / ortalama parça boyu), 1 ile senaryonun
parça sayısı arasına kırpılır; n ardışık parça, senaryonun parça zinciri içinde tekdüze rastgele
başlangıçla seçilir. Büyüklük eşiği bu olaylara uygulanmaz (literatür kırığın olduğunu söylüyor).
Tablodaki diğer Marmara depremleri (ör. 1354, 1556, 1737, 1963) eskisi gibi rastgele yerleştirilir.

**Sürümler:**

| ad | açıklama |
|:--|:--|
| temel | PR #26 düzeltilmiş haritasız (senaryosuz), yeniden çalıştırma |
| karma | tablo ağırlıkları olduğu gibi (1894 B = Adalar + Orta Yükselim %20) |
| istanbul_1766 | 1894 B ağırlığı 0, diğer 1894 senaryoları yeniden ölçeklenir: OYK en son 1766'da (ve 1509'da) kırılmış |
| istanbul_1894 | 1894 yalnız B: OYK 1894'te kırılmış |

Her sürüm 3 tohumla çalışır (kırık örnekleme ve süzgeç tohumu 2026, 2027, 2028; aynı tohum bütün
sürümlerde aynıdır, karşılaştırmalar tohum eşlidir).

**Raporlanan büyüklükler** (2026.0'dan 30 yıl, en az bir M≥6,5 başlaması, PR #26 bölüm 5'teki formül):
(a) Ganos-İzmit ana Marmara fayı (boylam 26,0-30,6), (b) Orta Marmara / İstanbul açıkları (27,9-29,3),
(c) yalnız Orta Yükselim parçaları (OYK). Hafızalı ve hafızasız ikisi de yazılır.

## 3. Önceden sabitlenmiş kurallar

**K0 (yeniden üretim, ön koşul):** "temel" sürümün 3 tohum ortalaması PR #26'daki değerlerden
(ana fay %26, Orta Marmara %9; rapordaki değerler yuvarlanmış olduğu için 0,5 puan yuvarlama payıyla) en çok 2 puan sapmalıdır. Sağlanmazsa sonuçlar yazılır ama
yorumlanmaz; önce fark açıklanır.

**K1 (birincil: İstanbul senaryosu sonucu değiştiriyor mu?):** Δ = istanbul_1894 − istanbul_1766,
Orta Marmara 30 yıllık hafızalı olasılık, tohum eşli. "Senaryo seçimi sonucu değiştiriyor" denmesi için
|ortalama Δ| ≥ 2 puan **ve** |ortalama Δ| > 2 × (tohumlar arası standart hata) gerekir. Değilse
"bu modelde iki İstanbul senaryosu 30 yıllık olasılığı anlamlı biçimde ayırmıyor" yazılır.

**K2 (ikincil: literatür bağlantısı sonucu değiştiriyor mu?):** Δ = karma − temel; ana fay ve Orta
Marmara için aynı kural (≥ 2 puan ve > 2 SH).

**K3 (geçmiş veri hangi İstanbul senaryosunu destekliyor?):** 1900-2025 ana şok M≥6,5 hedefleri
(PR #26'daki H1 hedefleri) için, Marmara alt bölgesi parçalarında toplam Bernoulli log olabilirlik farkı
ΔLL = LL(istanbul_1894) − LL(istanbul_1766), 3 tohum ortalaması. |ΔLL| ≥ ln 10 ≈ 2,3 ise
"geçmiş veri o senaryoyu yeğliyor"; değilse "geçmiş veri iki senaryoyu ayırt edemiyor". Marmara'da
1900-2025 arası çok az olay olduğu için ikinci sonuç beklenmektedir; bu bir doğrulama testi değildir.

**K4 (tutarlılık, karar vermez):** Türkiye geneli H1 kazancı (D1 biçimi) karma sürümde temel sürümden
0,01'den fazla düşüyorsa yazılır (bağlantı başka bölgeleri bozmamalı).

Hiçbir sonuç "doğrulandı" diye sunulmaz. Tek gerçek sınama ileriye dönüktür (PR #28'deki canlı kayıt);
bu çalışmanın senaryolu olasılıkları o kayda ancak ayrı bir ön kayıtla eklenebilir.

## 4. Sapmalar

**Sapma 1 (1 Aralık 2026, hiçbir model çalıştırılmadan önce):** 1343 depremi eşleşmedi, çünkü fay hafızası
modeli 1500'de başlıyor (T_C = 1500); 1500 öncesi depremler modelde yok, etkileri başlangıçtaki
"son kırılmadan beri geçen süre" dağılımına gömülü. Bu yüzden 1343 senaryoları kullanılmaz; senaryo
olayları 9 depremdir (1509-1999). Kurallar değişmedi.
