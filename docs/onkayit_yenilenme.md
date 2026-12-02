# Ön kayıt: Marmara için biriken gerilim (yenilenme) modelleri ve mevcut modellerle karşılaştırma

*Yazılış: 1 Aralık 2026. Bu dosya, yenilenme modellerinin hiçbir sonucu (olasılık, geriye dönük puan,
güç analizi) hesaplanmadan önce depoya işlenir. Kurallar sonuç görüldükten sonra değiştirilmez;
gerekirse en alttaki "sapmalar" bölümüne tarihle ve gerekçesiyle yazılır.*

Dayanak: PR #25 (Marmara yıllık olasılık + ETAS), PR #26 (düzeltilmiş fay hafızası), PR #27 (tarihsel
kırılma senaryoları, `tarihsel/data/marmara_kirilmalar/`), PR #29 (senaryolu fay hafızası).

**Önceden bilinenler (açıkça yazılır):** Tarihsel deprem listesi ve PR #29'un sonuçları (İstanbul
açıkları 30 yılda M≥6,5 başlaması ~%11, ana fay ~%28; modelin öğrendiği düzensizlik α ≈ 0,9) bu
kurallar yazılırken biliniyordu. Yayımlanmış değerler (`marmara_olasilik_karsilastirma.md`):
İstanbul yakını M≥7, 30 yıl: Poisson %21-%35, süre + gerilme %41-%47; tüm Marmara M≥7 (Parsons 2004,
2004-2034): Poisson %38, yenilenme %44 ± 18, yenilenme + gerilme %53 ± 18.

## 1. Soru

Literatür İstanbul için 30 yılda yaklaşık %40-%50 veriyor; bizim modelimiz ~%11. İki soru:

1. **Fark nereden geliyor?** Aynı tarihsel kırılma senaryolarıyla, literatürün kullandığı türden
   kesim bazlı yenilenme modelleri (BPT, lognormal, Weibull) kurulduğunda hangi varsayım (hedef tanımı,
   tekrar süresi, düzenlilik α, 1999'un gerilme etkisi) sayıyı ne kadar değiştiriyor?
2. **Veri hangisini destekliyor?** 1500-2025 Marmara büyük deprem geçmişi, "fay düzenli tekrarlar
   (zamana bağlı)" modelini "depremler rastgele (Poisson)" modeline karşı ayırt edebiliyor mu?
   Ayırt edemiyorsa, bu sınamanın gücü ne kadar?

## 2. Kesimler ve geçmiş (donduruldu)

**Kesimler:** `parcalar.csv`'deki 9 kesim: SAR, GAN, TEK, BYK, OYK, ADA, CGN, IZM, IZD. Model kesim
düzeyindedir: bir senaryo bir kesimi listeliyorsa o kesim o depremde tamamen kırılmış sayılır.

**Geçmiş:** `kirilma_senaryolari.csv`'deki 1500 sonrası 9 deprem (1509, 1659, 1719, 1754, 1766 Mayıs,
1766 Ağustos, 1894, 1912, 1999). 1343 kullanılmaz (PR #29 sapma 1 ile aynı gerekçe: kayıt başlangıcı 1500).
Her Monte Carlo örneği her deprem için bir senaryoyu tablo ağırlığıyla çeker ("karma"). Duyarlılık:
`fay_senaryo.senaryo_tablosu("istanbul_1766")` ve `("istanbul_1894")`.

**Kayıt başlangıcı:** 1500'den beri kırılmamış görünen bir kesim için son kırılma "1500'den önce,
bilinmiyor" sayılır ve durağan yenilenme sürecinin açık aralık formülü kullanılır:
P(Δ içinde | 1500'den beri yok) = 1 − G(e₀ + Δ) / G(e₀), G(w) = ∫_w^∞ S(u) du, e₀ = t − 1500.

2025 Silivri M6,2 kırılma sayılmaz (M < 6,5); ayrı bir düğümde ele alınır (bölüm 4).

## 3. Modeller (donduruldu)

Kesim s için tekrar süresi ortalaması μ_s ve düzensizlik (değişim katsayısı) α ile:

| model | dağılım |
|:--|:--|
| BPT | ters Gauss, ortalama μ, değişim katsayısı α |
| Lognormal | σ_ln = √ln(1+α²), ortalama μ |
| Weibull | biçim k, Γ(1+2/k)/Γ(1+1/k)² − 1 = α², ortalama μ |
| Poisson | üstel, ortalama μ (hafızasız) |

Koşullu olasılık (son kırılma biliniyorsa): P = 1 − S(e + Δ) / S(e), e = t₀ − son kırılma (+ saat kayması).

**μ_s için iki kaynak:**
- *Kayma hızı:* μ_s = D_s / V. Doğrultu atımlı kesimler için V ~ Tekdüze(15, 25) mm/yıl (bir örnekte
  tüm doğrultu atımlı kesimlerde ortak; GEM ana Marmara kolu 21,4 [15; 27,9], GPS 15-25), D_s ~ Tekdüze(2,5; 4,5) m
  (her kesimde ayrı; 1912 karada 4-5,5 m en büyük, 1999 ortalama ~3 m). CGN (normal bileşenli):
  V ~ Tekdüze(2, 8) mm/yıl, D ~ Tekdüze(1,0; 2,5) m.
- *Tarihsel sıklık:* örnekteki geçmişte kesimin 1500-2025 kırılma sayısı n_s; λ_s ~ Gama(n_s + 0,5; 526 yıl)
  (Jeffreys), μ_s = 1/λ_s. Bu kaynak aynı veriyi kullandığı için geriye dönük sınamanın birincil
  analizinde **kullanılmaz** (yalnız ikincil, sızıntı açıkça yazılarak).

**Hedefler:**
- **T1, İstanbul açığı çekirdek:** OYK + ADA (Kumburgaz/Orta Yükselim + Adalar). Her biri ~45 km;
  Wells ve Coppersmith (1994) ile tam kesim kırılması ≈ M7,0. Literatürün "İstanbul yakını M≥7" tanımına en yakın.
- **T2, İstanbul açıkları geniş:** BYK + OYK + ADA + CGN (PR #29'un İstanbul açıkları kutusuna en yakın).
- **T3, ana Marmara fayı:** SAR, GAN, TEK, BYK, OYK, ADA, IZM, IZD.
- **T4, Marmara Denizi (Parsons 2004 karşılaştırması):** SAR, GAN, TEK, BYK, OYK, ADA, CGN.

Grup olasılığı: ana yol kesimler bağımsız, P = 1 − Π(1 − P_s); alternatif tam bağımlı, P = max P_s.

## 4. Gerilme saati (1912, 1999) ve 2025 Silivri

**Saat kayması (Parsons 2004; Murru vd. 2016 türü):** Bir kesimin son kırılmasından sonra olan ve o
kesimi kırmayan 1912 ve 1999 depremlerinin kesimde yarattığı ortalama ΔCFF hesaplanır (cutde, yarı uzay,
düşey doğrultu atımlı kaynaklar: 1999 İzmit 29,05-30,60 D, 0-18 km, 3,5 m; 1912 SAR+GAN+TEK, 0-15 km,
4 m; alıcı: kesim boyunca 10 km derinlikte 5 km aralıklı noktalar, sağ yanal, μ' = 0,4, ±1 MPa kırpma).
Kayma: Δt_s = ΔCFF_s / Δσ × μ_s, Δσ ~ LogTekdüze(2, 5) MPa. Δt yalnız yenilenme dallarında uygulanır.

**2025 Silivri M6,2:** iki dal. (a) etkisiz; (b) OYK'nin saati moment oranında geri alınır:
Δt = −(M₀(6,2) / M₀(OYK tam kırılma)) × μ_OYK; M₀(OYK) Wells ve Coppersmith'in L = 46 km ile verdiği M'den.

## 5. Mantık ağacı (ağırlıklar donduruldu)

| düğüm | dallar ve ağırlıklar |
|:--|:--|
| zaman modeli | Poisson 0,25 · BPT 0,35 · Lognormal 0,20 · Weibull 0,20 |
| α (yenilenme dalları) | 0,3: 0,15 · 0,5: 0,40 · 0,7: 0,30 · 0,9: 0,15 (0,9 = PR #26/#29'un öğrendiği değer) |
| μ kaynağı | kayma hızı 0,5 · tarihsel sıklık 0,5 |
| gerilme saati (1912, 1999) | var 0,5 · yok 0,5 |
| 2025 Silivri | etkisiz 0,5 · moment oranında geri alma 0,5 |
| kesim bağımlılığı | bağımsız 0,7 · tam bağımlı 0,3 |
| tarihsel senaryolar | PR #27 tablo ağırlıkları ("karma"), örnek başına çekilir |

Ağaç, dalları ağırlıklarla örnekleyen Monte Carlo ile birleştirilir (N = 40.000; tohum 2026).
Başlangıç t₀ = 2026,0 (PR #29 ile karşılaştırılabilir); pencereler 1, 10, 30, 50 yıl.
Rapor edilen: ağırlıklı ortalama ve %5-%95 aralığı (örnekler arası dağılım).

## 6. Geriye dönük sınama (birincil, donduruldu)

- **Dönem:** 1500-2025, yıllık adım, 9 kesim. Her yıl ve kesim için yalnız o yıldan önceki geçmişle
  1 yıllık koşullu olasılık h; gözlem x = o yıl kesim kırıldı mı. Log olabilirlik
  LL = Σ [x ln h + (1 − x) ln(1 − h)].
- **Parametreler:** μ yalnız kayma hızı kaynağından (veriden bağımsız). Saat kayması yok.
- **Belirsizliğin birleştirilmesi:** J = 4.000 ortak örnek (senaryo + μ); her model için
  ln Z = logmeanexp_j(LL_j) (senaryo ağırlıkları kanıta göre sonsal sayılır; tekdüze önsel yaklaşımı).
  Tüm modeller aynı örnekleri kullanır.
- **Birincil karşılaştırma (K1):** ln BF = ln Z(BPT, α = 0,5) − ln Z(Poisson).
  ln BF ≥ +2,3 → "zamana bağlılık destekleniyor"; ≤ −2,3 → "Poisson destekleniyor"; arada → "veri ayırt edemiyor".

## 7. Sınamanın gücü (donduruldu)

Yapay geçmişler: her dünyada μ_s kayma hızı önselinden çekilir, her kesim bağımsız bir yenilenme süreci
(0. yıldan başlar, 1500-2025 penceresi alınır). Gerçek dünyalar: BPT α = 0,5 (200 dünya), BPT α = 0,3 (100),
Poisson (200). Her dünyaya birincil sınamanın aynısı (senaryo belirsizliği yok, μ önselden J = 2.000) uygulanır.
**K2:** BPT α = 0,5 dünyalarının ≥ %50'sinde ln BF ≥ +2,3 değilse sınama "düşük güçlü" sayılır ve K1
sonucu, ne çıkarsa çıksın, "kanıt değil" diye raporlanır. Poisson dünyalarında yanlış alarm oranı da (ln BF ≥ 2,3) raporlanır.

## 8. Kurallar

| kural | ne | karar ölçütü |
|:--|:--|:--|
| K0 | Uygulama kontrolü: dağılımların ortalama ve CoV'si; Parsons 2004 benzeri kurulum (t₀ = 2004, T4, BPT α = 0,5, kayma hızı μ, saat kayması yok, bağımsız) | ortalama ± %2 ve CoV ± 0,02 içinde; T4 ortalaması Parsons'ın %44 ± 18 aralığında (%26-%62). Sağlanmazsa hata aranır, sonuçlar yayımlanmaz |
| K1 | Geriye dönük: BPT 0,5 vs Poisson | bölüm 6 |
| K2 | Güç | bölüm 7 |
| K3 | En iyi α (ikincil): {0,3; 0,5; 0,7; 0,9} × {BPT, LN, WBL} ve Poisson için ln Z | karar vermez; |Δ ln Z| ≥ 2,3 değilse "ayırt edilemiyor" |
| K4 | Mantık ağacı T1 30 yıl, literatür (Murru 2016 %47; Parsons 2004 İstanbul %41) ile | literatür değeri bizim %5-%95 aralığımızdaysa "uyumlu" |
| K5 | Farkın ayrıştırılması (PR #29 %11 → literatür): her adım tek varsayım değiştirir | karar vermez, tablo |
| K6 | Veriyle güncellenmiş ağaç (ikincil): zaman modeli ve α düğümlerinin ağırlıkları × Z (K3) | karar vermez; birincil sayı bölüm 5 ağacıdır |
| K1b | İkincil: K1'in tarihsel sıklık μ'yle tekrarı (sızıntılı) | karar vermez |

## 9. Sınırlar (önceden)

- Kesim bazlı, kesimler arası etkileşim yalnız saat kayması düğümünde. Çok kesimli kırılmalar
  bağımsız kesim kırılmaları gibi puanlanır (kanıtı abartabilir; güç analizi aynı varsayımla yapılır).
- Senaryo ağırlıkları uzman yargısıdır; tarihsel katalog 1500-1700 için eksik olabilir.
- Büyüklük kesim uzunluğundan kaba bir ölçekleme ile (≈ M7) verilir; PR #29'un M≥6,5 "başlama"
  tanımıyla birebir aynı şey değildir.

## Sapmalar

**Sapma 1 (1 Aralık 2026, hiçbir sonuç hesaplanmadan önce; K5'in adımlarının belirlenmesi):**
K5 ayrıştırması T1, 30 yıl, t₀ = 2026,0 için şu sırayla yapılır (her adım bir varsayımı değiştirir):
(1) BPT α = 0,5, kayma hızı μ, gerilme saati var, bağımsız (literatür benzeri) → (2) gerilme saati yok →
(3) α = 0,9 (bizim modelin öğrendiği) → (4) Poisson → (5) μ × e^0,8 ≈ × 2,2 (PR #26/#29 modelinin öğrendiği
ε_g = +0,8 tekrar süresi uzatması; `fault_memory_marmara_2026.csv`'de orta Marmara parçalarının hafızasız
30 yıllık olasılığı ~%10, yani parça başına μ ≈ 285 yıl olduğu bu tablodan görüldü) → (6) PR #29'un kendi değeri
(İstanbul açıkları kutusunda M≥6,5 **başlama**, %11). Aynı adımlar T2 için de verilir. K5 karar vermez.

**Sapma 2 (1 Aralık 2026; K0 başarısız olduktan sonra, geriye dönük sınama, güç ve ağaç sonuçları
hesaplanmadan önce):** K0'ın Parsons 2004 benzeri kontrolü aralık dışında kaldı: T4, 2004-2034, BPT α = 0,5
ortalaması **%83** (Poisson %68; Parsons: %44 ± 18 ve Poisson %38). Kod hatası aranırken dağılımlar ve
Poisson formülü elle doğrulandı (T4 Poisson = 1 − exp(−30 Σ 1/μ_s) = %68, beklenenle aynı). Neden yapısal:
"kesimler bağımsız" birleşimi, birkaç kesimi birlikte kıran **tek bir depremi** birden çok bağımsız deprem
gibi sayıyor. Tarihsel senaryolarda bir deprem ortalama ~2 kesim kırıyor (T4'te 12,8 kesim kırılması / 6,3 deprem).
Düzeltme: "bağımsız" dalı **"olay düzeltmeli"** dal ile değiştirilir:
P_grup = 1 − Π_s (1 − P_s)^(1/k_h), k_h = hedefteki kesim kırılması sayısı / hedefe dokunan deprem sayısı,
tablo ağırlıklarıyla beklenen değer (sabit): T1 1,44 · T2 1,47 · T3 2,03 · T4 2,03. Poisson için bu, olay
hızının tam karşılığıdır. Ağaç ağırlıkları aynı kalır (olay düzeltmeli 0,7 · tam bağımlı 0,3). Eski bağımsız
birleşim sonuçları yalnız bilgi için raporlanır. K0'ın ikinci bileşeni bu düzeltmeyle yeniden çalıştırılır;
yine aralık dışında kalırsa sonuçlar "K0 sağlanmadı" etiketiyle yayımlanır ve nedeni tartışılır
(ilk kuraldaki "yayımlanmaz" yerine, çünkü sebep artık biliniyor ve rapor edilmesi gerekiyor).
Geriye dönük sınama kesim düzeyinde olduğu için bu değişiklikten etkilenmez.

**Not 3 (sonuçlardan sonra, karar vermeyen ek kontrol):** Güç sınamasının yapay dünyaları gerçek tarihten
daha sık kırıldığı (27'ye karşı 17 kesim kırılması) görüldükten sonra, tekrar süreleri 1,55 ile çarpılmış
300 yapay dünyayla (BPT 0,5, BPT 0,7, Poisson; 100'er) aynı sınama tekrarlandı. Bu ek kontrol ön kayıtta yoktu,
hiçbir kuralın kararını değiştirmez ve raporda öyle etiketlenir.
