# Ön kayıt: Marmara'da üç modelin ileriye doğru (adım adım) sınanması, 1500-2025

*Yazılış: 2 Aralık 2026. Bu dosya, bu sınamanın hiçbir sonucu (olasılık, puan, fark, p değeri)
hesaplanmadan önce depoya işlenir. Kurallar sonuç görüldükten sonra değiştirilmez; gerekirse en
alttaki "sapmalar" bölümüne tarihle ve gerekçesiyle yazılır.*

Dayanak: PR #26 (düzeltilmiş fay hafızası), PR #27 (tarihsel kırılma senaryoları), PR #29 (senaryolu
fay hafızası), PR #30 (biriken gerilim / yenilenme modelleri).

**Önceden bilinenler (açıkça yazılır):** Deprem listesi (1509, 1659, 1719, 1754, 1766 Mayıs, 1766 Ağustos,
1894, 1912, 1999). PR #30'un geriye dönük sınaması (K1): kesim düzeyinde, μ yalnız kayma hızından,
BPT α = 0,5 ile Poisson arasında ln BF = +1,0 ("ayırt edilemiyor"); α = 0,3 −4,1; en uyumlu α ≈ 0,7.
PR #26/#29 modelinin öğrendiği düzensizlik α ≈ 0,9. Bu sınamanın **yeni** kısımları: (i) bölge düzeyinde
"bu yıl Marmara'da büyük deprem olacak mı" sorusu, (ii) parametrelerin (α, μ) yalnız o yıla kadarki
depremlerden öğrenilmesi, (iii) fay hafızası modelinin (PR #26/#29) 1500'den itibaren aynı sınamaya
sokulması, (iv) farkın şanstan ayrılıp ayrılmadığının yapay geçmişlerle sınanması.

## 1. Soru

Her yıl başında, yalnız o yıla kadar olmuş depremleri bilen üç model "bu yıl Marmara'da büyük deprem
olma olasılığı" verir. 1500-2025 boyunca gerçekleşenle karşılaştırıldığında:

1. Biriken gerilim (yenilenme, BPT) modeli, hafızasız Poisson'dan daha iyi puan alıyor mu?
2. Fay hafızası modeli (PR #26/#29) Poisson'dan ve yenilenme modelinden daha iyi puan alıyor mu?
3. Farklar şanstan ayırt edilebiliyor mu?

## 2. Gözlem (donduruldu)

- **Dönem:** 1500-2025 (dahil), yıllık adım. Kayıt başlangıcı 1500 (PR #29 ve #30 ile aynı). 1343 kullanılmaz.
- **Bölge düzeyi sonuç (birincil):** y_t = 1, t yılında `kirilma_senaryolari.csv`'deki 9 depremden
  en az biri olduysa. 1766'da iki deprem aynı yılda: bu yıl tek "1" sayılır. Toplam 8 "deprem yılı".
  Bu sonuç senaryo seçiminden bağımsızdır (hangi kesimin kırıldığını bilmeyi gerektirmez).
- **Kesim düzeyi sonuç (ikincil):** her kesim ve yıl için "bu kesim bu yıl kırıldı mı" (PR #30 bölüm 6 ile aynı;
  senaryo belirsizliği her örnekte senaryo çekilerek taşınır).

## 3. Modeller (donduruldu)

Ortak kesimler: PR #30'un 9 kesimi (SAR, GAN, TEK, BYK, OYK, ADA, CGN, IZM, IZD).
Ortak önsel μ: PR #30 kayma hızı kaynağı (`yenilenme.mu_kayma`), J = 4.000 örnek, tohum 2026.
Her örnek j bir senaryo geçmişi (PR #27 tablo ağırlıkları, `gecmis_ornekle(..., "karma")`) ve bir μ vektörü taşır.

**Öğrenme (yalnız geçmişle):** t yılının tahmini için örnek (ve α) ağırlıkları
w_j(t) ∝ önsel × exp(LL_j(1500 … t−1)) olur; LL_j, kesim düzeyinde t'den önceki yılların Bernoulli
log olabilirliğidir (PR #30 `geriye_donuk_LL` ile aynı terimler). Yani t yılına kadar olan depremler hem
tekrar süresini (μ) hem düzensizliği (α) hem de geçmiş senaryoları günceller; t yılı ve sonrası hiç kullanılmaz.

| kod | model | ayrıntı |
|:--|:--|:--|
| **P** | Poisson (hafızasız) | kesim başına sabit hız 1/μ_j; μ yukarıdaki gibi öğrenilir |
| **R** | Biriken gerilim (BPT yenilenme) | α ∈ {0,3; 0,5; 0,7; 0,9}, önsel ağırlıklar PR #30 ağacından (0,15; 0,40; 0,30; 0,15); α ve μ birlikte öğrenilir. Son kırılma bilinmiyorsa PR #30'un açık aralık formülü |
| **F** | Fay hafızası (PR #26 düzeltilmiş + PR #29 "karma" senaryo bağlama) | kendi kodu olduğu gibi (`fault_memory.apply_event_fixed`, `forecast_year`, `fay_senaryo.bagla`); 1900 yerine 1500'den itibaren her yıl tahmin. Kendi parametre öğrenmesi kendi içindedir (yalnız t'den önceki depremler). Tohum 2026, 2027, 2028; üç tohumun yıllık olasılıkları ortalanır |
| R0,5 | (ikincil) BPT α = 0,5 sabit | yalnız μ öğrenilir |

**Bölge olasılığı:**
- P, R: örnek j için p_j(t) = 1 − Π_s (1 − h_js(t)) (kesimler bağımsız), sonra Σ_j w_j(t) p_j(t).
  Çok kesimli depremler bağımsız kesim kırılmaları gibi sayılır (PR #30 ile aynı sınır); bu her iki
  modelde aynı biçimde bölge olasılığını büyütür.
- F: PR #29 `puanla` ile aynı dönüşüm: parça başına başlama olasılığı q = pR × min(1, L_parça/L_kırık),
  q ← (1 − 0,1) q + 0,1 q_P (modelin taban karışımı), bölge olasılığı 1 − exp(−Σ q), parçalar: PR #29'un
  "ana" kutusu (Marmara alt bölgesi, v ≥ 10 mm/yıl, boylam 26,0-30,6). F'nin hedefi M ≥ 6,5 başlamadır.
- Olasılıklar [10⁻⁶; 1 − 10⁻⁶] aralığına kırpılır.

## 4. Puan ve kurallar (donduruldu)

Puan: log olabilirlik LL = Σ_t [y_t ln p_t + (1 − y_t) ln(1 − p_t)], 1500-2025.
Fark ΔLL(A − B) > 0 ise A daha iyi. ΔLL = 2,3 ≈ 10 kat olabilirlik oranı.

**Şans sınaması (yapay geçmiş):** Kaybeden modelin dünyasında, kazananın bu kadar fark alma olasılığı.
- P dünyası: her yapay geçmişte bir μ vektörü önselden çekilir, her kesim bağımsız Poisson; 1500-2025
  yapay kesim geçmişi üretilir; bölge sonucu "en az bir kesim kırıldı" yılıdır. Yalnız bölge düzeyinde
  8 ± 4 deprem yılı (4-12) olan geçmişler kullanılır (gerçeğe benzer veri miktarı). 300 geçmiş.
- R dünyası: aynı, ama her kesim BPT yenilenme, α önselden (PR #30 ağacı) çekilir; süreç 0. yıldan başlar
  (`yenilenme.yapay_gecmis`). 300 geçmiş.
- Her yapay geçmişe P ve R aynen (aynı önsel örnekleri ve öğrenme) uygulanır; ΔLL(R − P) dağılımı bulunur.
- p değeri (tek yönlü): P dünyasında ΔLL(R − P) ≥ gözlenen olan geçmişlerin oranı (R kazandıysa);
  R kazanmadıysa, R dünyasında ΔLL(P − R) ≥ gözlenen oranı.
- F bu yapay sınamaya sokulmaz (Türkiye ölçeğinde, her çalışma dakikalar sürüyor). F'nin farkları için
  şans sınaması **deprem yılı başına işaret sınaması**dır: 8 deprem yılında F, P'den yüksek olasılık
  verdi mi; tek yönlü binom p (8 denemede ≥ k). Aynı işaret sınaması R − P için de ikincil olarak verilir.

| kural | ne | karar |
|:--|:--|:--|
| **K1** (birincil) | Bölge düzeyi ΔLL(R − P) | ΔLL ≥ 2,3 **ve** p < 0,05 → "biriken gerilim modeli Poisson'dan daha iyi, şansla açıklanması zor"; ΔLL ≤ −2,3 ve p < 0,05 → "Poisson daha iyi"; diğer durumlar → "şanstan ayırt edilemiyor" |
| **K2** | Bölge düzeyi ΔLL(F − P) | |ΔLL| ≥ 2,3 ve işaret sınaması p < 0,05 → kazanan; değilse "ayırt edilemiyor" |
| **K3** | Bölge düzeyi ΔLL(R − F) | |ΔLL| ≥ 2,3 → kazanan (şans sınaması yok, "kanıt zayıf" diye yazılır); değilse "ayırt edilemiyor" |
| K4 (ikincil) | Kesim düzeyi ΔLL(R − P) | karar vermez; PR #30 K1 ile karşılaştırma |
| K5 (ikincil) | Yalnız 1700-2025 (katalog daha güvenilir) bölge düzeyi ΔLL'ler | karar vermez |
| K6 (ikincil) | R0,5 vs P bölge düzeyi | karar vermez |
| K7 (ikincil) | Deprem başına tablo: her deprem yılında üç modelin verdiği yıllık olasılık ve "kaç kat" (Poisson'a göre) | karar vermez |
| K8 (güç) | R dünyasında ΔLL(R − P) ≥ 2,3 olan geçmişlerin oranı | %50'nin altındaysa K1, ne çıkarsa çıksın, "sınama zayıf; sonuç kanıt değil" diye raporlanır |

Ayrıca, açıklama için: R'nin öğrendiği α'nın zaman içindeki ağırlıkları (her deprem sonrası).

## 5. Sınırlar (önceden)

- **Az veri:** 526 yılda 8 deprem yılı. Çok güçlü bir model bile bu kadar veriyle kesin üstünlük gösteremeyebilir (K8 bunu ölçer).
- **Gizli geleceğin bilgisi:** Kayma hızları (GPS) ve kırılma senaryoları bugünün bilgisidir; 1600'deki biri
  bunları bilemezdi. Bu tüm modellere eşit biçimde girer; mutlak puanları iyimser yapabilir, karşılaştırmayı daha az etkiler.
- **Katalog eksikliği:** 1500-1700 arasında kaçmış büyük depremler olabilir; yenilenme modelinin
  "sessiz" sandığı kesimler aslında kırılmış olabilir (K5 bunun için).
- F'nin hedefi (M ≥ 6,5 başlama, Türkiye ölçeğinde katalog) ve sonuç listesi (PR #27'nin 9 depremi)
  birebir aynı şey değildir; F'nin kendi kataloğunda Marmara'da başka olaylar varsa onları da "bilir"
  ama onlar sonuçta sayılmaz. Bu, rapor edilir.
- Kesim bağımsızlığı varsayımı.

## Sapmalar

(Henüz yok.)

**Sapma 1 (2 Aralık 2026, sonuçların bir kısmı görüldükten sonra; karar vermeyen ek inceleme):**
F'nin ilk tohumu bittiğinde F'nin Poisson'dan belirgin iyi puan aldığı, ancak P ve R'nin bölge düzeyinde
ortalama yıllık olasılığı (~%4-5) gözlenenden (~%1,5) çok yüksek verdiği, F'nin ise (~%1,2) gerçeğe yakın
olduğu görüldü. Farkın "hafızadan" mı yoksa "ortalama seviyeden" mi geldiğini ayırmak için iki ek tablo
eklendi: (a) F'nin kendi hafızasız eşi FP (aynı ızgara ağırlıkları ve aynı μ ile Poisson; `forecast_year`
çıktısı `pP`, bölgeye aynı dönüşümle) ve F − FP farkı; (b) dönem başına ortalama yıllık olasılıklar.
Bunlar ön kayıt dışıdır, karar vermez; K1-K8 kuralları ve kararları değişmez.
