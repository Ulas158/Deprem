# Biriken gerilim modeli geçmişte tuttu mu? Marmara'da üç modelin ileriye doğru sınanması (1500-2025)

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Hiçbir hipotez kanıtsız doğrulanmış sayılmaz.
> Ön kayıt: [`docs/onkayit_ileri_sinama.md`](../docs/onkayit_ileri_sinama.md) (sonuçlardan önce işlendi;
> sapma 1 karar vermeyen bir ek inceleme). Kod: `src/deprem/ileri_sinama.py`, `scripts/ileri_sinama.py`.
> Dayanak: PR #26/#29 (fay hafızası), PR #27 (kırılma senaryoları), PR #30 (biriken gerilim modelleri).

## Kısa özet (sade dille)

- **Nasıl sınandı?** 1500'den 2025'e her yıl başında üç model, yalnız o yıla kadar olmuş depremleri bilerek
  "bu yıl Marmara'da büyük deprem olma olasılığı" verdi. Modeller her depremden sonra kendini güncelledi
  (öğrendi), ama sonraki depremleri hiç görmedi. Sonra 526 yılın 8 deprem yılıyla karşılaştırıldı
  (1509, 1659, 1719, 1754, 1766, 1894, 1912, 1999).
- **Biriken gerilim modeli Poisson'dan daha iyi tutmadı.** Puan farkı −1,7 (Poisson biraz önde). Bu fark
  şans sınırları içinde (p = 0,52). Daha önemlisi: yapay geçmişlerle yapılan güç sınaması, bu veriyle bu
  sınamanın, model doğru olsa bile, onu Poisson'dan ayırt edemeyeceğini gösterdi (güç %0). Yani bu sonuç
  "biriken gerilim yanlış" demek değil; **elimizdeki 8 deprem bu soruyu yanıtlamaya yetmiyor.**
- **Biriken gerilim modeli depremlerin olduğu 8 yılın 8'inde Poisson'dan yüksek olasılık verdi**, ama
  sakin yılların %77'sinde de yüksek verdi. Yani "her zaman biraz daha fazla alarm" veriyor; bu bir zamanlama
  başarısı sayılamaz.
- **En iyi toplam puanı fay hafızası modeli aldı** (Poisson'a göre +6,8; biriken gerilime göre +8,5).
  Ama nedeni depremleri doğru zamanlaması değil: depremlerin olduğu 8 yılın 8'inde de Poisson'dan *düşük*
  olasılık vermişti. Kazancı, sakin yıllarda gereksiz yere yüksek olasılık vermemesinden, yani ortalama
  deprem sıklığını (yılda ~%1,2) gerçeğe (~%1,5) yakın tutturmasından geliyor. Ön kayıtlı kural bu yüzden
  "şanstan ayırt edilemiyor" dedi. Kendi hafızasız eşine göre kazancı yalnız +0,6.
- **Model geçmişten ne öğrendi?** Biriken gerilim modeli 1999'dan sonra fayın "orta düzenli" olduğunu
  öğrendi: α = 0,5 (%49) veya 0,7 (%43). Çok düzenli fay (α = 0,3) erkenden elendi; tamamen düzensiz (0,9)
  %8'e düştü. PR #30'un bulgusuyla uyumlu.
- **Sonuç:** Geçmiş Marmara depremleri, "biriken gerilim" ile "rastgele" arasında karar vermeye yetmiyor.
  Hiçbir model depremlerin zamanını şanstan ayırt edilebilir biçimde önceden göstermedi. Bu, ileride
  tahminlerin canlı olarak kaydedilip (PR #28) yeni depremlerle sınanmasının neden gerekli olduğunu gösteriyor.

![İleriye doğru sınama](figures/ileri_sinama.png)

## 1. Ne yapıldı?

| kod | model | nereden |
|:--|:--|:--|
| P | Poisson (hafızasız): her kesim sabit hızla kırılır | PR #30 |
| R | Biriken gerilim (BPT yenilenme): kırıldıktan sonra olasılık düşer, zamanla yükselir; düzensizlik α ∈ {0,3; 0,5; 0,7; 0,9} geçmişten öğrenilir | PR #30 |
| F | Fay hafızası (düzeltilmiş, senaryolu): Türkiye ölçeğinde ~1.650 parçalı parçacık süzgeci | PR #26 + #29, 3 tohum |

P ve R, PR #30'un 9 Marmara kesimini ve kayma hızından gelen tekrar süresi önselini paylaşır (4.000 örnek).
Her yıl t için örneklerin ağırlığı yalnız t'den önceki kesim kırılmalarıyla güncellenir (sıralı Bayesçi tahmin).
F kendi koduyla, 1900 yerine 1500'den itibaren her yıl tahmin verdi. Uygulama kontrolü: F'nin 2026'dan
30 yıllık ana fay olasılığı %28,3 / %28,4 / %27,7 (3 tohum), PR #29'un "karma" değeri %28,1; İstanbul açıkları
%10,8-%11,3 (PR #29: %11,0). Yani F doğru yeniden kuruldu.

Puan: her yıl için log olabilirlik (olasılık ne kadar iyi tuttu); ΔLL = 2,3 ≈ 10 kat fark.

## 2. Sonuçlar (ön kayıtlı kurallar)

(`reports/tables/ileri_sinama_sonuc.json`)

| kural | karşılaştırma | ΔLL | şans sınaması | karar |
|:--|:--|--:|:--|:--|
| **K1** | biriken gerilim − Poisson | **−1,70** | yapay geçmiş p = 0,52 | şanstan ayırt edilemiyor; **K8: sınama zayıf, sonuç kanıt değil** |
| **K2** | fay hafızası − Poisson | **+6,83** (tohumlar 6,81-6,85) | işaret: 8 deprem yılının 0'ında F > P, p = 1,0 | şanstan ayırt edilemiyor |
| **K3** | biriken gerilim − fay hafızası | **−8,54** | (yok) | fay hafızası daha iyi (kanıt zayıf) |
| K4 | kesim düzeyi: R − P | +0,81 (α = 0,5 sabit: +1,01) | P dünyasında %5-%95: −22,7 … −0,5 | karar vermez; PR #30 K1 (+1,0) ile uyumlu |
| K5 | yalnız 1700-2025 | R−P +0,41; F−P +2,61; R−F −2,21 | | karar vermez |
| K6 | α = 0,5 sabit − Poisson | −3,33 | | karar vermez |
| **K8** | güç: R dünyasında ΔLL(R−P) ≥ 2,3 | **%0** (300 geçmiş) | P dünyasında yanlış alarm %0 | sınama zayıf |

**K8 neden %0?** Yapay geçmişlerde gerçek dünya biriken gerilim modeli olsa bile bölge düzeyi fark
ortanca −1,7 (%5-%95: −2,8 … −1,0); Poisson dünyasında ortanca −1,9 (−3,6 … −1,1). İki dağılım neredeyse
üst üste. Gözlenen −1,70 ikisinin de tam ortasında. "Bu yıl Marmara'nın herhangi bir yerinde büyük deprem"
sorusu, 9 kesimin saatlerini tek sayıda birleştirdiği için, tek tek kesimlerin düzenliliğini neredeyse
tamamen gizliyor. Bu yüzden K1'in sonucu ne çıksaydı da kanıt sayılmayacaktı (önceden yazılan kural).

### Deprem başına (K7)

(`reports/tables/ileri_sinama_depremler.csv`; o yıl başında verilen yıllık olasılık)

| deprem yılı | Poisson | Biriken gerilim | Fay hafızası | Fay hafızası (hafızasız eşi) | R / P |
|:--|--:|--:|--:|--:|--:|
| 1509 | %4,8 | %5,1 | %1,6 | %1,5 | 1,06 |
| 1659 | %4,3 | %5,9 | %1,4 | %1,2 | 1,38 |
| 1719 | %4,2 | %5,1 | %1,3 | %1,2 | 1,23 |
| 1754 | %4,2 | %4,7 | %1,2 | %1,1 | 1,14 |
| 1766 | %4,2 | %4,4 | %1,2 | %1,1 | 1,06 |
| 1894 | %4,0 | %5,3 | %1,3 | %1,1 | 1,32 |
| 1912 | %4,0 | %4,6 | %1,3 | %1,1 | 1,17 |
| 1999 | %3,9 | %5,1 | %1,3 | %1,1 | 1,30 |

Biriken gerilim her deprem yılında Poisson'dan %6-%38 yüksek; ama bütün yılların %77'sinde de yüksek
(ortalama düzeyi daha yüksek). Fay hafızası her deprem yılında kendi hafızasız eşinden %3-%17 yüksek
(8/8; ön kayıt dışı, ΔLL yalnız +0,64).

### Dönemlere göre

(`reports/tables/ileri_sinama_donemler.csv`)

| dönem | deprem yılı | gözlenen yıllık | ort. P | ort. R | ort. F | LL P | LL R | LL F |
|:--|--:|--:|--:|--:|--:|--:|--:|--:|
| 1500-1599 | 1 | %1,0 | %4,7 | %5,6 | %1,3 | −7,8 | −8,7 | −5,5 |
| 1600-1699 | 1 | %1,0 | %4,3 | %5,8 | %1,3 | −7,6 | −8,8 | −5,6 |
| 1700-1799 | 3 | %3,0 | %4,2 | %4,2 | %1,1 | −13,7 | −13,3 | −14,3 |
| 1800-1899 | 1 | %1,0 | %4,1 | %4,7 | %1,2 | −7,4 | −7,7 | −5,6 |
| 1900-2025 | 2 | %1,6 | %4,0 | %4,1 | %1,1 | −11,5 | −11,2 | −10,1 |

P ve R'nin bölge olasılığı gerçek sıklığın yaklaşık 3 katı: kesimler bağımsız sayıldığı için çok kesimli
tek bir deprem (ör. 1912: üç-dört kesim) birkaç ayrı deprem gibi beklenir (ön kayıtta yazılan sınır).
Bu, iki modeli eşit etkiler; F'nin toplam puandaki üstünlüğünün büyük kısmı buradan gelir.
Yalnız 1700-1799'da (üç deprem yılı) yüksek alarm veren P ve R, F'den iyi puan aldı.

### Öğrenilen düzensizlik (α)

(`reports/tables/ileri_sinama_alfa.csv`; her depremden sonraki yıl, biriken gerilim modelinin α ağırlıkları)

| sonraki yıl | 0,3 | 0,5 | 0,7 | 0,9 |
|:--|--:|--:|--:|--:|
| 1510 (önsel) | 0,15 | 0,40 | 0,30 | 0,15 |
| 1660 | 0,05 | 0,24 | 0,37 | 0,34 |
| 1755 | 0,00 | 0,06 | 0,29 | 0,66 |
| 1767 | 0,01 | 0,20 | 0,40 | 0,39 |
| 1913 | 0,00 | 0,42 | 0,44 | 0,14 |
| 2000 | 0,00 | 0,50 | 0,42 | 0,08 |

1754 ve 1766'nın kısa aralıkları modeli bir ara "düzensiz" (0,9) tarafına itti; 1894, 1912 ve 1999 onu
yeniden "orta düzenli" tarafa getirdi.

## 3. Sınırlar

- **Az veri:** 526 yılda 8 deprem yılı. Güç sınaması, bölge düzeyindeki bu sorunun bu veriyle
  yanıtlanamayacağını gösterdi.
- **Geleceğin bilgisi:** Kayma hızları (GPS) ve kırılma senaryoları bugünün bilgisi; 1600'de bilinemezdi.
  Tüm modellere eşit girer.
- **Katalog eksikliği:** 1500-1700 arası kaçmış depremler olabilir (K5: 1700 sonrası farklar küçük, aynı yönde).
- **Hedef farkı:** F'nin hedefi M≥6,5 başlama ve kendi kataloğu Marmara kutusunda 9 dışında başka olayları da
  içeriyor (ör. 1556, 1737, 1855, 1935, 1963, 1964, 1975, 2025 Silivri M6,2); bunları "bilir" ama sonuçta sayılmaz.
- **Kesim bağımsızlığı:** P ve R'nin bölge olasılığını şişiriyor (yukarıda).

## 4. Sonraki adım için öneri

Bu tür geriye dönük sınamalar Marmara'da daha fazla güç kazanamaz (deprem sayısı sabit). Ayırt edici
kanıt ancak (a) ileriye dönük canlı kayıttan (PR #28), (b) daha çok fayı kapsayan bir havuzdan (ör. tüm
Kuzey Anadolu Fayı'nın 1939-1999 dizisi) ya da (c) paleosismolojik uzun kayıtlardan gelebilir.
