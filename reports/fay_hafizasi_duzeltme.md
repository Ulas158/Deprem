# Fay hafızası modelindeki hatanın düzeltilmesi ve sızıntı sınaması

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Hiçbir hipotez kanıtsız doğrulanmış sayılmaz.
> Ön kayıt: [`docs/onkayit_fay_hafizasi_duzeltme.md`](../docs/onkayit_fay_hafizasi_duzeltme.md)
> (sonuçlardan önce işlendi; sapma 1, gerçek veri sonucundan önce eklendi).
> Önceki çalışmalar: PR #24 (`reports/fault_memory.md`), PR #25 (`reports/marmara_yillik.md`, bölüm 4).

## Kısa özet (sade dille)

- **Hata düzeltildi.** PR #24'teki model, yeri tam bilinmeyen depremlerde "bu fay parçası kırıldı" diyen
  senaryoları neredeyse tamamen eliyordu (1999 İzmit'te senaryoların %59-%95'i kırılma diyor, ağırlığın
  %0,1-%1,6'sını alıyordu). Artık bir depremin kırdığı parçalar birlikte değerlendiriliyor ve deprem
  "yok sayılmıyor".
- **PR #25'teki hızlı düzeltme de hatalıydı.** Gerçeği bilinen yapay dünyalarda denendiğinde, o düzeltme
  fayların tekrar süresini sistematik olarak uzatıyordu (hafıza olan dünyada bile kazanç −0,14). Bu yüzden
  sağlam bir düzeltme yazıldı ve gerçek veriye bakmadan önce kayda geçirildi.
- **Yöntem yapay dünyalarda sınavı geçti.** 12 hafızasız dünyada hafıza "uydurmadı" (ortalama −0,016);
  12 hafızalı dünyada hafızayı yakaladı (ortalama +0,023, p = 0,002). Eski (hatalı) yöntem hafızalı
  dünyalarda hiçbir şey yakalayamıyordu (+0,001).
- **Gerçek veride ön kayıtlı eşik geçildi ama bu kanıt sayılmıyor.** Harita kullanmayan düzeltilmiş model,
  hafızasız modelden olay başına +0,060 (≈ %6), ETAS'tan +0,064 daha iyi; ön kayıtlı test p = 0,001 diyor.
  Ancak aynı test hafıza olmayan yapay dünyalarda %25 oranında yanlış alarm verdi (olması gereken %5).
  Gerçek sonucu bu yapay dünyalarla karşılaştırınca 12 dünyanın birinde aynı büyüklükte "kazanç" şansla
  çıktı: gerçekçi p ≈ 0,15. **Sonuç: düzeltilmiş hafıza modeli olumlu bir eğilim gösteriyor ama bu,
  şansla ayırt edilemiyor.**
- **Diri Fay Haritası'nın ek katkısı sızıntıyla açıklanabilir.** Harita kullanılınca kazanç +0,022 artıyor;
  hafıza olmayan yapay dünyalarda yalnız sızıntı ve şans bu kadarını (en çok +0,053'e kadar) üretiyor.
  Yani haritalı sürümün üstünlüğü kanıt değil.
- **Bilgi nerede kayboluyor?** Yapay dünyalarda "her şeyi bilen" model olay başına ortalama +0,05
  (bazı dünyalarda +0,25) kazanabilirken yöntem +0,02'de kalıyor. Asıl kayıp, eski depremlerin fayın tam
  hangi kesimini kırdığının bilinmemesi: kırık yerleri doğru verilince kazanç kabaca ikiye katlanıyor.
  Fay hafızası araştırmasının ilerlemesi için gereken şey daha akıllı model değil, eski kırıkların yerine
  dair veri (paleosismoloji, tarihsel kırık haritaları).
- **Marmara (2026 başından 30 yıl):** düzeltilmiş modelde hafıza sonucu neredeyse hiç değiştirmiyor.
  Ganos-İzmit ana fayında en az bir M≥6,5 başlaması %26 (hafızasız %25), İstanbul açıklarında %9 (%9).
  PR #25'teki 2027 olasılıkları bu düzeltmeden etkilenmiyor (orada mekanik ve hafıza ana sayılara
  katılmamıştı; hafıza tabanı değişse de 30 yıllık sayılar birkaç puan içinde kalıyordu).

## 1. Ne düzeltildi?

| | PR #24 (eski) | PR #25 hızlı düzeltme | bu çalışma |
|:--|:--|:--|:--|
| kırıldı diyen örneğin olay terimi | f(Δt) ≈ 1/μ | f(Δt)·μ | f(Δt) / r_s (r_s: parçanın sabit başvuru hızı) |
| bir depremin kırdığı parçalar | parça parça ayrı ağırlık | ayrı | **birlikte**: ortak ağırlık ve yeniden örnekleme |
| sorun | kırılmalar yok sayılıyor | μ'si uzun örnekler ödüllendiriliyor | yapay dünyalarda yanlılık yok (V1) |

Ayrıntı: ön kaydın 2. bölümü ve sapma 1. Kod: `src/deprem/fault_memory.py` (`apply_event_fixed`),
yapay dünyalar: `src/deprem/fault_memory_synth.py`.

İzmit kontrolü (2000 başı, en ağır ızgara noktası): eski yöntemde kırılma diyen örneklerin payı %59-%95,
ağırlık payı %0,1-%1,6. Düzeltilmiş yöntemde ağırlıklar örnek sayısıyla aynı (yeniden örnekleme sonrası
eşit ağırlık). Haritasız sürümde model, İzmit kırığını büyük ölçüde GEM veritabanındaki paralel kollara
yerleştirdi (bu kutudaki ana kolda kırılma payı %0-%11). Yani kırılma artık sayılıyor ama "hangi kol"
belirsizliği hâlâ büyük; haritalı sürümde bu kollar %100 kırılmış.

## 2. Yapay dünyalar (ön koşul V1, V2)

Gerçek 1.651 parçalık ağ üzerinde 1000-2025 arası, gerçekçi gözlem kaybıyla (1700 öncesi yalnız M≥7,
tarihsel konum hatası 30 km). Her türden 12 dünya. Olay başına H1 kazancı:

| dünya | sürüm | ortalama | en az / en çok | p (ortalama > 0) |
|:--|:--|--:|:--|--:|
| hafızasız | düzeltilmiş, haritasız | −0,016 | −0,090 / +0,060 | 0,85 (V1 sağlandı) |
| hafızasız | düzeltilmiş, haritalı | +0,003 | −0,074 / +0,071 | 0,42 |
| hafızasız | eski, haritasız | +0,002 | −0,053 / +0,029 | 0,39 |
| hafızalı (α = 0,5) | düzeltilmiş, haritasız | **+0,023** | −0,019 / +0,062 | **0,002 (V2 sağlandı)** |
| hafızalı | düzeltilmiş, haritalı | +0,035 | −0,012 / +0,088 | 0,0006 |
| hafızalı | eski, haritasız | +0,001 | −0,019 / +0,025 | 0,43 |
| hafızalı | kâhin (gerçeği bilen) | +0,048 | −0,141 / +0,247 | 0,09 |

PR #25'in hızlı düzeltmesi (ilk üç dünya, sapma 1'in gerekçesi): hafızalı dünyada −0,14, hafızasız
dünyalarda −0,17 ve −0,31; her üçünde tekrar süresi ızgaranın ucuna (ε_g = +0,8) kaydı.

Tek dünyalık tanı denemeleri (karar vermez): eksiksiz katalogla (1500'den bütün M≥6,5) yöntem α ve ε_g'yi
gerçeğe yakın buldu (α ≈ 0,6, ε_g ≈ 0), gerçekçi katalogla ızgaranın ucuna (α = 0,9, ε_g = +0,8) gitti.
Gerçek kırık yerleri verilince kazanç +0,001'den +0,03-+0,04'e çıktı (kâhin +0,08-+0,12).
**Gerçek veride de bütün sürümler α = 0,9, ε_g = +0,8'e gidiyor; bu, fizikten çok eksik tarihsel
katalogdan kaynaklanıyor olabilir** (kaydedilmemiş kırılmalar "uzun sessizlik" gibi görünür).

## 3. Gerçek veride ön kayıtlı sonuçlar

| karşılaştırma | olay | kazanç | %95 GA | p | Holm p | ön kayıtlı karar |
|:--|--:|--:|:--|--:|--:|:--|
| D1: düzeltilmiş hafıza (haritasız) − hafızasız, ana şoklar M≥6,5, 1900-2025 | 38 | +0,060 | [+0,032; +0,082] | 0,0005 | 0,001 | eşik geçildi |
| D2: ETAS × düzeltilmiş hafıza çarpanı − ETAS, tüm M≥6,5, 1920-2025 | 35 | +0,064 | [+0,034; +0,086] | 0,0005 | 0,001 | eşik geçildi |

**Sonuç sonrası kalibrasyon (ön kayıtta yoktu, ama kararı değiştirir):** Ön kayıtlı p değeri, 10 yıllık
bloklarla bootstrap'ten geliyor ve tahminleri sabit kabul ediyor; modelin geçmişten öğrendiği ayarların
belirsizliğini görmüyor. Aynı testi 12 hafızasız yapay dünyaya uygulayınca 3'ünde p < 0,05 çıktı (yanlış
alarm %25, olması gereken %5). Gerçek kazanç +0,060, hafızasız dünyaların kazançlarıyla sıralanınca
p ≈ 0,15 (12 dünyanın biri +0,060'a ulaştı). Bu yüzden D1 ve D2, eşiği geçmiş olsa da **kanıt
sayılmıyor**. Hafızasız dünyaları 12'den çok artırmak bu p'yi netleştirir ama tek başına doğrulama
olmaz; asıl sınama ileriye dönüktür.

### Bütün sürümler (H1 ve ETAS karşılaştırması)

| sürüm | harita | H1 kazanç | H1 p | ETAS kazanç | ETAS p |
|:--|:--|--:|--:|--:|--:|
| eski (PR #24) | yok | +0,038 | 0,035 | +0,007 | 0,34 |
| eski (PR #24) | var | +0,059 | 0,025 | +0,036 | 0,10 |
| **düzeltilmiş** | yok | **+0,060** | 0,001 | **+0,064** | 0,0005 |
| düzeltilmiş | var | +0,082 | 0,001 | +0,092 | 0,0005 |
| PR #25 hızlı düzeltmesi (+ ortak ağırlık) | yok | −0,018 | 0,71 | +0,048 | 0,06 |
| yalnız başvuru hızı ölçeği | yok | +0,035 | 0,054 | +0,035 | 0,054 |
| yalnız ortak ağırlık | yok | +0,062 | 0,002 | +0,045 | 0,015 |

(p değerleri bootstrap'ten; yukarıdaki kalibrasyon nedeniyle hepsi iyimser.) PR #25'te "düzeltilince
kazanç +0,007'ye iniyor" denmişti; o sayı yanlı hızlı düzeltmeyle ve Coulomb denemesinin içinde
hesaplanmıştı. Doğru düzeltmeyle haritasız kazanç kaybolmuyor (+0,060), ama şanstan ayırt edilemiyor.

### İkincil (karar vermez)

| analiz | olay | kazanç | p |
|:--|--:|--:|--:|
| düzeltilmiş haritasız, M≥6,0 | 79 | +0,059 | 0,0005 |
| düzeltilmiş haritasız, M≥7,0 | 20 | +0,033 | 0,13 |
| düzeltilmiş haritasız, Marmara | 4 | +0,070 | 0,046 |
| düzeltilmiş haritasız, Marmara, ETAS × çarpan | 3 | +0,090 | 0,033 |
| düzeltilmiş haritalı, M≥7,0 | 20 | +0,082 | 0,005 |
| düzeltilmiş haritalı, Marmara | 4 | +0,118 | 0,009 |

Marmara'da 4 (ETAS'ta 3) olay var; bu kadar az olayla bir şey söylenemez.

## 4. Sızıntı sınaması (S1)

Diri Fay Haritası her fayda yalnız son depremi yazar; bu yüzden eski kırıklar "sonradan yeniden
kırılmayacak" parçalarla tanımlanır. Yapay dünyalarda harita aynı biçimde (yalnız son kırılma) üretildi.

| | haritalı − haritasız kazanç |
|:--|--:|
| gerçek veri (düzeltilmiş) | +0,022 |
| hafızasız yapay dünyalar: ortalama | +0,018 |
| hafızasız yapay dünyalar: %95'lik üst sınır | +0,053 |

Ön kayıtlı kural: gerçek fark bu üst sınırın altında → **haritanın ek katkısı sızıntı ve şansla
açıklanabilir**. Hafızasız dünyalarda haritanın ortalama +0,018 "kazandırması", sızıntının gerçek ve
yaklaşık bu büyüklükte olduğunu da gösteriyor. Haritalı sürüm kanıt olarak kullanılmamalı; harita,
yalnız ileriye dönük (yeni depremlerle) sınamada güvenle kullanılabilir.

## 5. Marmara: 2026 başından 30 yıl (sınama değil)

En az bir M≥6,5 depremin başlaması (`reports/tables/fay_hafizasi_duzeltme_marmara_2026.csv`):

| kesim | düzeltilmiş hafızalı (haritasız) | hafızasız | düzeltilmiş haritalı | PR #24 (eski, haritalı) |
|:--|--:|--:|--:|--:|
| Ganos-İzmit ana Marmara fayı | %26 | %25 | %25 | %24 |
| Orta Marmara (İstanbul açıkları) | %9 | %9 | %9 | %9 |

Hafıza Marmara için 30 yıllık olasılığı neredeyse hiç değiştirmiyor. Orta Marmara'nın son kırılma zamanı
çok belirsiz (parça başına %10-%90 aralığı yüzyıllarca). Yayımlanmış değerler (M≥7, İstanbul yakını,
30 yıl %35-%53) bizimkinden yüksek; fark, modelin tekrar süresini uzun seçmesinden (bölüm 2'deki
katalog eksikliği etkisi) ve Marmara'ya özel ayar olmamasından geliyor olabilir.

## 6. Sınırlar

- 12 + 12 yapay dünya; kalibrasyon p'si kaba (en küçük değeri 1/13).
- Yapay dünyalar modelin varsayımlarına göre kuruldu; gerçek faylar daha karmaşık.
- α ve ε_g ızgaranın ucunda; ızgara ön kayıt gereği genişletilmedi.
- Ortak ağırlık, parça kümeleri arasında yaklaşık (Boyen-Koller); örnek çeşitliliği ortalama %42.
- AFAD bu çalışmada kullanılmadı (USGS + EMSC, M≥4); M≥6,5 depremler için fark beklenmez.

## 7. Öneri

1. Haritasız, düzeltilmiş modeli dondurup günlük/yıllık canlı tahmin kaydına eklemek ve ileriye dönük
   sınamak (tek gerçek doğrulama yolu).
2. Tarihsel katalog eksikliğini modele katmak (1700 öncesi ve deniz altı depremler için tespit olasılığı).
3. Marmara için paleosismoloji ve tarihsel kırık yeri verisini (ör. 1509, 1766, 1894) sayısallaştırmak:
   yapay dünyalar bilginin en çok burada kaybolduğunu gösteriyor.

## 8. Yeniden üretme

```bash
python scripts/fetch_catalogs.py --emsc-min-mag 4.5 --no-afad
python scripts/fault_memory_fix.py sentetik --worlds 12 --methods eski duzeltilmis   # ~70 dk, 4 çekirdek
python scripts/fault_memory_fix.py gercek --methods eski duzeltilmis onkayit_mu sadece_ref sadece_ortak
python scripts/fault_memory_etas.py
python scripts/fault_memory_fix_score.py
```
