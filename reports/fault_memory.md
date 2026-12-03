# Belirsiz hafızalı fay parçaları: yük yerine olasılık

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Hiçbir hipotez kanıtsız doğrulanmış sayılmaz.
> Ön kayıt (sonuçlardan önce depoya işlendi): [`docs/onkayit_fay_hafizasi.md`](../docs/onkayit_fay_hafizasi.md).

## Kısa özet (sade dille)

- **Ne değişti?** Önceki çalışma her fay parçasındaki yükü tek bir sayıyla hesaplıyordu ve 1700'deki yükü
  sıfır sayıyordu. Bu kez bilinmeyen başlangıç durumu ve tarihsel kırıkların boyu **olasılık dağılımı** olarak
  taşındı: her 10 km'lik parça için 1500'den bugüne 200 farklı olası geçmiş üretildi, gözlenen depremlerle
  uyumsuz olanlar elendi. Çıktı "yük" değil, doğrudan "bu yıl kırılma olasılığı".
- **Ön kayıtlı birincil test (H1) eşiği geçti:** büyük depremlerden (M≥6,5) önce fayın "hafızasını" hesaba
  katan model, aynı uzun dönem hızına sahip hafızasız modelden olay başına %6 daha iyi olasılık verdi
  (1900-2025, 38 ana şok, Holm düzeltmeli p = 0,037).
- **Ama bu kazancın bir kısmı sızıntıdan geliyor olabilir.** Diri Fay Haritası her fayda yalnız son depremi
  yazdığı için, haritadan alınan eski kırıklar "sonradan yeniden kırılmayacak" parçalardan oluşuyor. Harita
  hiç kullanılmadan tekrarlanınca kazanç %3,8'e düştü ve çoklu test düzeltmesinden sonra eşiğin altında kaldı
  (p = 0,03; düzeltmeli ≈ 0,06).
- **ETAS'ı geçmedi (H2).** ETAS'a hafıza çarpanı eklemek olay başına +%4 verdi ama anlamlı değil (p = 0,07);
  harita olmadan +%1,5 (p = 0,23).
- **Kazanç nereden geliyor?** Neredeyse tamamı "yeni kırılan fay parçası on yıllarca büyük deprem üretmez"
  etkisinden. 1500-1899 tarihlerini karıştırınca (plasebo) kazancın çoğu kaldı: yani tarihsel kayıtlar
  belirgin bir katkı vermedi. "Uzun süredir kırılmayan fay daha tehlikelidir" (sismik boşluk) fikri bu veride
  **desteklenmedi**: geçmişle güncellenen model çok düzensiz bir tekrar seçti (α = 0,9, ızgaranın ucu).
- **Marmara (2026 başından 30 yıl):** modele göre Ganos-İzmit ana Marmara fayında en az bir M≥6,5 depremin
  başlama olasılığı **≈%25** (hafızasız eşi %29). İstanbul açıklarındaki orta kesim için ≈%9. Yayımlanmış
  çalışmalar (M≥7, İstanbul yakını, 30 yıl) %35-%53 veriyor. Bizim değerimiz daha düşük, çünkü model tekrar
  süresini bütün Türkiye verisiyle uzun seçti ve Marmara'ya özel ayar yok. Bu bir sınama değil, tutarlılık
  kontrolüdür. 1999 İzmit kırığının üstündeki parçalarda olasılık hafızasız modelin 1/30'u kadar düşük.
- **Sonuç:** Fay parçalarının hafızası, büyük depremlerin **nerede olmayacağını** (yeni kırılmış parçalar)
  biraz söylüyor; **nerede ve ne zaman olacağını** söyleyecek kadar güçlü değil. Sızıntısız sürümün ileride
  yeni depremlerle sınanması gerekir.

## 1. Yöntem

Ayrıntılar ön kayıtta. Kısaca:

| adım | önceki çalışma (fay enerjisi) | bu çalışma |
|:--|:--|:--|
| başlangıç | 1700'de yük = 0 | 1500'de "son kırılmadan beri geçen süre" ileri-bekleme dağılımından çekilir |
| geçmiş kırık boyu | tek tahmin | büyüklük, yer ve boy her örnekte belirsizliğiyle yeniden çekilir; 1900 sonrası için Diri Fay Haritası izleri |
| fay özellikleri | tek kayma hızı, tek kaya dayanımı | kayma hızı aralığı, karakteristik kayma, bölgesel çarpan ve düzensizlik belirsiz |
| güncelleme | yok | gözlenen geçmişin olabilirliği ile parçacık ağırlıkları + ızgara üzerinde Bayesçi güncelleme (yalnız geçmiş veri) |
| çıktı | yük oranı (özellik) | yıllık kırılma olasılığı (BPT yenilenme modeli) |
| hedef | bütün M≥5,5 (çoğu artçı) | M≥6,5 ana şoklar (H1), bütün M≥6,5 (H2) |
| karşılaştırma | ETAS'ın içine özellik | hafızasız eşi (aynı uzun dönem hızı) ve ETAS × hafıza çarpanı |

248 GEM fay segmenti (kayma hızı ≥ 1 mm/yıl, boy ≥ 10 km) 1.651 parçaya bölündü. Kırık geçmişi için 161
tarihsel (1500-1899) ve 120 aletsel aday deprem kullanıldı. Diri Fay Haritası 2026'dan 26 aletsel depremin
kırık izi alındı (örn. 1912 Mürefte-Şarköy: 128 km, 1939 Erzincan: 341 km, 1999 İzmit: 137 km).

## 2. Ön kayıtlı sonuçlar

Olay başına kazanç: doğal log birimi; +0,06 ≈ gerçekleşen depremlere %6 daha yüksek olasılık. GA: 10 yıllık
bloklarla bootstrap. Ön kayıtlı karar kuralı: kazanç > 0 ve Holm düzeltmeli p < 0,05.

| karşılaştırma | olay | olay başına kazanç | %95 GA | p (tek yönlü) | Holm p | karar |
|:--|--:|--:|:--|--:|--:|:--|
| H1: hafızalı (Bayesçi) − hafızasız, ana şoklar M≥6,5, 1900-2025 | 38 | +0,060 | [+0,006, +0,105] | 0,019 | 0,037 | eşik geçildi |
| H2: ETAS × hafıza çarpanı − ETAS, tüm M≥6,5, 1920-2025 | 35 | +0,044 | [−0,019, +0,083] | 0,069 | 0,069 | desteklenmedi |

## 3. Sızıntı kontrolü ve ikincil analizler (karar vermez)

| analiz | olay | kazanç | %95 GA | p |
|:--|--:|--:|:--|--:|
| **Diri Fay Haritası izleri olmadan: H1** | 38 | +0,038 | [−0,001, +0,075] | 0,029 (Holm ≈ 0,06) |
| **Diri Fay Haritası izleri olmadan: H2** | 35 | +0,015 | [−0,031, +0,048] | 0,23 |
| Plasebo (1500-1899 tarihleri karıştırılmış): H1 | 38 | +0,051 | [−0,010, +0,102] | 0,047 |
| Plasebo, harita izleri olmadan: H1 | 38 | +0,029 | [−0,014, +0,069] | 0,085 |
| Plasebo, harita izleri olmadan: H2 | 35 | +0,002 | [−0,048, +0,040] | 0,41 |
| Yalnız öncül (geçmişle güncellenmeden) | 38 | −1,105 | [−1,769, −0,703] | 1 |
| Taban karışımı olmadan (saf yenilenme) | 38 | +0,066 | [+0,001, +0,117] | 0,025 |
| Eşik M≥6,0 | 79 | −0,037 | [−0,098, +0,045] | 0,82 |
| Eşik M≥7,0 | 20 | +0,091 | [+0,035, +0,175] | 0,002 |
| Marmara alt bölgesi (H1) | 4 | +0,054 | [−0,033, +0,355] | 0,15 |
| Marmara, ETAS × çarpan | 3 | +0,091 | [−0,006, +0,416] | 0,07 |

Okuma:

- **Sızıntı.** Harita izleri, eski kırıkları yalnız sonradan yeniden kırılmayan parçalarla tanımlar. Bu,
  "kırılan parça sessiz kalır" etkisini yapay olarak güçlendirir. İzler olmadan kazanç üçte bir azalıyor ve
  karar eşiğinin hemen altına düşüyor. Ön kayıtlı H1 sonucu bu nedenle **kanıt sayılmamalı**; sızıntısız
  sürüm sınırda olumlu bir eğilim gösteriyor.
- **Tarihsel kayıtlar.** Plasebo (1500-1899 depremlerinin yılları karıştırılmış) kazancın çoğunu koruyor. Kazanç
  1900 sonrası kırıklardan geliyor; 400 yıllık tarihsel geçmiş belirgin bilgi eklemedi. Tarihsel depremlerin
  yeri ve büyüklüğü o kadar belirsiz ki, olasılık dağılımı olarak taşındığında neredeyse bilgi kalmıyor.
- **Geçmişle güncelleme şart.** Güncellenmemiş öncül model çok kötü (−1,1): öncül, düzenli tekrar
  (küçük α) ve kısa tekrar süresine çok ağırlık veriyor; veri bunları kesinlikle reddediyor.
- **Büyüklük eşiği.** M≥7'de kazanç daha büyük (+0,09), M≥6'da yok. Fiziksel olarak beklenen yön budur
  (yenilenme fikri büyük kırıklar içindir) ama ikincil analizdir.

### Güncellenen ayarlar

Izgara ağırlığının neredeyse tamamı 1900'den itibaren **α = 0,9, ε_g = +0,8** noktasında (ızgaranın iki
ucu). Anlamı: veri çok düzensiz (Poisson'a yakın) ve uzun tekrar süreleri istiyor. Bu α'da yenilenme
modelinin tehlikesi kırılmadan sonra sıfırdan hızla yükselir, bir tepe yapar ve çok uzun süre kırılmamış
fayda hafızasız değerin altına (≈0,6 katına) iner. Yani bu model "uzun süredir kırılmayan fay daha
tehlikelidir" demiyor; yalnız "yeni kırılan fay bir süre sessizdir" diyor. Izgaranın ucunda kalmak, gerçek
en iyi ayarın ızgaranın dışında olabileceğini gösterir (ön kayıt ızgarayı sabitlediği için genişletilmedi).

Tüm ızgara ağırlıkları: `reports/tables/fault_memory_izgara.csv`.

### Kalibrasyon

Yıl başına beklenen M≥6,5 ana şok sayısı (fay parçalarına 20 km içinde): hafızasız 0,25, hafızalı 0,24;
gözlenen 0,30. ETAS (1920-2025) yıl başına 0,21 bekliyor, gözlenen 0,33 (ETAS'ın erken yıllarda veri azlığı
nedeniyle kararsız ayarları var; 1920-1940 arası dallanma oranı sınırsız çıktı). Her iki model de büyük
depremleri hafifçe az tahmin ediyor; karşılaştırmalar oran üzerinden olduğu için bu ortak eksik farkı
etkilemez.

### Depremler tek tek

Hafızalı / hafızasız oranı (>1: hafıza o depreme daha yüksek olasılık vermiş). Tek tek örnekler kanıt değildir.

KAF üzerindeki büyük depremlerin çoğunda oran 1'in **altında** (1912: 0,86; 1944 Bolu: 0,93; 1957 Abant:
0,89; 1967 Mudurnu: 0,84; 1992 Erzincan: 0,63; 1999 İzmit: 0,89; 1999 Düzce: 0,85). Bu depremler, modelin
yakın zamanda kırılmış saydığı kısımlara yakın ya da üstünde başladı. KAF'ın 20. yüzyıldaki batıya ilerleyen
kırılma dizisi, her yeni depremi bir öncekinin hemen yanına koyduğu için yenilenme modelinin zayıf
olduğu bir durumdur (bu dizi ETAS ve Coulomb etkileşiminin alanıdır). Kazancın büyük kısmı, depremsiz geçen
parça-yıllarda yeni kırılmış parçalara düşük olasılık vermekten geliyor (toplam log olabilirlik farkının
≈%70'i).

Tam tablo: `reports/tables/fault_memory_olaylar.csv`.

## 4. Marmara: 2026 başından 30 yıl (tutarlılık kontrolü, sınama değil)

Ana Marmara fayı parçaları (kayma hızı ≥ 10 mm/yıl), batıdan doğuya, her üç parçadan biri:

| boylam | kayma hızı mm/yıl | son kırılma (medyan) | son kırılma %10-%90 | 30 yıl kırılma, hafızalı | hafızasız | 2026 hafıza çarpanı |
|--:|--:|--:|:--|--:|--:|--:|
| 26,09 | 21,9 | 1767 | 1364-1903 | 0,086 | 0,103 | 0,83 |
| 26,32 | 21,9 | 1493 | 1334-1975 | 0,089 | 0,107 | 0,83 |
| 26,68 | 21,9 | 1912 | 1912 | 0,113 | 0,100 | 1,10 |
| 26,99 | 21,9 | 1912 | 1912 | 0,112 | 0,106 | 1,02 |
| 27,34 | 21,9 | 1912 | 1912 | 0,131 | 0,107 | 1,22 |
| 27,58 | 21,9 | 1912 | 1912 | 0,121 | 0,109 | 1,09 |
| 27,97 | 21,9 | 1912 | 1912 | 0,118 | 0,103 | 1,11 |
| 28,36 | 21,4 | 1484 | 1305-1767 | 0,084 | 0,102 | 0,82 |
| 28,73 | 21,4 | 1510 | 1428-1895 | 0,093 | 0,106 | 0,87 |
| 29,07 | 21,4 | 1510 | 1393-1895 | 0,084 | 0,098 | 0,85 |
| 29,45 | 10,7 | 1999 | 1999 | 0,008 | 0,052 | 0,03 |
| 29,79 | 10,7 | 1999 | 1999 | 0,009 | 0,057 | 0,04 |
| 30,14 | 10,7 | 1999 | 1999 | 0,007 | 0,051 | 0,03 |
| 30,48 | 12,6 | 1967 | 1967 | 0,026 | 0,060 | 0,26 |

"30 yıl kırılma": o 10 km parçanın, herhangi bir yerde başlayan bir M≥6,5 kırığıyla kırılma olasılığı.
Tamamı: `reports/tables/fault_memory_marmara_2026.csv`.

Bölge toplamı (en az bir M≥6,5 deprem **başlaması**, 30 yıl):

| kesim | parça | hafızalı | hafızasız |
|:--|--:|--:|--:|
| Ganos-İzmit ana Marmara fayı | 41 | %25 | %29 |
| Orta Marmara (İstanbul açıkları, 27,9-29,3 D) | 11 | %9 | %10 |

Yayımlanmış değerler (`marmara_olasilik_karsilastirma.md`): İstanbul yakını M≥7, 30 yıl, Poisson %21-%35,
süreye bağlı + gerilme aktarımı %41-%47; tüm Marmara M≥7 %38 (Poisson) - %53. Bizim değerlerimiz düşük
tarafta. Sebepler: (1) model tekrar süresini bütün Türkiye verisiyle uzun seçti (ε_g = +0,8), Marmara'ya
özel ayar yok; (2) α = 0,9'da çok uzun süre kırılmamış parçaların tehlikesi hafızasız değerin altına iner;
(3) orta Marmara'nın son kırılma zamanı çok belirsiz (1305-1895): model 1509, 1766 ve 1894
depremlerinden hangisinin bu kesimi kırdığını ayırt edemiyor. Yayımlanmış çalışmalar bu kesimi 1766 veya
1509'da kırılmış kabul eder ve düzenli tekrar (α ≈ 0,5) varsayar.

## 5. Sınırlar

- Test gücü düşük: 1900-2025'te fay parçalarına yakın 38 ana şok; Marmara'da 4.
- Ön kayıtlı H1 eşiği geçti ama sonradan fark edilen sızıntı nedeniyle kanıt sayılmıyor. Sızıntısız sürüm
  ileride yeni verilerle (ileriye dönük) sınanmalı.
- α ve ε_g ızgaranın ucunda kaldı; daha geniş ızgara yeni bir ön kayıtla denenmeli.
- Parçalar arası bağımlılık kaba bir katsayıyla (τ = 0,2) düzeltildi.
- Tarihsel depremlerin büyük kısmı fay parçalarına 20 km'den uzak düştüğünde hiçbir parçayı sıfırlamaz;
  denizdeki (Marmara) tarihsel depremlerin yeri özellikle belirsiz.
- GEM fay geometrisi ile Diri Fay Haritası tam örtüşmüyor (örn. 1944 Bolu-Gerede kırığının yalnız 22 km'si
  eşleşti).

## 6. Yeniden üretme

```bash
python scripts/fetch_catalogs.py                      # (bu çalışmada USGS + EMSC, M≥4,5)
python scripts/fault_memory.py                        # ana çalışma (~4 dk)
python scripts/fault_memory.py --placebo
python scripts/fault_memory.py --no-tdfh              # sızıntı kontrolü
python scripts/fault_memory.py --no-tdfh --placebo
python scripts/fault_memory_etas.py                   # ETAS referansı
python scripts/fault_memory_score.py                  # tablolar
```

Diri Fay Haritası dosyası proje klasöründen okunur (`--tdfh` ile yol verilebilir). Kod:
`src/deprem/fault_memory.py`.
