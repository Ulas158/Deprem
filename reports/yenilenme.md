# Biriken gerilim (yenilenme) modelleri: İstanbul için neden %11 değil de %40?

> Deneysel araştırma çıktısıdır, resmi deprem tehlike değerlendirmesi değildir (AFAD ve KOERI'nin yerini
> tutmaz). Hiçbir hipotez kanıtsız doğrulanmış sayılmaz. Ön kayıt: [`docs/onkayit_yenilenme.md`](../docs/onkayit_yenilenme.md)
> (sonuçlardan önce işlendi; iki sapma da ilgili sonuçlardan önce işlendi). Kod: `src/deprem/yenilenme.py`,
> `scripts/yenilenme.py`. Dayanak: PR #25, #26, #27, #29.

## Kısa özet (sade dille)

- **Soru:** Literatür İstanbul açığı için 30 yılda yaklaşık %41-%47 veriyor, bizim önceki modelimiz %11.
  Neden?
- **Cevap: farkın neredeyse tamamı iki varsayımdan geliyor ve ikisi de adım adım ölçüldü.**
  Literatürün yöntemini (kesim bazlı BPT, düzensizlik α = 0,5, kayma hızından tekrar süresi, 1999'un
  gerilme etkisi) aynı tarihsel kırılma senaryolarıyla kurunca İstanbul açığı (Orta Yükselim + Adalar)
  için **%40** çıkıyor; literatürle aynı. Sonra varsayımları tek tek bizim modelinkine çevirince:
  - fayı hafızasız (Poisson) saymak: %40 → **%22** (Parsons 2004'ün Poisson değeri %21 ile aynı),
  - tekrar süresini bizim modelin öğrendiği gibi 2,2 kat uzatmak: %22 → **%10** (bizim önceki %11'imiz).
  1999'un gerilme etkisi yalnız ~1 puan, 2025 Silivri M6,2 depremi ~0 puan ekliyor.
- **Hangisi doğru? Geçmiş veri tam karar veremiyor ama ikisinin arasına işaret ediyor.**
  1500-2025 Marmara depremleriyle önceden sabitlenmiş sınamada "biriken gerilim" modeli (BPT α = 0,5)
  hafızasız modele göre yalnız biraz daha iyi (ln Bayes çarpanı +1,0; karar eşiği 2,3): **ayırt edemiyor**.
  Ancak yapay geçmişlerle yapılan güç sınaması ilginç bir şey gösterdi: gerçekten hafızasız bir fayın
  500 yıllık geçmişi bu sınamada **hemen her zaman çok daha olumsuz** bir sonuç veriyor (yapay hafızasız
  fayların %100'ünde ln BF < +1,0). Marmara'nın tarihi tamamen rastgele bir faya benzemiyor; en çok **orta
  düzenlilikte (α ≈ 0,7)** bir faya benziyor. Uyarı: tarihsel katalogdaki eksik depremler de geçmişi
  olduğundan düzenli gösterebilir; bu ek sınama ön kayıtta yoktu.
  Çok düzenli fay (α = 0,3) ise veriyle açıkça çelişiyor (−4,1).
- **İkinci önemli bulgu:** Kayma hızından beklenen kırılma sayısı (526 yılda ~26 kesim kırılması) tarihte
  gözlenenden (~17) belirgin fazla. Ya tarihsel katalog eksik, ya fayın bir kısmı depremsiz kayıyor, ya da
  depremler kayma hızının ima ettiğinden seyrek. Bu, literatürün kayma hızına dayalı yüksek değerlerini
  biraz şişirmiş olabilir; bizim modelin tekrar süresini uzatması da tamamen yanlış değil (ama 2,2 kat çok fazla).
- **Bütün belirsizlikleri tartan mantık ağacı sonucu (2026 başından 30 yıl):**

| hedef | ortalama | %5-%95 aralığı |
|:--|--:|:--|
| İstanbul açığı çekirdek (Orta Yükselim + Adalar, ≈ M7) | **%30** | %8-%67 |
| İstanbul açıkları geniş (+ Batı Yükselimi + Çınarcık güney) | %39 | %14-%79 |
| Ana Marmara fayı (Saros-İzmit) | %48 | %21-%79 |
| Marmara Denizi (Parsons 2004 tanımı) | %47 | %20-%81 |

  Literatürün %41 ve %47'si bizim aralığımızın içinde (K4: **uyumlu**). Geriye dönük sınamaya göre ağırlıklar
  güncellenince (ikincil) İstanbul çekirdek %28 (%9-%50) oluyor: çok düzenli seçenekler eleniyor.
- **Sonuç:** "Herkes deprem olacak diyor, bizimki niye böyle?" sorusunun cevabı: bizim eski model, tekrar
  süresini Türkiye genelinin eksik kataloğundan öğrenip fazla uzun seçiyordu ve fayı hafızasız sayıyordu.
  Bu ikisini düzeltince bizim sayımız da %20-%40 bandına çıkıyor. **Verinin desteklediği en dürüst cevap:
  İstanbul açığında 30 yılda büyük (≈ M7) deprem olasılığı yaklaşık %20 ile %40 arasında, en iyi tahmin ~%30.**
  Hiçbir model depremin *ne zaman* olacağını söyleyemiyor; 2027 için yıllık olasılık yaklaşık **%1,5**.

![ayrıştırma](figures/yenilenme_ayristirma.png)

## 1. Model

Kesim bazlı yenilenme modeli. Ana Marmara fayı PR #27'deki 9 kesime bölündü (SAR, GAN, TEK, BYK, OYK, ADA,
CGN, IZM, IZD; her biri 34-63 km, tam kırılması Wells ve Coppersmith ile ≈ M6,9-7,2). Her kesim büyük bir
depremde kırılır, sonra yük yeniden birikir. İki kırılma arası süre ortalaması μ, düzensizliği α olan bir
dağılımdan gelir:

| model | ne söyler |
|:--|:--|
| BPT (ters Gauss) | Yük düzgün birikir, rastgele dalgalanmalarla eşiğe ulaşınca kırılır (literatürün standardı) |
| Lognormal, Weibull | Aynı ortalama ve düzensizlikle farklı kuyruk biçimleri |
| Poisson | Hafıza yok: son depremden beri geçen süre önemsiz |

- **Son kırılma:** PR #27'nin literatür senaryolarından her Monte Carlo örneğinde ağırlıkla çekilir
  (1509, 1659, 1719, 1754, 1766 Mayıs, 1766 Ağustos, 1894, 1912, 1999).
- **Tekrar süresi μ:** iki kaynak: (a) kayma hızı (15-25 mm/yıl) ve deprem başına kayma (2,5-4,5 m): medyan
  ~175 yıl; (b) tarihsel sıklık (kesimin 1500-2025 kırılma sayısı): medyan 205-350 yıl.
- **Gerilme saati:** 1912 ve 1999 depremlerinin komşu kesimlere bindirdiği ortalama Coulomb gerilmesi
  (cutde, yarı uzay) kesimin saatini ileri alır. Hesaplanan değerler (MPa): 1999 → Adalar **+0,46**,
  Orta Yükselim +0,03, Çınarcık güney −0,34; 1912 → Batı Yükselimi **+0,60**, Orta Yükselim +0,08.
  (PR #25'teki Adalar +0,14-0,38 ve Orta Marmara +0,01-0,02 ile aynı büyüklükte.)
- **2025 Silivri M6,2:** Orta Yükselim'in birikmiş momentinin yalnız ~%6'sı; saati en çok ~10 yıl geri alır.
- **Çok kesimli depremler:** Bir deprem ortalama ~1,5-2 kesim kırıyor. Grup olasılığı bunu hesaba katar
  (ön kayıt sapma 2; aşağıda K0).

## 2. Önceden sabitlenmiş kurallar ve sonuçlar

| kural | soru | sonuç | karar |
|:--|:--|:--|:--|
| K0 | Dağılımlar doğru mu? | 12 dağılımın ortalaması ve düzensizliği ±0,02 içinde | sağlandı |
| K0 | Parsons 2004 kurulumunu tekrarlıyor mu? (2004-2034, Marmara Denizi, BPT 0,5) | ilk sürüm **%83** (aralık dışı) → çok kesimli deprem düzeltmesiyle **%59** (%42-%74); Parsons %44 ± 18 | ilk sürüm başarısız; düzeltmeyle sağlandı (sapma 2) |
| **K1** | 1500-2025: biriken gerilim (BPT 0,5) hafızasızdan iyi mi? | ln BF = **+1,0** | **veri ayırt edemiyor** |
| K2 | Sınamanın gücü yeterli mi? | α = 0,5 yapay dünyaların **%99,5**'inde ln BF ≥ 2,3 (eşik %50) | güç yeterli: K1'in "ayırt edemiyor" sonucu bilgi taşır |
| K3 | En iyi α? | α = 0,7 en iyi (BPT +1,2, Weibull +1,6), α = 0,3 **−4,1 ile −6,6** | düzenlilik ayırt edilemiyor; çok düzenli (0,3) reddedildi |
| K4 | Ağaç sonucu literatürle uyumlu mu? | İstanbul çekirdek %30 (%8-%67); literatür %41, %47 aralıkta | uyumlu |
| K5 | Fark nereden? | bölüm 3 | karar vermez |
| K6 | Veriyle güncellenmiş ağaç | İstanbul çekirdek %28 (%9-%50) | karar vermez |
| K1b | K1, tarihsel sıklık μ ile (sızıntılı) | +1,7 (en iyi BPT 0,7: +2,1) | karar vermez |

**K0 ayrıntısı (dürüstçe):** İlk kurulum, birkaç kesimi birlikte kıran tek depremi birden çok bağımsız
deprem gibi sayıyordu; bu yüzden Marmara geneli olasılığı %83 çıktı. Kod hatası yoktu (Poisson formülü elle
doğrulandı), model yapısı yanlıştı. Düzeltme sonuçlardan önce ön kayda yazıldı. Düzeltilmiş kurulum
Parsons 2004'ün sayılarını iyi tekrarlıyor: Marmara Denizi Poisson %43 (Parsons %38), BPT %59 (%44 ± 18);
İstanbul çekirdek Poisson **%22** (Parsons İstanbul Poisson **%21**), BPT %37.

## 3. Fark nereden geliyor? (K5, İstanbul açığı çekirdek, 2026'dan 30 yıl)

Her adım tek bir varsayımı değiştirir (adımlar sonuçlardan önce ön kayda yazıldı, sapma 1):

| adım | olasılık | %5-%95 |
|:--|--:|:--|
| 1. Literatür benzeri: BPT α = 0,5, kayma hızı μ, 1999 gerilme saati | **%40** | %28-%52 |
| 2. Gerilme saati çıkarılınca | %39 | %25-%51 |
| 3. Düzensizlik α = 0,9 (bizim fay hafızası modelinin öğrendiği) | %25 | %19-%31 |
| 4. Hafızasız (Poisson) | %22 | %16-%28 |
| 5. Tekrar süresi × 2,2 (bizim modelin öğrendiği ε_g = +0,8 uzatması) | **%10** | %8-%14 |
| PR #29'un kendi değeri (İstanbul açıkları kutusunda M≥6,5 *başlama*) | %11 | |
| Literatür: Parsons 2004 İstanbul / Murru vd. 2016 | %41 ± 14 / %47 | |

Aynı adımlar geniş İstanbul tanımında: %57 → %56 → %39 → %34 → %17; ana Marmara fayında: %62 → %61 → %55 →
%50 → %27 (`reports/tables/yenilenme_k5_ayristirma.csv`).

**Okuma:** Farkın yaklaşık yarısı "hafıza" (α ve Poisson: 40 → 22), yarısı "tekrar süresi" (22 → 10).
Gerilme aktarımı İstanbul çekirdeğinde küçük, çünkü 1999'un ittiği Adalar kesimi 1894'te kırılmış
(senaryoların %60'ında) ve henüz döngüsünün ortasında; asıl yük biriktiren Orta Yükselim'e 1999'un etkisi çok az.

## 4. Geriye dönük sınama (1500-2025)

Her yıl ve her kesim için, yalnız o yıldan önceki geçmişle "bu yıl kırılır mı?" olasılığı hesaplandı ve
gerçekleşenle puanlandı (526 yıl × 9 kesim). Tekrar süresi kayma hızından geldi (veriden bağımsız),
tarihsel senaryo belirsizliği ve parametre belirsizliği 4.000 örnekle birleştirildi.

| model | ln Bayes çarpanı (Poisson'a göre) |
|:--|--:|
| BPT α = 0,3 / 0,5 / 0,7 / 0,9 | −4,1 / **+1,0** / +1,2 / +0,2 |
| Lognormal α = 0,3 / 0,5 / 0,7 / 0,9 | −4,1 / +0,9 / +1,2 / +0,4 |
| Weibull α = 0,3 / 0,5 / 0,7 / 0,9 | −6,6 / +0,6 / +1,6 / +0,7 |

İstanbul senaryo duyarlılığı: "Orta Yükselim 1766'dan beri kırılmadı" geçmişinde BPT 0,5 −0,5;
"1894'te de kırıldı" geçmişinde +0,6. Hiçbiri karar eşiğine yaklaşmıyor.

Hangi depremler neyi destekliyor? (BPT 0,5 − Poisson, log olabilirlik, örnek ortalaması)

| olay | katkı | neden |
|:--|--:|:--|
| 1766 (iki deprem) | +2,9 | 1509'dan ~260 yıl sonra, beklenen zamanda |
| 1912 | +2,1 | Ganos-Tekirdağ 1766'dan ~146 yıl sonra |
| 1999 | +1,4 | İzmit 1719/1754'ten ~250 yıl sonra |
| 1719 / 1659 / 1894 / 1509 | +1,2 / +1,0 / +0,6 / +0,1 | |
| 1754 | **−2,0** | 1719'dan yalnız 35 yıl sonra aynı bölgede: düzenli model "çok erken" diyor |
| depremsiz yıllar | **−9,4** | düzenli model "artık zamanı geldi" dediği uzun dönemlerde deprem olmadı |

![geriye dönük](figures/yenilenme_zaman.png)

## 5. Sınamanın gücü (K2)

Sınama, verinin iki modeli ayırt edebilecek güçte olup olmadığını önceden sorar. Kayma hızından çekilen
tekrar süreleriyle 500 yapay Marmara (9 bağımsız kesim) üretildi ve aynı sınama uygulandı
(`reports/tables/yenilenme_guc.csv`):

| gerçek dünya | dünya | ortalama kesim kırılması | ln BF medyanı | ln BF ≥ 2,3 | ln BF ≤ −2,3 |
|:--|--:|--:|--:|--:|--:|
| BPT α = 0,3 | 100 | 27,0 | +14,8 | %100 | %0 |
| BPT α = 0,5 | 200 | 26,6 | +9,4 | **%99,5** | %0 |
| Poisson | 200 | 26,5 | −50,8 | %0 | %100 |

**K2 sağlandı:** sınama güçlü. Yani gerçek fay α = 0,5 kadar düzenli olsaydı, sonucun +1,0 değil
büyük olasılıkla +4 ile +16 arasında çıkması beklenirdi; tamamen rastgele olsaydı −10'un altında çıkması.
Gerçek değer (+1,0) **ikisinin arasında**.

**Ek kontrol (ön kayıtta yok, karar vermez):** Yapay dünyalar gerçek tarihten daha sık kırılıyordu (27 ile 17).
Tekrar süreleri 1,55 ile çarpılarak tarih kadar seyrek 300 dünya daha üretildi
(`reports/tables/yenilenme_guc_carpan1.55.csv`; sınamada kullanılan μ önseli değişmedi, gerçekteki uyumsuzluk gibi):

| gerçek dünya | ln BF %5-%95 | medyan | ln BF ≥ +1,0 (gerçek değer ve üstü) |
|:--|:--|--:|--:|
| BPT α = 0,5 | −1,0 / +9,8 | +3,9 | %78 |
| BPT α = 0,7 | −3,4 / +7,2 | +1,0 | %51 |
| Poisson | −77 / −4,5 | −32,0 | **%0** |

Okuma: Marmara'nın 1500-2025 geçmişi tam olarak bir α ≈ 0,7 dünyasının tipik sonucu; α = 0,5 ile de
çelişmiyor; ama tamamen hafızasız bir fayla (300 yapay dünyanın hiçbirinde bu kadar olumlu sonuç çıkmadı)
uyuşmuyor. Nedeni: hafızasız faylar sık sık 10-30 yıl arayla aynı kesimi yeniden kırar; Marmara'nın
tarihinde bunun tek örneği 1719-1754 (İzmit, ve o da tartışmalı). **İki uyarı:** (1) tarihsel katalogda
kaybolmuş depremler geçmişi olduğundan düzenli gösterir; (2) yapay dünyalarda kesimler bağımsız, gerçekte
çok kesimli kırılmalar var. Bu yüzden bu bulgu "hafıza kanıtlandı" değil, "tamamen hafızasız varsayımı
zayıfladı" diye okunmalı.

![güç](figures/yenilenme_guc.png)

## 6. Mantık ağacı

| düğüm | dallar (önceden sabit ağırlık) | İstanbul çekirdek 30 yıl, dala göre |
|:--|:--|:--|
| zaman modeli | Poisson 0,25 · BPT 0,35 · Lognormal 0,20 · Weibull 0,20 | %19 · %32 · %32 · %37 |
| α | 0,3 (0,15) · 0,5 (0,40) · 0,7 (0,30) · 0,9 (0,15) | %55 · %35 · %26 · %21 |
| tekrar süresi kaynağı | kayma hızı 0,5 · tarihsel sıklık 0,5 | %33 · %26 |
| gerilme saati | var 0,5 · yok 0,5 | %30 · %29 |
| 2025 Silivri | etkisiz 0,5 · geri alma 0,5 | %30 · %30 |
| kesim bağımlılığı | olay düzeltmeli 0,7 · tam bağımlı 0,3 | %30 · %28 |
| tarihsel senaryolar | PR #27 ağırlıkları | 1766 görüşü %30 · 1894 görüşü %29 |

En etkili düğümler: α ve zaman modeli (hafıza), sonra tekrar süresi kaynağı. Gerilme saati, Silivri 2025
ve İstanbul senaryo tartışması sonucu 1 puandan az oynatıyor.

**Pencerelere göre (ağaç ortalaması, 2026 başından):**

| hedef | 1 yıl | 10 yıl | 30 yıl | 50 yıl |
|:--|--:|--:|--:|--:|
| İstanbul çekirdek | %1,5 | %12 | %30 | %43 |
| İstanbul geniş | %2,1 | %17 | %39 | %54 |
| Ana Marmara fayı | %2,4 | %21 | %48 | %66 |
| Marmara Denizi | %2,4 | %20 | %47 | %63 |

**K6 (ikincil):** Geriye dönük sınamanın Bayes çarpanlarıyla α ve model ağırlıkları güncellenince α = 0,3
dalları sıfıra iniyor, Poisson 0,25 → 0,13, α = 0,5-0,7 dalları artıyor. İstanbul çekirdek %30 → **%28**
(%9-%50), ana fay %48 → %47. Üst uç belirgin daralıyor (%67 → %50).

**2027 yılı için donduruldu** (`reports/tables/yenilenme_2027.csv`; ileride kontrol için):
İstanbul çekirdek %1,5 (%0,3-%3,5), İstanbul geniş %2,1, ana Marmara fayı %2,4.

## 7. Mevcut modellerimizle yan yana

| model | İstanbul açığı, 30 yıl | ana fay, 30 yıl | geçmiş sınaması |
|:--|--:|--:|:--|
| PR #25 yıllık model (ETAS + hafıza), M≥6,5 başlama | %9 | %25 | ETAS M≥5'te destekli; gerilme desteklenmedi |
| PR #26 düzeltilmiş fay hafızası | %9 | %26 | hafıza desteklenmedi (+0,007, p = 0,40) |
| PR #29 senaryolu fay hafızası | %11 | %28 | iki İstanbul senaryosu ayırt edilemedi |
| **Bu çalışma, mantık ağacı** (≈ M7 kırılma) | **%30** (%8-%67) | **%48** (%21-%79) | hafıza ayırt edilemedi (+1,0); çok düzenli fay reddedildi |
| Bu çalışma, yalnız Poisson + tarihsel sıklık (hafızasız, Marmara'nın kendi tarihi) | %17 | %43 | |
| Literatür (Parsons 2004; Murru vd. 2016) | %41 ± 14; %47 | Marmara %53 ± 18 | |

Not: önceki modeller "kutuda M≥6,5 depremin **başlaması**"nı sayıyor; bu çalışma "kesimin ≈ M7 ile
**kırılması**"nı. İkincisi literatürün tanımına daha yakın. Başka yerde başlayıp İstanbul açığına uzanan
kırılmalar ilkinde sayılmıyor; bu da eski sayıları biraz düşürüyor.

## 8. Ne öğrendik, ne öğrenmedik?

1. **Literatürle aramızdaki fark artık açıklanmış durumda:** aynı yöntemle aynı sonucu alıyoruz; farkı
   yaratan iki varsayım (hafıza ve tekrar süresi) ölçüldü.
2. **Veri "biriken gerilim" fikrini ne doğruluyor ne reddediyor; ama iki ucu da zayıflatıyor.** Çok düzenli fay
   (α = 0,3) açıkça reddedildi. Ön kayıt dışı ek kontrol, tamamen hafızasız fayın da bu geçmişi üretmesinin
   çok zor olduğunu gösteriyor. En uyumlu olan orta düzenlilik (α ≈ 0,5-0,7); bu da 30 yılda İstanbul
   çekirdek için ~%26-%35 demek (bölüm 6, α dalları).
3. **Bizim eski modelin tekrar süresi büyük olasılıkla fazla uzundu.** Hem kayma hızı (~175 yıl) hem
   Marmara'nın kendi tarihi (~205-350 yıl; Orta Yükselim ~245, Adalar ~275) eski modelin orta Marmara parçaları için ima ettiği ~285 yıldan kısa ya da ona yakın. Hafızasız model + Marmara'nın kendi tarihi bile İstanbul çekirdek için %17 veriyor (Marmara Denizi geneli %35; Parsons'ın Poisson değeri %38).
4. **Kayma hızı ile tarih arasında gerilim var:** kayma hızı ~26 kesim kırılması bekletiyor, tarih ~17 gösteriyor
   (%5-%95 beklenti: 20-33). Bu, literatürün de çözmediği bir soru.
5. **Kesin zaman tahmini yok.** Yıllık olasılık %1-%2; 30 yıllık %20-%40. Bunlar olasılık, kehanet değil.

## 9. Sınırlar

- Kesim bazlı model; kesimler arası etkileşim yalnız gerilme saati ve olay düzeltmesiyle kaba biçimde var.
- Tarihsel senaryo ağırlıkları uzman yargısıdır (PR #27). 1500-1700 kataloğu eksik olabilir.
- Geriye dönük sınamada çok kesimli depremler bağımsız kesim kırılmaları gibi puanlanıyor (kanıtı biraz abartabilir).
- Çınarcık güney kenarı (normal faylı) için alıcı geometri sağ yanal varsayıldı; gerilme işareti şüpheli.
- Büyüklük kesim uzunluğundan kaba ölçeklemeyle (≈ M7) verilir.
- Mantık ağacı ağırlıkları önceden sabit ama öznel; aralıklar (%5-%95) bu öznel ağırlıklara bağlıdır.

## 10. Yeniden üretme

```bash
pip install -e .
python scripts/yenilenme.py k0          # ~5 sn
python scripts/yenilenme.py geriye --varyant   # ~5 dk
python scripts/yenilenme.py guc --jobs 4       # ~20 dk
python scripts/yenilenme.py agac        # ~1 dk (geriye tablosuna ihtiyaç duyar)
python scripts/yenilenme.py sekil
```

Tablolar: `reports/tables/yenilenme_*.csv`, `yenilenme_k0.json`, `yenilenme_sayi_kalibrasyon.json`.

## Kaynaklar

- Parsons, T. (2004). Recalculated probability of M ≥ 7 earthquakes beneath the Sea of Marmara, Turkey. *JGR* 109, B05304. [USGS](https://pubs.usgs.gov/publication/70027244)
- Murru, M. ve ark. (2016). *JGR Solid Earth*. [USGS](https://pubs.usgs.gov/publication/70174292)
- Parsons, T. ve ark. (2000). *Science* 288, 661.
- Wells, D. L. ve Coppersmith, K. J. (1994). *BSSA* 84, 974.
- Tarihsel kırılma kaynakları: `tarihsel/data/marmara_kirilmalar/kaynaklar.csv` (PR #27).
