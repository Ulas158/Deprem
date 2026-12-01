# Eski Marmara kırılmaları fay hafızası modelinde: İstanbul açığı için iki senaryo

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Hiçbir hipotez kanıtsız doğrulanmış sayılmaz.
> Ön kayıt: [`docs/onkayit_fay_senaryo.md`](../docs/onkayit_fay_senaryo.md) (sonuçlardan önce işlendi;
> sapma 1 de çalıştırmadan önce). Kod: `src/deprem/fay_senaryo.py`, `scripts/fay_senaryo.py`.
> Dayanak: PR #26 (düzeltilmiş fay hafızası), PR #27 (literatür kırılma senaryoları), PR #28 (canlı kayıt).

## Kısa özet (sade dille)

- **Eski depremlerin literatürdeki kırık yerleri artık modelde.** 1509'dan 1999'a 9 Marmara depremi için
  model, kırığı rastgele yerleştirmek yerine literatür senaryolarından (ağırlıklarıyla) çekiyor.
  1343 modelin başlangıcından (1500) eski olduğu için kullanılamadı.
- **Marmara'nın 30 yıllık olasılığı biraz arttı.** 2026 başından 30 yılda ana Marmara fayında en az bir
  M≥6,5 başlaması %26 → %28; İstanbul açıklarında %9 → %11. Ana faydaki artış önceden konan eşiği
  (en az 2 puan) geçti; İstanbul açıklarındaki artış (1,96 puan) eşiğin hemen altında kaldı.
- **İki İstanbul senaryosu sonucu çok az değiştiriyor.** "Orta Yükselim 1766'dan beri kırılmadı":
  İstanbul açıklarında %10,9. "1894'te de kırıldı" (Çağatay ve ark. 2025): %12,2. Fark 1,3 puan;
  önceden konan 2 puan eşiğinin altında. Yani bu modelde iki görüş arasındaki tartışma 30 yıllık sonucu
  belirgin biçimde değiştirmiyor.
- **Şaşırtıcı yön:** "1894'te kırıldı" senaryosu olasılığı düşürmüyor, biraz artırıyor. Nedeni: model fayı
  zayıf hafızalı buluyor (düzensizlik α = 0,9). Bu durumda ek bir kırılma, "yakın zamanda gerilim boşaldı"
  bilgisinden çok "bu fay sanıldığından sık kırılıyor" bilgisi taşıyor. Hafızasız olasılığın da aynı yönde
  artması (%9,5 → %10,0) bunu gösteriyor. Bu, gerçek fay davranışı hakkında kanıt değil; modelin
  eksik tarihsel katalogla öğrendiği ayarın sonucu olabilir (PR #26, bölüm 2).
- **Geçmiş veri iki senaryodan birini seçemiyor.** 1900-2025 arasında Marmara'da yalnız 4 hedef deprem var;
  iki senaryonun bu depremleri açıklama farkı neredeyse sıfır (ΔLL = +0,02; eşik 2,3).
- **Yayımlanmış değerlerle fark sürüyor.** Literatürde İstanbul yakını için 30 yılda M≥7 olasılığı
  %35-%53 veriliyor; bizim sayılarımız hâlâ çok daha düşük (PR #26 bölüm 5'teki nedenler geçerli).

## 1. Ne yapıldı?

PR #26'daki düzeltilmiş, haritasız fay hafızası modeli olduğu gibi kullanıldı. Tek değişiklik, literatür
tablosundaki depremlerin her örnekteki kırığı: örnek bir senaryoyu ağırlığına göre çeker, uzunluğu
senaryonun aralığından çeker ve kırığı senaryonun kesimleri içinde rastgele bir yere koyar. Kesimler
GEM fay ağının ana Marmara koluna boylamla eşlendi (SAR 5, GAN 5, TEK 4, BYK 3, OYK 5, ADA 5, IZM 5,
IZD 6 parça; her parça ~10 km). Çınarcık güney kenarı (CGN) modelin fay ağında olmadığı için bu kesimi
seçen örnekler modelde hiçbir parçayı kırmıyor.

| sürüm | 1894 depremi |
|:--|:--|
| temel | senaryosuz (PR #26 ile aynı) |
| karma | tablo ağırlıkları: Adalar %40, Adalar + Orta Yükselim %20, Çınarcık güney %20, İzmit Körfezi %20 |
| istanbul_1766 | Orta Yükselim'e uzanmadı (Adalar %50, Çınarcık güney %25, İzmit Körfezi %25) |
| istanbul_1894 | Adalar + Orta Yükselim'i kırdı (%100) |

Her sürüm 3 tohumla çalıştı (her biri ~2,5 dakika).

## 2. Sonuç: 2026 başından 30 yıl, en az bir M≥6,5 başlaması

(`reports/tables/fay_senaryo_marmara_30y.csv`; 3 tohum ortalaması, parantezde tohum aralığı)

| sürüm | ana Marmara fayı (Ganos-İzmit) | İstanbul açıkları (Orta Marmara) | yalnız Orta Yükselim |
|:--|--:|--:|--:|
| hafızasız (temel) | %25,2 | %9,1 | %4,4 |
| temel (PR #26) | %25,5 (25,3-25,7) | %9,0 (9,0-9,1) | %4,3 |
| karma | %28,1 (27,7-28,4) | %11,0 (10,7-11,3) | %5,3 |
| istanbul_1766 | %28,3 (27,9-28,9) | %10,9 (10,6-11,4) | %5,2 |
| istanbul_1894 | %29,4 (28,5-30,3) | %12,2 (12,1-12,4) | %5,9 |

Modelin içindeki son kırılma yılı (tohum 2026, kesimdeki parçaların medyanı;
`reports/tables/fay_senaryo_son_kirilma.csv`):

| kesim | temel | istanbul_1766 | istanbul_1894 |
|:--|:--|:--|:--|
| Orta Yükselim (OYK) | 1859 (%10-%90: 1332-1912) | 1766 (1766-2025) | 1894 (1894-1894) |
| Adalar (ADA) | 1894 (1322-1894) | 1894 (1509-1894) | 1894 |
| Batı Yükselimi + Orta Havza (BYK) | 1859 (1428-1935) | 1766 (1766-1912) | 1859 (1766-1912) |

Senaryosuz modelde Orta Yükselim'in son kırılma yılı yüzyıllar boyunca belirsizdi; senaryolarla 1766 ya da
1894'e oturuyor. (OYK'de %90'lık 2025 değeri, Nisan 2025 Silivri açığı M6,2 depreminin bazı örneklerde
M≥6,5'e çekilmesinden geliyor.)

## 3. Önceden sabitlenmiş kurallar

| kural | ne soruyor | sonuç | karar |
|:--|:--|:--|:--|
| K0 | temel sürüm PR #26'yı üretiyor mu? (±2 puan) | %25,5 / %9,0 (PR #26: %26 / %9) | sağlandı |
| **K1** | İstanbul senaryosu İstanbul açıkları olasılığını değiştiriyor mu? (≥ 2 puan ve > 2 SH) | +1,31 puan (SH 0,14; tohumlar +1,5 / +1,4 / +1,0) | **sağlanmadı**: anlamlı fark yok |
| K2 | literatür bağlantısı (karma − temel), ana fay | +2,61 puan (SH 0,31) | sağlandı |
| K2 | literatür bağlantısı, İstanbul açıkları | +1,96 puan (SH 0,18) | sağlanmadı (eşiğin hemen altında) |
| K3 | geçmiş veri (1900-2025, Marmara'da 4 hedef) hangi İstanbul senaryosunu yeğliyor? (\|ΔLL\| ≥ 2,3) | ΔLL = +0,02 | ayırt edemiyor |
| K4 | Türkiye geneli geçmiş uyum bozuldu mu? (0,01'den fazla düşüş) | +0,061 → +0,066 (karma) | bozulmadı |

K4'teki küçük artış (ve istanbul_1894'te +0,069) kanıt sayılmaz: PR #26'daki kalibrasyon bu ölçüde
farkların şansla çıkabildiğini gösterdi.

Bilgi için (karar vermez): yalnız Orta Yükselim parçalarında fark +0,7 puan, ana fayda +1,1 puan.

## 4. Nasıl okunmalı?

1. **Literatür kırık yerleri ana Marmara fayının olasılığını ~2-3 puan artırıyor.** Olası açıklama: rastgele yerleştirmede
   tarihsel kırıkların bir kısmı paralel kollara ya da ana kolun dışına düşüyordu; senaryolar bunları ana
   kola koyunca model ana kolu daha sık kırılan bir fay olarak görüyor.
2. **İstanbul açığı tartışması bu modelde küçük bir fark yaratıyor (~1 puan).** Model hafızayı zayıf bulduğu
   için "en son ne zaman kırıldı?" sorusu sonucu az etkiliyor. Eğer gerçekte fay daha düzenli (güçlü
   hafızalı) davranıyorsa, iki senaryo arasındaki fark çok daha büyük ve **ters yönde** olurdu
   (1766'dan beri kırılmadıysa olasılık daha yüksek). Modelin α = 0,9'u seçmesinin eksik katalogdan
   kaynaklanabileceği PR #26'da gösterilmişti; bu yüzden bu sonuç "iki senaryo eşit tehlikeli" diye
   okunmamalı, "bu model ikisini ayırt edecek güçte değil" diye okunmalı.
3. **Hangi senaryonun doğru olduğunu bu çalışma söyleyemez.** Bunu ancak yeni paleosismoloji verisi
   (Orta Yükselim'de karot ve kırık yeri tarihlemesi) ya da gelecekteki depremler ayırt edebilir.

## 5. Sınırlar

- Senaryo ağırlıkları uzman yargısıdır (PR #27); başka ağırlıklar sonucu değiştirebilir.
- Kesim sınırları ±5 km yaklaşıktır; GEM fay ağı Diri Fay Haritası'ndan kabadır.
- Çınarcık güney kenarı modelde yok; bu kesimi seçen senaryolar fay ağı dışında kalıyor.
- 3 tohum; tohum aralığı ana fayda ±1 puana kadar.
- Model ayarı (α = 0,9, ε_g = +0,8) bütün sürümlerde ızgaranın ucunda; ızgara ön kayıt gereği genişletilmedi.
- Bu olasılıklar canlı kayda (PR #28) eklenmedi; eklenmesi ayrı bir ön kayıt gerektirir.

## 6. Yeniden üretme

```bash
python scripts/fetch_catalogs.py --emsc-min-mag 4.5 --no-afad --end 2026-01-01
python scripts/fay_senaryo.py calistir --jobs 4     # ~8 dk, 4 çekirdek
python scripts/fay_senaryo.py puanla
```
