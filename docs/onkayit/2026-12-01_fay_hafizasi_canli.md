# Ön kayıt: fay hafızası ve Marmara yıllık modelinin canlı (ileriye dönük) sınaması

- **Kayıt tarihi:** 2026-12-01 (UTC), ilk tahmin penceresi (2026-12-02 00:00 UTC) başlamadan önce.
  Git commit zamanı ve GitHub'a gönderim zamanı kanıttır. Bu belge, ilk tahmin dosyasından **önce**
  ayrı bir commit olarak işlendi.
- İstek: Ulas, 2026-12-01 ("tamam": PR #26'daki düzeltilmiş fay hafızası modelini PR #25'teki yıllık
  olasılık modeliyle birlikte canlı tahmin kaydına ekle, yeni depremlerle ETAS'a karşı sına).
- Önceki çalışmalar: PR #24 (`reports/fault_memory.md`), PR #25 (`reports/marmara_yillik.md`),
  PR #26 (`reports/fay_hafizasi_duzeltme.md`).

> Deneysel araştırma çıktısıdır, deprem tahmini veya uyarısı değildir. Hiçbir hipotez kanıtsız
> doğrulanmış sayılmaz.

## 1. Neden ileriye dönük?

PR #26'da düzeltilmiş fay hafızası, geçmiş veride ETAS'tan olay başına +0,064 daha iyi çıktı, ama aynı
test hafızasız yapay dünyalarda %25 yanlış alarm verdiği için bu fark şanstan ayırt edilemedi (kalibre
p ≈ 0,15). Modelin geçmişi görerek ayarlandığı bir sınavda bu sorun aşılamaz. Tek temiz yol: modeli
bugün dondurmak, tahminleri depremlerden önce zaman damgasıyla yazmak ve sonra gelen depremlerle puanlamak.

## 2. Modeller (hepsi 2026-12-01 bilgisiyle donduruldu)

Kod: `src/deprem/fay_canli.py`, `scripts/fay_canli.py`. Donmuş parçalar `forecasts/fay_hafizasi/donmus/`.

**Parça düzeyi (Türkiye, 1.651 fay parçası, M≥6,5 başlama):**

- **ETAS (referans):** PR #24/#26'daki parça ETAS'ı ile aynı tanım (M≥5,5, 1900'den, derinlik ≤ 70 km,
  dt_max 10 yıl); 2026-12-01'e kadar uyumlanır ve dondurulur. Pencere beklentisi: arka plan + pencere
  başlamadan önce bilinen depremlerin doğrudan artçıları (Omori integrali, ETAS uzay çekirdeği);
  Gutenberg-Richter ile M≥6,5'e ölçeklenir; her parçanın başlama bölgesine (en yakın parçası o olan,
  20 km içindeki 2 km × 2 km noktalar) toplanır.
- **Model (sınanan):** ETAS × parçanın **düzeltilmiş fay hafızası çarpanı** (PR #26, haritasız sürüm,
  `apply_event_fixed`, ortak ağırlık + sabit başvuru hızı; PR #26 ile aynı tohumlar 2026/2027,
  K = 200 örnek). Çarpan = hafızalı yıllık kırılma olasılığı / hafızasız yıllık kırılma olasılığı,
  pencere başlangıcında. Bu, PR #26'daki D2 karşılaştırmasının canlı karşılığıdır.
  Diri Fay Haritası izleri **kullanılmaz** (PR #26'da sızıntı şüphesi nedeniyle).

**Hücre düzeyi (Geniş Marmara, 39,5-41,5 K / 25,5-31,0 D, 0,1° hücreler, M≥5,0):**

- **ETAS (referans):** PR #25 yıllık modelinin ETAS'ı (M≥4,5, 1964'ten, uyum bölgesi 38,5-42,5 K /
  24-32,5 D, derinlik ≤ 40 km); 2026-12-01'e kadar uyumlanır ve dondurulur.
- **ETAS + Coulomb (sınanan):** PR #25'in mekanik kısmı: 1900 sonrası M≥6 depremlerin Coulomb gerilme
  değişimi (Diri Fay Haritası izli kaynaklar, PR #25 ile aynı) → Dieterich hız-durum kazancı
  (Aσ = 0,04 MPa, τ̇ = 0,01 MPa/yıl), arka plan kısmına uygulanır ve bölge toplamı korunacak biçimde
  normalize edilir (PR #25 H1 ile aynı). Kazanç tablosu pencere başlangıcına göre aylık önceden hesaplanır.

PR #25'in "ana" yıllık sayıları (M≥5-6 için ETAS, M≥6,5 için fay parçaları) bu iki katmanın
birleşimidir; aylık özet dosyası Çekirdek Marmara ve İstanbul açıkları için bu olasılıkları da yazar
(okunur özet; sınamaya ayrıca girmez).

## 3. Pencereler ve kayıt

- İlk pencere 2026-12-02 00:00 → 2027-01-01 00:00 UTC; sonra her takvim ayı.
- Her pencerenin tahmini, pencere başlamadan **önce** ve en çok 12 gün önce verilir ve
  `forecasts/fay_hafizasi/aylik/` altına yazılır (GitHub Actions, `fay-canli-kayit` dalı).
  Geçmiş tahmin dosyaları hiçbir zaman değiştirilmez.
- Tahmini pencere başlamadan önce commit'lenmemiş bir pencere puanlamaya **girmez** (iki model için de).
- Tahmin anındaki deprem bilgisi: proje kataloğu (2026-12-01'e kadar) + o tarihten sonra AFAD, EMSC ve
  USGS'den en az ikisinde görünen M≥4,5 depremler (bölüm 4'teki eşleştirme).

## 4. Puanlama kataloğu (AFAD, USGS, EMSC çapraz kontrolü)

- Üç kurumdan Türkiye kutusu (35,5-42,5 K, 25,5-45 D) çekilir. Aynı deprem: |Δt| ≤ 30 sn ve ≤ 60 km.
- Bir deprem **en az iki kurumda** görünüyorsa sayılır. Büyüklük: kurumların büyüklüklerinin ortancası.
  Konum ve derinlik: AFAD > EMSC > USGS önceliği.
- Hedef M≥6,5 olay: derinlik ≤ 40 km, dış merkezi bir parçaya ≤ 20 km → o parça ve pencere. Artçılar
  dahil (tüm M≥6,5; D2 ile aynı).
- Hedef M≥5,0 olay (H2): derinlik ≤ 40 km, Geniş Marmara hücresi içinde.
- Değerlendirme günü bir kurum erişilemezse değerlendirme en fazla 30 gün ertelenir; sonra erişilebilen
  kurumlarla (en az ikisi) yapılır.

## 5. Yeniden dondurma kuralı

Dondurmadan sonra Türkiye'de çapraz kontrollü bir **M≥6,5** deprem olursa, donmuş parçalar aynı kodla
(`scripts/fay_canli.py dondur --kesim <tarih>`), aynı ayarlarla ve güncel katalogla yeniden üretilir;
yeni tablolar yalnız **sonra verilen** tahminlerde kullanılır. Yeniden dondurma yapılana kadar eski
tablolar kullanılır (otomatik iş `YENIDEN_DONDUR.txt` uyarısı yazar). Parametre, eşik, ızgara ya da
yöntem değiştirilmez. Çarpan tablosu 2031-12 ayında biter; dönem uzarsa aynı kuralla yeniden dondurulur.

## 6. Hipotezler ve karar kuralı

Ölçüt: pencere × birim Poisson olasılıklarıyla log-olabilirlik oranı
LLR = Σ n·ln(λ_model/λ_ref) − Σ(λ_model − λ_ref); olay başına kazanç = LLR / N (doğal log).

- **H1 (birincil):** ETAS × fay hafızası çarpanı, M≥6,5 depremlere ETAS'tan daha yüksek olasılık verir
  (Türkiye fay parçaları). H0: kazanç ≤ 0.
- **H2 (birincil):** ETAS + Coulomb hız-durum, Geniş Marmara'da M≥5,0 depremlere ETAS'tan daha yüksek
  olasılık verir. H0: kazanç ≤ 0. (Geçmiş veride −0,50 ile kaldı; canlı sınama ikinci bir şanstır.)

p değeri (koşullu benzetim): gözlenen olay sayısı N sabit tutulur; N olay referans modelin (ETAS)
oranlarıyla birimlere dağıtılır ve Σ ln(λ_model/λ_ref) hesaplanır; p = bu toplamın gözlenene eşit ya da
büyük çıkma oranı (10 000 benzetim, tohum 2026). Böylece "deprem oldu" bilgisinin kendisi değil, yalnız
depremlerin modelin daha yüksek olasılık verdiği yer ve zamanlara düşüp düşmediği ölçülür. İki hipotez
için Holm düzeltmesi.

- **Destekleniyor:** en az 5 hedef olay, kazanç > 0 ve Holm p < 0,05.
- **Desteklenmedi:** en az 5 hedef olay ve kazanç ≤ 0.
- **Kararsız:** 5'ten az olay, ya da kazanç > 0 ve Holm p ≥ 0,05.

Değerlendirme: her yıl 1-2 Aralık'ta **ara bakış** (karar sayılmaz). **Asıl değerlendirme 2031-12-01**
(ilk 60 pencere). O gün bir hipotezde 5'ten az olay varsa kayıt aynı kurallarla sürer ve 5 yılda bir
yeniden bakılır (en geç 2046-12-01).

## 7. Önceden beklenti (dürüst not)

- Türkiye'de M≥6,5 yılda ortalama ~0,3 (1900-2025: 38 ana şok). 5 yılda 1-2 olay beklenir; bu yüzden
  H1'in 2031'de "kararsız" çıkması olasıdır. Marmara'da M≥6,5 yılda ~0,03; Marmara için tek başına
  bir karar onlarca yıl alır. **Odak Marmara olduğu hâlde karar Türkiye geneliyle verilir**, çünkü aynı
  model ve aynı sorudur ve başka türlü sınanamaz; Marmara sonucu her bakışta ayrıca raporlanır.
- Geniş Marmara'da M≥5 yılda ~0,9 (1975-2025: 46). 5 yılda ~4-5 olay beklenir.
- Hafıza çarpanı Marmara'da 1'e yakın (PR #26: 30 yıllık ana fay %26 hafızalı, %25 hafızasız); yani
  bu kayıt Marmara için hafızanın sonucu **değiştirmediğini** öngörüyor.

## 8. İkincil (karar vermez)

- H1 yalnız Marmara parçaları (`marmara` sütunu).
- Hafızalı − hafızasız yenilenme modeli (ETAS'sız), M≥6,5, Türkiye.
- ETAS × çarpan − ETAS, M≥6,0 (b ile ölçekli), Türkiye.
- Marmara ETAS − uzun dönem sabit hız (arka plan / (1 − dallanma oranı)), M≥5,0.
- Sayım testleri: her modelin toplam beklenen sayısı ile gözlenen (Poisson kuyrukları).
- Aylık özet: Çekirdek Marmara ve İstanbul açıkları için M≥5 / 5,5 / 6 / 6,5 en az bir deprem olasılığı.

```bash
python scripts/fay_canli.py tahmin          # sıradaki ay
python scripts/fay_canli.py degerlendir --yaz
```

## Sapmalar

(Olursa buraya, tarihleriyle ve sonuçlar görülmeden önce eklenir.)

- **Düzeltme 0 (2026-12-01, ilk pencere başlamadan ve hiçbir veri puanlanmadan önce):** ilk sürümde p
  değeri toplam olay sayısını da benzetiyordu; olay beklentisi çok küçük olduğundan tek bir deprem bile
  (modelden bağımsız olarak) küçük p veriyordu. Sahte bir katalogla yapılan kod denemesinde fark edildi ve
  p değeri gözlenen olay sayısına koşullu yapıldı (yukarıdaki paragraf).
