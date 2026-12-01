# Ön kayıt: Fay hafızası modelindeki ağırlık hatasının düzeltilmesi ve sızıntı sınaması

*Yazılış: 1 Aralık 2026. Bu dosya, düzeltilmiş modelin hiçbir sonucu (gerçek ya da sentetik veri)
hesaplanmadan önce depoya işlenir. Aşağıdaki kurallar sonuç görüldükten sonra değiştirilmez; değişiklik
gerekirse en alttaki "sapmalar" bölümüne tarihle yazılır.*

Önceki çalışmalar: PR #24 (`docs/onkayit_fay_hafizasi.md`, `reports/fault_memory.md`) ve PR #25
(`reports/marmara_yillik.md`, bölüm 4).

## 1. Hata ne?

PR #24 modeli her ~10 km fay parçasının geçmişini K = 200 örnekle (parçacık) taşır. Kırılma yeri belirsiz
bir depremde her örnek, kırılan parça kümesini ayrı çeker. Ağırlık **her parça için ayrı** hesaplanır:
örnek "bu parça kırıldı" diyorsa ağırlığa yenilenme yoğunluğu f(Δt) (≈ 1/μ, binde birkaç), "kırılmadı"
diyorsa sağkalım S(Δt) (≈ 0,5-1) girer. Deprem gözlendiği hâlde, "kırılmadı" diyen örnekler yüzlerce kat
ağır basar. PR #25'te ölçüldü: 1999 İzmit parçalarında örneklerin %70-%94'ü kırılma diyor, ağırlığın
%0,3-%2,9'unu alıyor. Yani harita izi olmayan depremler modelde neredeyse yok sayılıyordu.

İkinci, daha ince sorun: bir depremin kırdığı parçalar aynı örnekte birlikte çekildiği hâlde ağırlıklar
parça parça hesaplandığı için, komşu parçaların geçmişi "kırık nereye uzandı?" sorusuna hiç bilgi
taşımıyordu (parçalar arası ortak olabilirlik yok).

## 2. Düzeltme (donduruldu)

**(a) Olay terimi uzun dönem hıza göre ölçeklenir.** Kırık örnekleyicisi (W&C 1994 ilişkileri, merkez
üssü saçılımı) kırığın nerede olduğuna dair hafızasız (Poisson) inancı temsil eder. Hafızalı modelin bu
inancı değiştirme payı, yenilenme tehlikesinin uzun dönem hıza oranıdır. Örnek k parçayı kırıyorsa olay
terimi `log f(Δt) + log μ`; kırmıyorsa (o depremde) `log S(Δt)` (bir sonraki olayda ya da tahmin anında
tembel olarak eklenir). Hafızasız durumda (Poisson) iki seçenek tam olarak eşit ağırlık alır; böylece
kırığın yeri hakkındaki inanç yalnız gerçek hafıza bilgisiyle değişir. Bu, H1/H2'de kullanılan "hafıza
çarpanı = hafızalı / hafızasız oran" tanımıyla da tutarlıdır.

**(b) Bir depremin dokunduğu parçalar birlikte ağırlıklandırılır.** Her deprem için, en az bir örnekte
kırılan parçaların kümesi A bulunur. Her ızgara noktasında örnek k'nın ortak log ağırlığı

    W_k = Σ_{s∈A} [ ll_{s,k} + (kırıldıysa log f(Δt) + log μ_{s,k}; kırılmadıysa log S(Δt)) ],  Δt = y − son_{s,k}

(A'daki parçaların o ana kadarki olabilirlikleri ile bu depremin teriminin toplamı) hesaplanır.
Örnekler W_k ile sistematik yeniden örneklenir; A'daki bütün parçaların durumu (son kırılma yılı, μ)
aynı örnek indeksiyle birlikte kopyalanır. Ardından A'daki parçaların ağırlıkları eşitlenir. Bu, etkileşen
parça kümelerinde ortak, kümeler arasında çarpanlara ayrılmış bir parçacık süzgecidir (Boyen-Koller
yaklaşımı). Kümenin olabilirlik katkısı log ortalama_k exp(W_k) ızgara kanıtına eklenir.

**(c) Izgara kanıtı.** Izgara (α, ε_g) ağırlığı = öncül × exp(τ · [birikmiş küme katkıları +
Σ_s log ortalama_k (o anki parça ağırlıkları)]), τ = 0,2 (PR #24'teki değer, değiştirilmedi).

Değişmeyen her şey PR #24 ön kaydındaki gibidir: parçalar, μ öncülü, α × ε_g ızgarası, T_c = 1500,
ileri-bekleme başlangıcı, K = 200, deprem listesi ve eşikleri, kırık örnekleyicisi, BPT tahmini, başlama
olasılığına çevirme (10 km / L_kar), %10 taban karışımı, hedef tanımları, puanlama, 10 yıllık bloklu
bootstrap (2000 tekrar).

## 3. Sentetik doğrulama: yöntem gerçeği bilinen veride çalışıyor mu? (önce yapılır)

Gerçek veride sonuç okunmadan önce yöntem, gerçeğin bilindiği yapay dünyalarda denenir. Yapay dünya,
gerçek parça ağı (1.651 parça) üzerinde 1000-2025 yılları için kurulur:

- Her parçanın gerçek μ'sü modelin öncülünden bir kez çekilir (ε_g = 0).
- Her yıl her parça, tehlike × (parça boyu / L_kar) olasılığıyla bir deprem başlatır.
  - **Hafızasız dünya:** tehlike = 1/μ (sabit).
  - **Hafızalı dünya:** tehlike = BPT(μ, α = 0,5) yenilenme tehlikesi, parçanın son kırılmasından beri
    geçen süreyle (1000'de başlangıç ileri-bekleme dağılımından).
- Büyüklük M = M_kar + N(0; 0,25²); M < eşik ise deprem yok sayılır. Kırık, modelin örnekleyicisiyle
  aynı kuralla (W&C boyu, merkez seçimi, grafik mesafesi) gerçek olarak çizilir; kırılan parçaların
  saati sıfırlanır.
- Gözlem: 1500-1699 M≥7 ve 1700-1899 M≥6,5 depremler büyüklük hatası 0,3, konum hatası 30 km ile;
  1900-2025 M≥6,5 depremler büyüklük hatası 0,1, konum hatası 10 km ile kataloğa yazılır.
- "Harita": her parçada yalnız son (1900 sonrası) kırılmanın tarihi yazılır. Gerçek veride harita izi
  alan aletsel depremlerin oranı kadar sentetik deprem, en büyükten başlayarak harita izi alır; izi, haritada o tarihi taşıyan parçalardır (sonradan yeniden kırılan parçalar düşer).
- Hedef: 1900-2025 depremlerinin başladığı parça; H1 ile aynı puan.

Her dünya türü için 12 bağımsız dünya üretilir (tohumlar 1-12). Her dünyada dört sürüm çalışır:
eski (hatalı) / düzeltilmiş × haritasız / haritalı.

**Ön koşul V1 (yanlılık yok):** Hafızasız dünyalarda düzeltilmiş haritasız sürümün H1 kazancının
12 dünya ortalaması için tek yönlü t-testi p ≥ 0,05 olmalı (yani hafıza olmayan yerde hafıza "bulmamalı").
**Ön koşul V2 (güç):** Hafızalı dünyalarda düzeltilmiş haritasız sürümün ortalama H1 kazancı > 0 ve
tek yönlü t-testi p < 0,05 olmalı.

V1 sağlanmazsa yöntem yanlı sayılır ve gerçek verideki olumlu sonuç kanıt sayılmaz. V2 sağlanmazsa
yöntemin bu veri miktarında hafızayı görecek gücü olmadığı yazılır (olumsuz gerçek sonuç da "hafıza
yok" diye okunmaz).

## 4. Gerçek veride sınamalar

**D1 (birincil):** Düzeltilmiş, haritasız hafızalı model (taban karışımlı) − hafızasız eşi;
M≥6,5 ana şoklar, 1900-2025, Bernoulli parça-yıl log olabilirliği, olay başına kazanç.
**D2 (birincil):** ETAS × düzeltilmiş haritasız hafıza çarpanı − ETAS; tüm M≥6,5, 1920-2025,
Poisson parça-yıl log olabilirliği (PR #24'teki ETAS referansı, aynı ayarlarla yeniden hesaplanır).

Karar: kazanç > 0 ve Holm düzeltmeli (D1, D2) p < 0,05 ise "destekleniyor". Ayrıca V1 sağlanmış olmalı.
Harita izli sürüm birincil değildir, çünkü sızıntı şüphesi vardır.

**S1 (sızıntı sınaması):** Gerçek veride düzeltilmiş haritalı sürümün kazancından haritasız sürümün
kazancı çıkarılır: Δ_gerçek = IG(haritalı) − IG(haritasız) (H1 hedefleri). Aynı fark hafızasız sentetik
dünyalarda hesaplanır (burada fark yalnız sızıntıdan ve şanstan gelebilir). Δ_gerçek, hafızasız
dünyalardaki Δ dağılımının 95. yüzdeliğinin altındaysa haritanın getirdiği ek kazanç **sızıntıyla
açıklanabilir** sayılır ve kanıt değildir. Üstündeyse "sızıntıyla tam açıklanamıyor" denir (bu da tek
başına kanıt değildir; yalnız ileriye dönük sınamayla doğrulanabilir).

## 5. İkincil (karar vermez)

- Düzeltilmiş haritalı sürümün D1/D2 puanları.
- Yalnız (a) düzeltmesi (ortak ağırlık yok) ve yalnız (b) (μ ölçeklemesi yok) sürümler.
- M≥6,0 ve M≥7,0 eşikleri; Marmara alt bölgesi (40,0-41,3 K; 26,0-30,5 D).
- 1999 İzmit parçalarında "kırıldı" diyen örneklerin ağırlık payı (hatanın giderildiğinin kontrolü).
- Marmara: 2026 başından 30 yıllık kırılma ve başlama olasılıkları (sınama değil, tutarlılık kontrolü).
- Örnek çeşitliliği (etkin örnek sayısı) ve K = 500 ile duyarlılık.

## 6. Neyin kanıt sayılmayacağı

Tek tek depremlerde "model haklı çıktı" örnekleri; ikincil analizler; eşik geçilmeden görülen olumlu
eğilimler; sızıntı sınamasını geçemeyen harita izli sonuçlar.

## Sapmalar

**Sapma 1 (1 Aralık 2026, 17:20 UTC; gerçek veride hiçbir düzeltilmiş sonuç hesaplanmadan önce).**
Bölüm 3'teki sentetik doğrulama tam da bunun için yapıldı ve ilk üç yapay dünyada (1 hafızalı, 2
hafızasız) bölüm 2(a)'daki ölçeklemenin yanlı olduğunu gösterdi: "log μ" terimi her örneğe ve her ızgara
noktasına kendi μ'sü kadar ödül veriyor, bu da tekrar süresini sistematik olarak uzatıyor (üç dünyada da
ε_g ızgaranın ucuna, +0,8'e gitti; gerçek değer 0). Sonuç: hafızalı dünyada bile kazanç −0,14, hafızasız
dünyalarda −0,17 ve −0,31. Düzeltme: olay terimi μ yerine parçanın **sabit başvuru hızına** bölünür,
`log f(Δt) − log r_s`, r_s = öncülün E[1/μ] ortalaması (ızgaradan ve örnekten bağımsız). Bu, örnekleyicinin
"hafızasız, sabit hızlı" inancına göre geçerli bir önem ağırlığıdır ve μ'ye yanlılık getirmez. Ortak
ağırlıklandırma (2b) ve kanıt (2c) aynen kalır. Bundan sonra "düzeltilmiş" bu sürümdür; ilk düzeltmenin
(log μ) üç dünyalık sonucu raporda ayrıca verilir. V1, V2, D1, D2 ve S1 kuralları değişmedi; sentetik
dünyalar yeni sürümle baştan çalıştırılır. Ayrıca her yapay dünyada "kâhin" (gerçek μ, α ve son kırılma
zamanlarını bilen model) hesaplanır: yöntemin ulaşabileceği üst sınırı gösterir, karar vermez.

## Sonuç sonrası notlar (1 Aralık 2026, sonuçlar görüldükten sonra)

Kurallar değiştirilmedi; ön kayıtlı sonuçlar aynen raporlandı (`reports/fay_hafizasi_duzeltme.md`).
V1 ve V2 sağlandı; D1 ve D2 ön kayıtlı eşiği geçti; S1: harita katkısı sızıntıyla açıklanabilir.

Sonuç sonrası ek analiz (ön kayıtta yoktu): aynı bloklu bootstrap testi hafızasız yapay dünyalarda %25
yanlış alarm verdi. Gerçek D1 kazancı hafızasız dünyaların kazanç dağılımına göre sıra p ≈ 0,15.
Bu nedenle D1/D2'nin eşiği geçmesi kanıt sayılmadı. Bundan sonraki ön kayıtlarda p değeri, bootstrap
yerine (ya da yanında) hafızasız yapay dünyalarla kalibre edilmelidir.
