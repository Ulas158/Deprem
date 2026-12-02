# Ön kayıt: Belirsiz hafızalı fay parçaları (yenilenme + olasılıksal başlangıç durumu)

*Yazılış: 1 Aralık 2026. Bu dosya, sonuç hesaplanmadan önce depoya işlenir; aşağıdaki kurallar
sonuç görüldükten sonra değiştirilmez. Değişiklik gerekirse ayrı bir "sapma" bölümüne tarihle yazılır.*

## Neden yeni yöntem?

25 Kasım çalışması (PR #18, `reports/fault_energy.md`) her 1 km parçada biriken yükü **tek bir sayı**
olarak hesapladı: saat 1700'de sıfırdan başladı, geçmiş kırık boyları tek bir tahminle verildi. Asıl
zayıflık buydu: 1700'deki yük ve tarihsel kırıkların boyu bilinmiyor, ama hesap biliyormuş gibi davrandı.
Ayrıca gösterge M≥5,5 depremlerin hepsine (çoğu artçı) karşı ETAS'ın içine özellik olarak eklendi.

Bu çalışma üç şeyi kökten değiştirir:

1. **Yük yerine olasılık.** Her parça için "yük" değil, doğrudan "bu yıl kırılma olasılığı" üretilir
   (yenilenme modeli, BPT; Matthews vd. 2002; WGCEP/UCERF uygulaması).
2. **Bilinmeyen başlangıç bir dağılımdır.** Her parçanın 1500'deki "son kırılmadan beri geçen süresi"
   tek değer değil, durağan yenilenme sürecinin ileri-bekleme dağılımından çekilen örneklerdir. Tarihsel
   kırıkların boyu, yeri ve büyüklüğü de her örnekte belirsizliğiyle yeniden çekilir. Gözlenen deprem geçmişi
   her örneğe bir ağırlık (olabilirlik) verir: geçmişle uyumsuz başlangıç durumları kendiliğinden elenir
   (parçacık süzgeci / Bayesçi güncelleme). Yalnız o yıldan önceki depremler kullanılır.
3. **Doğru hedef.** Hafıza hipotezi büyük kırılmalar içindir; hedef M≥6,5 depremlerdir, artçılar ETAS'ın
   işidir. Hafızanın katkısı, aynı uzun dönem hızına sahip **hafızasız** (Poisson) modelle ve ETAS'la
   karşılaştırılır.

Bilinen gerçek kırık boyları: 1900 sonrası depremler için Türkiye Diri Fay Haritası 2026'da (MTA)
"son deprem tarihi" o depremin tarihi olan fay izleri, kırığın gerçek yeri olarak kullanılır (bu bilgi
olay olduktan sonra kullanılır; geleceği görmez). Haritada izi olmayan depremlerde kırık boyu
Wells & Coppersmith (1994) ilişkisinden saçılımıyla çekilir.

## Model (donduruldu)

**Parçalar.** GEM küresel aktif fay veritabanı (Türkiye kutusu 35,5-42,5 K, 25,5-45 D), en iyi kayma
hızı ≥ 1 mm/yıl ve boyu ≥ 10 km olan segmentler; her segment eşit boylu ~10 km parçalara bölünür
(n = yuvarla(boy/10), en az 1). Parça grafiği: aynı segmentteki ardışık parçalar ve uçları 5 km içinde
olan farklı segmentlerin uç parçaları birbirine bağlıdır.

**Parça başına uzun dönem tekrar süresi.** μ = D / v.
- v: GEM kayma hızı; (min, maks) varsa bu aralıkta tekdüze, yoksa en iyi değer × lognormal(σ=0,3).
- D (karakteristik ortalama kayma) = AD(M_kar) × exp(ε_g + ε_s). AD: Wells & Coppersmith (1994) tüm
  türler, log10 AD = −4,80 + 0,69 M. M_kar = 5,08 + 1,16 log10(L), L = parçanın bağlı olduğu fay ağının
  boyu, 15-150 km arasına sıkıştırılmış.
- ε_s ~ N(0; 0,3²) parça ve örnek başına; ε_g bölgesel ortak çarpan (ızgara, aşağıda).

**Düzensizlik katsayısı α** (BPT aperiodisite) ve **ε_g**: 5 × 5 ızgara,
α ∈ {0,3; 0,45; 0,6; 0,75; 0,9}, ε_g ∈ {−0,8; −0,4; 0; 0,4; 0,8}; öncül α'da tekdüze, ε_g'de N(0; 0,5²).
Izgara ağırlıkları her yıl o yıla kadarki geçmişle güncellenir.

**Bellek başlangıcı T_c = 1500.** Her örnekte her parçanın 1500'deki geçen süresi e0, BPT(μ, α)
sürecinin ileri-bekleme dağılımından ((1 − F(t))/μ yoğunluğu) çekilir.

**Kırık geçmişi (K = 200 örnek).** Kullanılan depremler: 1500-1699 arası M≥7 ve 1700-1899 arası M≥6,5
(tarihsel katalog, tercih edilen kayıtlar, şüpheli olmayanlar); 1900 sonrası M≥6,5, derinlik ≤ 40 km
(USGS + EMSC birleşik katalog). Her örnekte her depremin büyüklüğü (kendi hatası, yoksa 0,3), merkez üssü
(kendi yatay hatası, yoksa tarihselde 30 km, aletselde 10 km) yeniden çekilir; çekilen büyüklük eşiğin
altında kalırsa o örnekte kırık yoktur. Merkez üssüne 20 km içindeki en yakın parça tohumdur
(yoksa kırık yok). Kırık boyu L_r: log10 L_r = −3,22 + 0,69 M + N(0; 0,22²) (W&C 1994 yüzey kırığı).
Kırık, grafikte tohumdan en fazla L_r/2 uzaktaki parçalardan rastgele seçilen bir merkezin L_r/2
grafik mesafesi içindeki parçalarıdır. 1900 sonrası depremler için Diri Fay Haritası'nda tarihi
tutan izler varsa kırık, bu izlere 3 km içindeki parçalardır (örnekler arasında sabit).
Kırılan parçanın saati sıfırlanır.

**Olabilirlik ve ağırlıklar (yalnız Y yılından önceki veri).** Parça s, örnek k, ızgara g için:
ilk kırılma f(e0 + Δ1)/S(e0), sonrakiler f(Δi), son kırılmadan Y'ye sağkalım S(·). Örnek ağırlığı
parça başına normalize edilir. Izgara ağırlığı: öncül × Π_s [ortalama_k L_{g,s,k}]^τ, τ = 0,2
(bir kırık ~5 parçayı birlikte kırdığı için bağımlılık düzeltmesi).

**Tahmin.** Parça s'nin Y yılında kırılma olasılığı
p_R = Σ_g w_g Σ_k w_{g,s,k} [F(t+1) − F(t)]/S(t), t = Y − son kırılma.
Hafızasız eş (Poisson): p_P = Σ_g w_g ortalama_k [1 − exp(−1/μ)] (aynı ağırlıklar, aynı μ'ler).
Parçada **başlama** (merkez üssü) olasılığı: q = p × (10 km / L_kar), L_kar = W&C kırık boyu(M_kar),
en az parça boyu. Birincil hafızalı model taban ekli karışımdır: q_R* = 0,9 q_R + 0,1 q_P.

## Hedefler ve puanlama (donduruldu)

**Hedef olay:** M≥6,5 (USGS/EMSC birleşik, Mw öncelikli), derinlik ≤ 40 km, merkez üssü bir parçaya
≤ 20 km; en yakın parçaya atanır. 1900-2025.

**H1 (birincil):** Hafızalı model (q_R*) hafızasız eşinden (q_P) daha iyi mi?
Hedef kümesi: ana şoklar (aynı veya daha büyük bir depremden sonraki 365 gün ve 100 km içindekiler
çıkarılır). Puan: tüm parça-yıllar üzerinde Bernoulli log olabilirliği; olay başına bilgi kazancı
IG = (LL_R* − LL_P) / N_olay. Güven aralığı: 10 yıllık bloklarla bootstrap (2000 tekrar);
p değeri tek yönlü (IG > 0). Yalnız sonuç **IG > 0 ve p < 0,05** ise "destekleniyor" denir.

**H2:** ETAS × hafıza çarpanı, ETAS'tan daha iyi mi? Hafıza çarpanı g = q_R*/q_P. ETAS M≥5,5
olaylarla (1900'den Y−1'e) en çok olabilirlikle eğitilir, 5 yılda bir yeniden eğitilir, M≥6,5 beklenen
sayısı Gutenberg-Richter ile ölçeklenir ve her parçanın başlama bölgesine (en yakın parçası o olan,
20 km içindeki noktalar) toplanır. Puan: parça-yıl Poisson log olabilirliği, **artçılar dahil** tüm
hedefler, 1920-2025 (ETAS'ın en az 20 yıllık eğitimi olsun diye). Aynı bootstrap ve eşik.

**Çoklu test:** H1 ve H2 için Holm düzeltmesi. İkincil (yalnız betimsel, karar vermez):
yalnız öncül (ağırlıksız) sürüm, M≥6,0 ve M≥7,0 eşikleri, Marmara alt bölgesi
(40,0-41,3 K, 26,0-30,5 D), tarihleri karıştırılmış geçmişle plasebo.

**Marmara çıktısı:** 2026 başından 30 yıllık, ana Marmara fayı parçaları için kırılma olasılıkları;
yayımlanmış değerlerle (Parsons 2004 %53 ± 18; Murru vd. 2016 %47) yan yana konur. Bu bir sınama
değildir; yalnız tutarlılık kontrolüdür.

**Neyin kanıt sayılmayacağı:** Tek tek depremlerde "model haklı çıktı" örnekleri; ikincil analizler;
eşik geçilmediğinde görülen olumlu eğilimler.

## Sonuç sonrası notlar (1 Aralık 2026, sonuçlar görüldükten sonra eklendi)

Yukarıdaki kurallar değiştirilmedi; ön kayıtlı sonuçlar aynen raporlandı (`reports/fault_memory.md`).
Uygulama ayrıntısı (kod yazılırken, sonuçtan önce): "izlere 3 km içindeki parça" için parçanın
noktalarının en az yarısının izlere 3 km içinde olması şartı kullanıldı.

Sonuçlar görüldükten sonra fark edilen bir sızıntı: Diri Fay Haritası yalnız **son** depremi yazar.
Bir fay parçası 1939'da ve 1992'de kırıldıysa haritada yalnız 1992 görünür; bu yüzden haritadan
alınan 1939 kırığı, daha sonra yeniden kırılmayacak parçalardan oluşur. Bu, "yeni kırılan parça bir
süre sessiz kalır" etkisini yapay olarak güçlendirir. Bu nedenle ek (ön kayıtsız) bir duyarlılık
çalışması yapıldı: harita izleri hiç kullanılmadan, bütün kırıklar Wells & Coppersmith ilişkisiyle
çekildi. Karar bu kontrolün sonucuyla birlikte verilir.
