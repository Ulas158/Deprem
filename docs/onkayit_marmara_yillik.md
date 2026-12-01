# Ön kayıt: Marmara yıllık olasılık modeli (olasılık + mekanik kırılma)

*Yazılış: 1 Aralık 2026. Bu dosya sonuç hesaplanmadan önce depoya işlenir; aşağıdaki kurallar sonuç
görüldükten sonra değiştirilmez. Değişiklik gerekirse ayrı bir "sapma" bölümüne tarihle yazılır.*

## Amaç

Marmara için her yıl, o yılın 1 Ocak'ına kadarki bilgiyle, "bu yıl en az bir M≥m deprem olma
olasılığı"nı üreten ve geçmiş depremlerle olasılıksal olarak sınanan bir model kurmak. Model üç
parçadan oluşur:

1. **Kümelenme (ETAS):** depremler deprem doğurur; kısa vadeli artış.
2. **Yenilenme (BPT, fay hafızası):** büyük kırılma bir fay parçasını boşaltır, yük yavaşça yeniden
   birikir. PR #24'teki belirsiz hafızalı fay parçası modeli (`src/deprem/fault_memory.py`).
3. **Mekanik kırılma (Coulomb gerilme aktarımı):** her büyük deprem çevresindeki faylarda gerilmeyi
   artırır ya da azaltır (King, Stein & Lin 1994). İki fiziksel yolla modele girer:
   - **Hız-durum sürtünmesi (Dieterich 1994):** gerilme adımı arka plan deprem hızını geçici olarak
     değiştirir (küçük-orta depremler için, H1).
   - **Saat kayması (Parsons 2004; Murru vd. 2016'daki BPT + Coulomb uygulaması):** gerilme artışı
     yenilenme saatini ileri, azalışı geri alır (büyük depremler için, H2).

Neden mekanik simülasyonun (PR #21) kendisi değil? O model büyük deprem sınavını geçemedi ve geçmiş
her yıl için tam doluluk haritası saklanmadı; geriye dönük yıllık sınamaya sokulamaz. Burada aynı
fizik (gerilme aktarımı) analitik ve tekrar üretilebilir biçimde kullanılır. PR #21'in 2026 doluluğu
yalnız duyarlılık olarak, sınanmamış etiketiyle raporda gösterilir; ana tahmine ağırlıkla girmez.

## Bölgeler (donduruldu)

- **Sınama bölgesi (geniş Marmara):** 39,5-41,5 K, 25,5-31,0 D, derinlik ≤ 40 km.
- **Çekirdek Marmara (2027 tahmini için):** 40,0-41,3 K, 26,0-30,5 D (PR #24 ile aynı).
- **İstanbul açıkları:** 40,6-41,2 K, 27,9-29,4 D.
- **ETAS uyum bölgesi** (kenar etkisini azaltmak için daha geniş): 38,5-42,5 K, 24,0-32,5 D.
- Hücreler: 0,1° × 0,1°.

## H1 (birincil): Coulomb + hız-durum, ETAS'a bilgi katıyor mu? (M≥5,0, geniş Marmara)

**Veri:** USGS + EMSC birleşik katalog (`fetch_catalogs.py`), büyüklük Mw öncelikli.

**ETAS (referans):** `deprem.forecast.ETAS`, m0 = 4,5, uyum bölgesindeki olaylarla 1964-01-01'den
Y-01-01'e kadar en çok olabilirlikle; 5 yılda bir yeniden uyum (1975, 1980, ...). Y yılı için
beklenen M≥5,0 sayısı hücre başına: arka plan μ·u(hücre) + 1 Ocak'a kadar bilinen olayların
doğrudan artçılarının Y yılı içindeki integrali (analitik; PR #24'teki `fault_memory_etas.py` ile aynı
yaklaşım), Gutenberg-Richter (ETAS'ın b'si) ile M≥5,0'a ölçeklenir.

**Coulomb kaynakları:** 1900'den Y'ye kadar M≥6,0, derinlik ≤ 40 km, sınama bölgesine 300 km içindeki
depremler. Geometri: Wells & Coppersmith (1994) boyutlu, en yakın GEM fayının doğrultu/eğim/rake'ini
alan düzgün kaymalı dikdörtgen, merkez üssüne ortalanmış (`faults/coulomb.py: build_sources`);
1900 sonrası M≥6,5 depremlerden Diri Fay Haritası 2026'da tarihi tutan kırık izi olanlarda kaynak, o
izlerle eşleşen fay parçaları boyunca dikdörtgenler dizisidir (toplam moment Mw'den, boy oranında
dağıtılır). Kırık izi depremden sonra bilinen bir bilgidir; geleceği görmez.

**Alıcı:** hücre merkezi, 10 km derinlik, en yakın GEM fayının doğrultu/eğim/rake'i, μ' = 0,4.
Olay başına ΔCFF ±1 MPa ile kırpılır (kırık içi tekillik).

**Hız-durum kazancı:** Dieterich (1994), sabit yükleme hızı τ̇ ile ardışık gerilme adımları:
g ← g·exp(−ΔCFF/Aσ) adımda, aralarda g(t) = 1 + (g₀ − 1)·exp(−t/t_a), t_a = Aσ/τ̇, hız oranı R/r = 1/g.
Sabit değerler: **Aσ = 0,04 MPa, τ̇ = 0,01 MPa/yıl (t_a = 4 yıl)**. Yıllık kazanç G(hücre, Y) = Y yılı
içindeki R/r ortalaması (aylık 12 noktayla).

**Birleşik model (birincil, "uzaysal"):** λ = μ·u·G̃ + tetiklenen; G̃ = G / (Σ μu G / Σ μu) sınama
bölgesinde, yani toplam arka plan hızı değişmez, fizik yalnız "nerede" sorusuna katkı yapar.
İkincil: normalize edilmemiş G (zaman + yer).

**Hedef:** 1975-2025, sınama bölgesindeki M≥5,0 depremler (artçılar dahil; ETAS onları zaten bekler).
**Puan:** hücre-yıl Poisson log olabilirliği; olay başına bilgi kazancı IG = (LL_B − LL_ETAS)/N.
Güven aralığı ve p: yıl blokları ile bootstrap (2000 tekrar), tek yönlü (IG > 0).

## H2 (birincil): Coulomb saat kayması, fay hafızasına bilgi katıyor mu? (M≥6,5, Türkiye geneli)

Büyük deprem sayısı Marmara'da sınama için çok az (1900-2025'te 4). Fizik her yerde aynı olduğu için
sınama PR #24'ün Türkiye geneli parça-yıl düzeninde yapılır; Marmara ayrıca betimsel raporlanır.

**Temel:** PR #24 hafızalı modelinin **Diri Fay Haritası izleri olmadan** (sızıntısız) sürümü
(`fault_memory.py --no-tdfh`, aynı tohum 2026, aynı K = 200, aynı ızgara, aynı ağırlıklar).

**Saat kayması:** parça s'nin orta noktasında 10 km derinlikte, parçanın doğrultusu ve GEM eğim/rake'iyle
olay başına ΔCFF (±1 MPa kırpılmış), H1'deki kaynaklarla (1900 sonrası M≥6,0, Türkiye kutusu ve
300 km çevresi). C_s(t) = t'ye kadar (dahil) olayların ΔCFF toplamı. Örnek k'de, son kırılmadan sonra
biriken kayma: Δt = (C_s(Y) − C_s(son_k)) / Δσ × μ_{g,s,k}, **Δσ = 3 MPa** (karakteristik gerilme
düşümü; yükleme hızı τ̇ = Δσ/μ). Tahmin tehlikesi t_eff = max(Y − son_k + Δt, 0,01·μ) ile hesaplanır.
Parçacık ve ızgara ağırlıkları değiştirilmez (temel modelinkiyle aynı).

**Hedef ve puan:** PR #24 H1 ile aynı: 1900-2025, M≥6,5 ana şoklar, parçaya ≤ 20 km, başlama olasılığı
q = p × (10 km / L_kar), taban karışımı 0,9 q_R + 0,1 q_P, Bernoulli parça-yıl log olabilirliği,
olay başına kazanç, 10 yıllık blok bootstrap, tek yönlü p.

## Karar kuralı

H1 ve H2 için Holm düzeltmesi. Bir bileşen yalnız **IG > 0 ve Holm p < 0,05** ise "destekleniyor"
denir. Tek tek deprem örnekleri, ikincil analizler ve eşik altı olumlu eğilimler kanıt sayılmaz.

## İkincil (betimsel, karar vermez)

- H1: normalize edilmemiş G; Aσ ∈ {0,01; 0,04; 0,1} MPa × τ̇ ∈ {0,001; 0,01} MPa/yıl ızgarası
  (1975-1999 ile seçip 2000-2025'te puanlama); M≥5,5 eşiği; ETAS ve Poisson'a (uzun dönem
  düzleştirilmiş sabit hız) karşı her modelin puanı.
- H2: Δσ ∈ {1, 3, 10} MPa; Marmara alt bölgesi; TDFH izli sürüm (PR #24 birincili) üzerine kayma.
- Kalibrasyon: geniş Marmara'da yıllık M≥5,0 sayısının modelin %95 Poisson aralığında kaldığı yılların
  oranı (N-testi).

## 2027 tahmini (sınama değil, çıktı)

1 Aralık 2026'ya kadarki bilgiyle 2027 yılı için çekirdek Marmara ve İstanbul açıklarında en az bir
M≥5,0, M≥6,0, M≥6,5 ve M≥7,0 deprem olasılığı; ayrıca 10 ve 30 yıllık M≥6,5/M≥7,0.

- M≥5,0 ve M≥6,0: ETAS (H1 destekleniyorsa ETAS + hız-durum).
- M≥6,5 ve M≥7,0: fay parçalarında başlama olasılıkları (H2 destekleniyorsa saat kaymalı) + ETAS'ın
  tetiklenen kısmı. M≥7,0 için M≥6,5 olasılığı Gutenberg-Richter (b = 1) ile 10^−0,5 katına indirilir
  (varsayım raporda açıkça yazılır).
- Desteklenmeyen bileşenle hesaplanan sayılar yalnız duyarlılık olarak, yan sütunda verilir.
- Yayımlanmış değerlerle (Parsons 2004; Murru vd. 2016) yan yana konur; bu bir tutarlılık
  kontrolüdür, sınama değildir.

## Sapma (1 Aralık 2026, kod yazılırken, hiçbir sınama sonucu görülmeden önce)

H2'nin temeli, Diri Fay Haritası izleri **kullanılmayan** (sızıntısız) hafıza modelidir. Ama Coulomb
kaynak geometrisi izlerden alınırsa, kırılan parçalar üzerinde büyük negatif ΔCFF oluşur ve haritanın
"yalnız son depremi yazma" sızıntısı saat kayması yoluyla geri girer. Bu yüzden **H2 birincil
sınamasında Coulomb kaynakları yalnız dikdörtgendir** (merkez üssüne ortalanmış, en yakın GEM fayının
mekanizması; iz geometrisi kullanılmaz). İz geometrili kaynaklarla yapılan H2 ikincil (betimsel) olarak
raporlanır. H1'de (1975-2025, Marmara) kaynak geometrisi ön kayıttaki gibi kalır; ikincil olarak
dikdörtgen geometriyle de puanlanır.

## Sonuç sonrası notlar (1 Aralık 2026, sonuçlar görüldükten sonra eklendi)

Yukarıdaki kurallar değiştirilmedi; ön kayıtlı sonuçlar aynen raporlandı (`reports/marmara_yillik.md`).
Sonuçlardan sonra fark edilen: H2'nin temeli olan PR #24 hafıza modeli, kırık yeri örneklenen
depremlerde ağırlıkları parça parça hesapladığı için "parça kırıldı" diyen örnekleri neredeyse tamamen
eliyor (rapor bölüm 4). Bu nedenle ön kayıtsız bir düzeltme denendi (`marmara_saat.py --olay-duzeltme`:
örneklenen kırığın olay terimi tekrar süresi μ ile çarpılır). Bu ek analiz karar vermez.
