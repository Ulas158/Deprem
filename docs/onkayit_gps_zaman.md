# Ön kayıt: GPS sinyalleri Marmara'da M≥4 depremlerin ZAMANI hakkında bilgi taşıyor mu?

*Yazılış: 4 Aralık 2026. Bu dosya, GPS sinyali ile depremler arasındaki ilişki hiç hesaplanmadan
önce depoya işlenir. Aşağıdaki tanımlar, eşikler ve karar kuralı sonuç görüldükten sonra
değiştirilmez. Değişiklik gerekirse dosyanın sonuna tarihli "sapma" bölümü olarak eklenir.*

## Neden

Şimdiye kadarki bütün katalog tabanlı modeller (3B fiziksel, fay hafızası, öncü sinyal, biriken
gerilim, parametre araması) depremin **yeri** hakkında bilgi veriyor ama **zamanı** hakkında
şanstan iyi değil; yalnız ETAS (kümelenme) kanıtlı katkı veriyor. Katalog, fayın içinde olup
biteni yalnız deprem olduğunda gösterir. GPS ise yerin sürekli hareketini ölçer: fayın kilitli
kısmında biriken yük ve olası yavaş kayma (sessiz kayma) GPS'te görünebilir. Burada sınanan soru
dar ve ölçülebilirdir: **Bir M≥4 depremden hemen önceki günlerde yakındaki GPS istasyonlarının
olağan dışı hareketi, aynı yerin diğer günlerine göre daha mı yüksek?**

## Veri (donduruldu)

- **GPS:** Nevada Geodetic Laboratory (Blewitt vd. 2018), IGS20 çözümü, Avrasya sabit çerçevesi,
  günlük `tenv3` dosyaları. İstasyon seçimi 39,3-41,8 K, 25,5-31,5 D (75 istasyon,
  çoğu TUSAGA-Aktif'in NGL'de işlenmiş kopyası). Ekipman ve deprem adımları NGL `steps.txt`.
  TUSAGA-Aktif'in kendisi açık değildir; kullanılmadı.
- **Katalog:** USGS + EMSC + AFAD (ISC üzerinden) birleşik, `merge_sources` ile tekilleştirilmiş,
  2008-01-01 ile 2026-12-01 arası, M≥2,5 çekildi, derinlik ≤ 40 km, M≥3,0 olaylar üzerinde
  Gardner-Knopoff ayıklama (uyum kutusu 38,5-42,5 K, 24,0-32,5 D).
- **Hedef depremler:** 39,5-41,5 K, 25,5-31,0 D (önceki Marmara ön kaydıyla aynı geniş kutu),
  derinlik ≤ 40 km, **M≥4,0, bağımsız (artçı ve öncü değil)**.

## Dönemler (donduruldu)

- **Ayar/gözlem dönemi:** 2009-01-01 – 2016-12-31. Boru hattı burada hata ayıklanır; sonuç
  raporlanır ama aşağıdaki parametreler buna göre değiştirilmez.
- **Kilitli sınama dönemi:** 2017-01-01 – 2026-11-30. Bir kez hesaplanır.

## GPS ön işleme (donduruldu)

1. Yatay belirsizliği 5 mm'den büyük günler atılır.
2. **Nedensel yörünge modeli:** her istasyon için 30 günde bir (τ_k), yalnız [τ_k − 4 yıl, τ_k)
   verisiyle sabit + hız + yıllık + yarıyıllık + (τ_k'den önce bilinen) adımlar sağlam en küçük
   karelerle uydurulur; en az 1,5 yıl kapsam ve 200 gün gerekir. Model [τ_k, τ_k + 30 gün)
   günlerini tahmin eder; artık = gözlem − tahmin.
3. Herhangi bir adımdan (ekipman veya NGL deprem adımı) sonraki **90 gün** istasyon geçersizdir
   (adımın büyüklüğü henüz bilinemez).
4. **Ortak mod süzgeci:** her gün, o gün geçerli artığı olan tüm istasyonların ortanca artığı
   (D, K, Y ayrı) çıkarılır; o gün en az 4 istasyon yoksa gün geçersizdir.
5. **Geçici hız:** t günü için [t − 60, t − 1] günlerindeki artıkların doğu ve kuzey eğimi
   (mm/yıl, en az 30 gün). Böylece deprem günü ve sonrası hiçbir zaman kullanılmaz.

## Sinyaller (donduruldu)

**S1 – Yavaş kayma / geçici hareket indeksi.** İstasyon için hız büyüklüğü
v = √(v_D² + v_K²). Nedensel z-puanı: z(t) = (v(t) − ortanca) / (1,4826 · MAD), ortanca ve MAD
[t − 3 yıl, t − 61 gün] aralığındaki v değerlerinden (en az 180 değer). Konum x için
**G1(x, t) = x'e 75 km içindeki geçerli istasyonların z ortalaması** (en az 1 istasyon).

**S2 – Kayma açığı (kilitlenme) değişimi.** `tarihsel/data/marmara_kirilmalar/parcalar.csv`'deki
9 Marmara fay parçası için: parçaya dik ≤ 60 km, uçlardan ≤ 25 km taşan istasyonlar; fayın kuzey
ve güney yanı ayrı. Faya paralel geçici hız v_∥ = v_D·cos(α) + v_K·sin(α) (α parçanın doğrultusu).
Δ(t) = ort(v_∥, kuzey) − ort(v_∥, güney); her iki yanda en az 1 istasyon. Artıklar uzun dönem
hızdan arındırıldığı için Δ, fayın iki yanı arasındaki **göreli hızın olağan değerinden sapması**,
yani kayma açığı birikim hızındaki değişimdir. Yön önceden bilinmediği için iki yönlü:
**G2(parça, t) = |z(Δ)|**, z S1'deki gibi nedensel. Hedef: parçaya ≤ 30 km bağımsız M≥4.

(Uzun dönem kilitlenme oranı yalnız yer bilgisidir, zaman testi değildir; bu çalışmada sınanmaz.)

## Test (donduruldu)

Her hedef deprem i için G(x_i, t_i) (t_i deprem günü; veri t_i − 1'e kadar). Referans: aynı
konumun (S1) ya da aynı parçanın (S2) aynı dönemdeki tüm geçerli günleri. Sıra
u_i = P(G(gün) < G(t_i)), eşitlikte yarım. Şans hipotezinde u_i ≈ tekdüze.

- **Birincil istatistik:** k = u_i ≥ 0,90 olan deprem sayısı (en yüksek %10'luk günlerde olan
  deprem sayısı). Olasılık kazancı = (k / n) / 0,10.
- **Birincil p:** dairesel zaman kaydırması: bütün deprem günleri birlikte, sınama dönemi içinde
  rastgele bir miktar (≥ 60 gün) kaydırılır (2000 tekrar), aynı k hesaplanır; p = P(k_kaydırılmış
  ≥ k_gözlenen). Bu, sinyalin kendi içindeki zaman ilişkisini ve depremlerin dizilimini korur.
  Ek olarak tek yönlü binom p raporlanır.
- **İkincil (keşif, karar vermez):** ortalama u; Molchan eğrisi ve alan beceri puanı; deprem
  öncesi 30 günün en yüksek G'si; büyüklük M≥4,5 alt kümesi.
- **Duyarlılık kontrolü (yöntem çalışıyor mu):** M≥5,5 depremlerden *sonraki* 1-60 gün, 75 km
  içinde G1'in ortalama sırası. Bunun yüksek çıkması yöntemin gerçek deformasyonu gördüğünü
  gösterir; çıkmazsa negatif sonuç "sinyal yok" değil "yöntem kör" diye yorumlanır.

## Karar kuralı (donduruldu)

- S1 ve S2 için Bonferroni: her biri **α = 0,025**.
- Bir sinyal ancak sınama döneminde **kazanç > 1 ve kaydırma p < 0,025** ise "şanstan farklı"
  sayılır. Bu bile "tahmin yöntemi" demek değildir: sonraki adım aynı sinyalin ETAS'a bilgi
  katıp katmadığının ayrı ön kayıtla sınanmasıdır.
- Sınama döneminde geçerli GPS'i olan hedef deprem sayısı 10'dan azsa sonuç "yetersiz veri" olur.
- Güç notu: n ≈ 30 deprem için %10 taban oranında anlamlılık yaklaşık k ≥ 7, yani kazanç ≳ 2,3
  gerektirir. Daha küçük gerçek etkiler bu veriyle görülemez.

## Sapma 1 (4 Aralık 2026, kod yazılırken; hiçbir sonuç hesaplanmadan önce)

1. **Kaydırma testinde oran.** Deprem günleri kaydırılınca bazı depremlerin GPS'i geçersiz güne
   düşer, yani n değişir. Bu yüzden kaydırma testinde k yerine **k / n** (en yüksek %10'a düşen
   depremlerin oranı) karşılaştırılır. Gözlenen değer için ikisi aynı şeydir.
2. **Duyarlılık kontrolü değişti.** NGL `steps.txt` deprem adımlarını çok geniş bir uzaklıkta
   işaretliyor (ör. 2023 Kahramanmaraş için İstanbul istasyonları). Ön işlemenin 3. maddesi
   gereği bu istasyonlar depremden sonraki 90 gün geçersiz olduğundan "M≥5,5 sonrası 1-60 gün"
   kontrolü ölçülemez. Yerine **yapay sinyal enjeksiyonu** kullanılır: sınama dönemi dışındaki
   (2009-2016) rastgele 200 gün ve konumda, 75 km içindeki istasyonların ham konumlarına 30 gün
   boyunca doğrusal artan, toplam A mm'lik yatay kayma eklenir (A = 2, 4, 8 mm) ve tüm boru hattı
   yeniden çalıştırılır. Ölçü: sinyalin bittiği gün G1'in o konumun en yüksek %10'una düşme
   oranı. Bu, yöntemin hangi büyüklükteki yavaş kaymayı görebileceğini söyler.

## Sapma 2 (4 Aralık 2026; yalnız veri kapsamı görüldükten sonra, hiçbir GPS-deprem ilişkisi hesaplanmadan önce)

Sinyal hesaplandıktan sonra **yalnız kapsam** (yıl başına geçerli istasyon-yıl sayısı) incelendi:

| yıl | 2009 | 2010 | 2011 | 2012 | 2013 | 2014 | 2015 | 2016 | 2017-2021 | 2022 | 2023 | 2024 | 2025 | 2026 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| ham gözlem (istasyon-yıl) | 21 | 22 | 22 | 26 | 24 | 23 | 22 | 3 | 1-9 | 13 | 12 | 5 | 19 | 3 |
| geçerli S1 (istasyon-yıl) | 0 | 0 | 13 | 22 | 20 | 16 | 21 | 0 | 0 | 1 | 2 | 4 | 1 | 4 |

NGL'deki TUSAGA-Aktif kopyası 2009-2015 arasında yoğun, 2016-2021 arasında neredeyse boştur
(yalnız ISTA, TUBI gibi 1-2 istasyon; ortak mod süzgeci için gereken 4 istasyon yok). 2025'teki yeni
istasyonların geçmişi z-puanı için yetersizdir. Yani ön kayıttaki **2017-2026 sınaması fiilen
yapılamaz**; yine de ön kayıttaki gibi bir kez çalıştırılır ve "yetersiz veri" kuralıyla raporlanır.

Ek olarak, GPS-deprem ilişkisine hiç bakılmadığı için, veri olan dönem yeniden bölünür:

- **Ayar dönemi (yeni):** 2009-01-01 – 2011-12-31 (boru hattı kontrolü; parametreler değişmez).
- **Kilitli sınama (yeni, birincil):** 2012-01-01 – 2016-12-31. Bir kez hesaplanır. Karar kuralı aynı.
- Yapay sinyal enjeksiyonu depremleri kullanmadığı için 2009-2016'nın tamamında yapılır.

Tüm tanımlar (ön işleme, S1, S2, eşikler, α = 0,025) değişmez.
