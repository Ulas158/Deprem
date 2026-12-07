# Ön kayıt: Uydu radarı (InSAR) yer hareketi Marmara'da M≥4 depremlerin ZAMANI hakkında bilgi taşıyor mu?

*Yazılış: 4 Aralık 2026. Bu dosya, InSAR verisi indirilip işlenmeden ve deprem ilişkisine hiç
bakılmadan önce depoya işlenir. Tanımlar, eşikler ve karar kuralı sonradan değiştirilmez;
değişiklik gerekirse sonuna tarihli "sapma" olarak eklenir.*

## Neden

GPS çalışması (`docs/onkayit_gps_zaman.md`, `reports/gps_zaman.md`) 2012-2016'da şanstan farklı
bir zaman sinyali bulmadı ve açık GPS arşivinde Marmara için 2016 sonrası neredeyse veri yok.
Ulas başvuru yerine açık veriyle devam etmeyi seçti. Açık ve erişilebilir tek yoğun kaynak COMET
LiCSAR'ın Sentinel-1 girişim görüntüleri (interferogram): Marmara karalarını 2015-2025 arasında
6-12 günde bir ölçüyor. Soru GPS ile aynı: **M≥4 depremden hemen önceki günlerde depreme yakın
karaların olağan dışı hareketi, aynı yerin diğer günlerine göre daha mı yüksek?**

Bilinen sınırlar: InSAR denizi göremez (Marmara'daki ana fay denizin altında), yalnız uyduya
bakış yönündeki hareketi ölçer ve atmosfer gürültüsü GPS'ten büyüktür. Bu yüzden duyarlılık
ayrıca ölçülür.

## Veri (donduruldu)

- **InSAR:** COMET LiCSAR (Lazecký vd. 2020), `LiCSAR_products.public`, iki çerçeve:
  `036D_04976_131313` (batı ve orta Marmara, inen yörünge) ve `138D_04954_131111` (doğu Marmara,
  inen yörünge). Zaman aralığı ≤ 48 gün olan tüm `geo.unw.tif` girişim görüntüleri. Çerçevenin
  `geo.hgt.tif` yükseklik ve `geo.meancoh.12.tif` ortalama uyum (coherence) dosyaları.
- **Katalog ve hedef depremler:** GPS çalışmasıyla aynı (`data/gps_zaman/katalog.csv.gz`):
  39,5-41,5 K, 25,5-31,0 D, ≤ 40 km, bağımsız (Gardner-Knopoff) M≥4,0.

## İşleme (donduruldu)

1. Faz (radyan) → bakış yönü hareketi (mm): d = faz × 55,465763 / (4π).
2. Ortalama uyum ≥ 0,25 olmayan pikseller atılır (uyum dosyası 0-255 ölçekliyse 0-1'e çevrilir).
3. 0,02° (yaklaşık 2 km) bloklara indirgeme: blokta geçerli piksel oranı ≥ %30 ise ortanca.
4. Her görüntüden en küçük karelerle düzlem (a + b·boylam + c·enlem) ve yüksekliğe doğrusal terim
   çıkarılır (yörünge hatası ve tabakalı atmosfer). Blokların %30'undan azı geçerliyse ya da
   düzeltme sonrası sağlam standart sapma (1,4826·MAD) > 25 mm ise görüntü atılır.
5. **Nedensel hız:** [a, b] aralığı için v = Σ d·Δt / Σ Δt² (mm/yıl), yalnız iki tarihi de
   [a, b] içinde olan görüntülerle; en az 3 görüntü ve toplam Σ Δt ≥ 24 gün.
6. **Geçici hız:** v_tr(t) = v[t − 60, t − 1] − v[t − 1095, t − 61]; uzun pencerede en az 20 görüntü
   ve 365 günlük kapsam. Değerler 3 günde bir hesaplanır, aradaki günler bir önceki değeri taşır.
7. **z-puanı:** z(t) = (|v_tr(t)| − ortanca) / (1,4826·MAD), ortanca ve MAD [t − 1095, t − 61]
   aralığındaki 3 günlük |v_tr| değerlerinden (en az 60 değer).
8. **İndeks:** G(x, t) = x'e 30 km içindeki geçerli blokların z ortalaması (en az 5 blok). İki
   çerçevede de geçerliyse iki çerçevenin ortalaması.

## Dönemler (donduruldu)

- **Ayar dönemi:** 2017-01-01 – 2019-12-31 (boru hattı kontrolü ve yapay sinyal; parametreler
  değişmez).
- **Kilitli sınama:** 2020-01-01 – 2025-10-31. Bir kez hesaplanır.

## Test ve karar (donduruldu; GPS çalışmasıyla aynı)

- Her hedef deprem için G(x_i, t_i), aynı yerin aynı dönemdeki tüm geçerli günleri arasındaki
  sırası u_i. Birincil istatistik: u_i ≥ 0,90 olan depremlerin oranı k/n; olasılık kazancı
  (k/n)/0,10.
- p: tüm deprem günlerini birlikte dairesel kaydırma (≥ 60 gün, 2000 tekrar). Ek: binom p.
- **Karar:** tek birincil sinyal, **α = 0,05**. Kazanç > 1 ve kaydırma p < 0,05 ise "şanstan
  farklı". Geçerli InSAR'ı olan deprem sayısı 10'dan azsa "yetersiz veri".
- İkincil (karar vermez): ortalama sıra ve kaydırma p'si; son 30 günün en yüksek G'si; M≥4,5.
- **Duyarlılık:** ayar döneminde 200 rastgele yer ve günde, girişim görüntülerine 30 gün boyunca
  doğrusal artan, merkezde A mm (A = 5, 10, 20), 10 km genişlikli (Gauss σ) bakış yönü hareketi
  eklenir; sinyalin bittiği günün ertesi G'nin o yerin ayar dönemindeki en yüksek %10'una düşme
  oranı.

## Sapma 1 (6 Aralık 2026; veri indirilirken, hiçbir sonuç hesaplanmadan önce)

- **Açıklama:** İşleme 4. maddedeki "blokların %30'u" oranının paydası, çerçevenin denizi de
  içermesi nedeniyle, "girişim görüntülerinin en az %20'sinde değeri olan bloklar"dır.
- **Veri erişimi:** 2017-2023 görüntüleri yalnız CEDA arşivinde (dap.ceda.ac.uk). 6 Aralık 2026'da
  arşiv dosya isteklerine sunucu hatası (500) döndürüyor; indirme arşiv düzelince yapılacak.
