# İstanbul fay parçalarında küçük deprem izleme: kör test sonucu

*30 Kasım 2026. Kurallar: [`docs/onkayit/2026-11-30_istanbul_izleme.md`](../../docs/onkayit/2026-11-30_istanbul_izleme.md)
(sonuçlardan önce depoya işlendi). Kod: `src/deprem/izleme.py`, `scripts/istanbul_izleme.py`.*

## Kısa sonuç

**Ön kayıtlı test başarısız.** Üç gösterge 2019 Silivri (M5,7), 2025 Silivri (M6,2) ve 2025-10-02 (M5,1)
depremlerinin hiçbirinden önce anlamlı bir uyarı vermedi. 2025 Silivri depreminden önceki aylarda
bölge olağandan sakindi: son 6 ayda hiç tekrarlayan deprem, son 2 ayda hiç M≥2,8 deprem yoktu.

## Ne yapıldı

- ISC kataloğundan Orta Marmara (Silivri–Kumburgaz) ve Adalar–Çınarcık kutularında 2008–2026 arası
  7.352 deprem; bunların M≥1,8 olan 4.716'sı için KOERI'nin 7 açık istasyonundan dalga biçimi indirildi
  (2009 sonrası olayların %96–100'ünde veri var; 2008 arşivde yok).
- Dalga biçimi benzerliğiyle Orta Marmara'da 107, Adalar–Çınarcık'ta 52 tekrarlayan deprem ailesi bulundu.
- Her gün için yalnız geçmiş veriyle üç gösterge hesaplandı; eşikler 2009–2018'den seçildi, 2019–2026'da sınandı.

![göstergeler](gostergeler_A.png)

## Sonuçlar (Orta Marmara, test 2019–2026)

| Gösterge | Zamanın alarmda geçen oranı | Yakalanan M≥5 (3 hedeften) | Kazanç | Değerlendirme |
|---|---|---|---|---|
| I1 deprem hızı | %2,5 | 0 | 0 | Başarısız |
| I2 b-değeri düşüşü | %98,7 | 3 | 1,01 | Bilgisiz (aşağıya bakınız) |
| I3 tekrarlayan deprem | %3,2 | 0 | 0 | Başarısız |
| Birleşik (herhangi biri) | %98,7 | 3 | 1,01 | Başarısız (p = 0,96) |

M≥4 (6 hedef) için de aynı tablo: I1 ve I3 hiçbirini yakalamadı.

**b-değeri neden bilgisiz:** Katalogdaki büyüklükler 2012 öncesinde sistematik olarak yüksek (farklı
büyüklük türleri), bu yüzden tamamlanma büyüklüğü 2,8 çıktı ve eğitim döneminde b-değeri neredeyse hiç
hesaplanamadı. Seçilen eşik test döneminde her gün aşıldı. Bu, ön kayıtta önceden yazdığımız bir veri sorunu.
Kural sonradan değiştirilmedi.

**Karşılaştırma bölgesi (Adalar–Çınarcık):** M≥5 yok. M≥4 iki olaydan birinde I1 alarmdaydı
(2019-10-10, büyük olasılıkla 2019 Silivri dizisinin etkisi); iki olayla anlamlı değil.

## Ön kayıt dışı, yalnız betimsel bakış

- 2025 Silivri episantrının 25 km çevresinde son 90 günde M≥2 olay sayısı 4; 2014'ten beri 90 günlük
  pencerelerin ortancası 7. Yani belirgin bir hareketlenme yok, hafif bir sakinlik var. 2019 öncesi ise
  13 (ortanca 9), yine olağan aralıkta. Tek başına hiçbir şey göstermiyor.
- 2020–2024 arasında katalogda çok az küçük deprem var (yılda 2–3 tekrarlayan deprem). Göstergeleri
  çalıştıracak kadar veri yok. **Asıl darboğaz katalog hassasiyeti.**

## Ne anlama geliyor

- Bu sonuç "fay sinyal vermiyor" demek değil. Var olan katalogla **görülebilecek** bir öncü olmadığını gösteriyor.
  Literatürde öncü süreçler hep M<2 düzeyindeki, ancak yapay zekâ veya şablon eşleme ile bulunan
  depremlerde görüldü (Tohoku, Iquique, Kahramanmaraş).
- Bir sonraki mantıklı adım (ikinci tur): sürekli kayıtlarda yapay zekâ ile M1'in altına inen bir katalog
  çıkarmak ve aynı testi tekrarlamak. Bu, yaklaşık 3 istasyon × birkaç yıl sürekli veri indirmeyi
  (yüzlerce GB, günler süren işlem) gerektiriyor ve ayrı bir ön kayıtla yapılmalı.
