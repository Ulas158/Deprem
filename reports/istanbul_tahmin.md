# Marmara (Kuzey Anadolu Fayı) fizik + yapay zekâ tahmini: İstanbul

Tarih: 30.11.2026. Tüm sayılar `reports/tables/tahmin_yapay_zeka.json` (kabul: 1900 sonrası sahte M6,8+ yok)
ve `tahmin_yapay_zeka_esik1.json` (duyarlılık: en çok 1 sahte) dosyalarından. Fay geometrisi: Elmacı vd. 2026,
MTA Özel Yayın Serisi-60 (yalnız türetilmiş geometri depoda).

## Kısaca

- Model İstanbul önündeki kesimleri (Orta Marmara, Kumburgaz, Adalar, Çınarcık) **tek tek** düşük-orta, birlikte
  orta olasılıkta görüyor: bu dört kesimden en az birini kıran M6,8+ için **30 yılda ortanca %38 (%19-%59)**.
  Aynı sayı salt tarihsel sıklıktan (Poisson, 1500-1895) %57. Model Poisson'dan biraz düşük, ama aralık onu da kapsıyor.
- Gerçek sınavda (1900-2026) model Poisson'u ancak **çok az** geçiyor (30 yılda Brier becerisi %5; 1 yılda sıfır).
  Bu, "tahmin edebiliyoruz" demek için yeterli değil. Sonuç bir **durum değerlendirmesi**, zaman kestirimi değil.
- Kırılırsa beklenen büyüklük: **Mw ortanca 7,3 (%10-%90: 6,9-7,6)**, kırılma boyu **ortanca ~140 km** (64 km ile
  çok kesimli birkaç yüz km arası). Mw ≥ 7,2 olasılığı %66, Mw ≥ 7,5 olasılığı %25 (sentetik katalog).

## Kesim doluluğu (bugün, 2026,91)

Doluluk = gerilme / kırılma eşiği. 1 = kırılma eşiği; 0 civarı = eşiğin altında; eksi = son depremden sonra gerilme
hâlâ aşırı düşmüş durumda. "En dolu %10" kesimin en yüklü hücrelerini gösterir (kırılma oradan başlar).

| Kesim | Ortanca doluluk (4 koşu) | Duyarlılık (16 koşu) |
|---|---|---|
| Orta Marmara | 0,24 | 0,35 |
| Kumburgaz | 0,01 | 0,26 |
| Adalar | -0,17 | 0,08 |
| Çınarcık | -0,05 | 0,19 |

Kumburgaz ve Orta Marmara 2019 ve 2025 Silivri depremlerinden sonra da en yüklü İstanbul kesimleri olarak kalıyor
(2025,0'da en dolu %10'luk kısım Orta Marmara 0,72, Kumburgaz 0,66, Adalar 0,75). Ama bu depremler M6,8 hedefinin
altında olduğundan model onları "hedef olay" olarak sınayamaz.

## Olasılıklar (M6,8+ o kesimi kırar; ortanca ve %10-%90)

| Kesim | 1 yıl | 5 yıl | 10 yıl | 30 yıl | Poisson 30 yıl |
|---|---|---|---|---|---|
| Orta Marmara | %0,2 (0,1-0,4) | %0,8 (0,3-2,2) | %2 (0,7-6) | %9 (3-22) | %20 |
| Kumburgaz | %0,4 (0,1-0,8) | %2 (0,6-4) | %4 (1,5-7) | %11 (3,5-31) | %7 |
| Adalar | %0,2 (0,1-0,4) | %1 (0,8-1,6) | %2 (1,6-4) | %8 (5,5-13) | %20 |
| Çınarcık | %0,3 (0,2-0,5) | %1,3 (0,7-3) | %3 (1,5-5,5) | %8 (6-21) | %26 |
| **Dördünden en az biri** | **%1,1 (0,5-2)** | **%6 (2,6-9)** | **%12 (6-19)** | **%38 (19-59)** | %57 |

"Dördünden en az biri" koşu başına kesimler bağımsız sayılarak birleştirildi; kesimler çoğu zaman birlikte kırıldığı
için bu biraz yukarı yönlü bir üst sınırdır. Aralık koşular (ayar ve tohum) arası dağılımdır; 4 koşu az, aralık
gerçek belirsizliği eksik gösterir.

Kumburgaz modelde Poisson'dan yüksek, Adalar ve Çınarcık düşük çıkıyor: Kumburgaz 1766'dan beri kırılmadı,
Çınarcık ve Adalar 1999 İzmit depreminin ucundan gerilme boşalttı.

## Nasıl yapıldı

1. 2 km fay ağı, hız-durum sürtünmeli fizik model. Kırılma düğmeleri (eta_dyn, zayif, sigma_h, kalan) 1500-1895
   kataloğundaki kesim başına M6,8+ sayıları, Mw ve kırılma boyuyla istatistik olarak ayarlandı; en iyi 5 ayar.
   2018-2026 verisi hiçbir ayara ve eğitime girmedi.
2. Her ayarla 6000 yıllık sentetik katalog; yapay zekâ (gradyan artırmalı ağaç, izotonik kalibrasyon) yalnız bu
   sentetik dünyada "doluluktan sonraki büyük depreme kalan süre"yi öğrendi. Sentetik sınavda Poisson'a göre
   Brier becerisi 1/5/10/30 yıl için %1/%5/%9/%19.
3. Gerçek tarih 1500-2026 zorlanarak 142 koşu (5 ayar x ~29 tohum). 1900'den bu yana gerçekte olmamış büyük deprem
   üreten koşular atıldı (gözlemle koşullama). 142 koşudan yalnız **4** geçti (o16 x2, o2, o7). Duyarlılık için
   en çok 1 sahte deprem olan 16 koşu da kullanıldı; sonuçlar aynı yönde.
4. Model bu koşulların 2026,91 durumuna uygulandı.

## Gerçek sınav (1900-2026)

| Ufuk | Brier becerisi (Poisson'a göre) | Olay öncesi ort. olasılık / olaysız |
|---|---|---|
| 1 yıl | %0 | %0,3 / %0,2 |
| 5 yıl | %0,2 | %1,8 / %1,2 |
| 10 yıl | %0,4 | %3,9 / %2,4 |
| 30 yıl | %4,8 | %12,7 / %7,0 |

Model, deprem olacak kesimlere olmayacaklardan daha yüksek olasılık veriyor (30 yılda yaklaşık 2 kat). 1999,0'da
en yüksek 30 yıl olasılığı İzmit'teydi (%20), ardından Düzce (%19), ki ikisi de o yıl kırıldı. Ama yalnız 3 gerçek
olay var ve ret adımı aynı 1900-2026 dönemine bakıyor, yani bu sınav tam bağımsız değil. Beceri istatistik olarak
anlamlı sayılamaz.

## Dürüst sınırlar

- **Zamanlama tutmuyor.** Hiçbir ayar 1509-1894 depremlerini doğru tarihte kendiliğinden üretmedi; isabetler
  tohuma göre rastgele. Model "ne zaman"ı değil, "kesim ne kadar yüklü"yü söylüyor.
- **Çözünürlüğe bağlı.** Tek ağda (~100 bin hücre) aynı literatür ayarı 1980-2026'da 5 sahte M6,8+ üretti (1999'dan
  önce 1994'te İzmit'i kırmak dahil). Tahmin 2 km ağa dayanıyor; ince ağ sonucu farklı olabilir.
- **Az olay.** Eğitimde 7, gerçek sınavda 3 büyük deprem var.
- **Ret çok sert.** 142 koşudan 4'ü kaldı; model büyük çoğunlukla gerçekte olmamış depremler üretiyor, yani
  kendi başına fazla "deprem üretken".
- **Zorlanan depremler modelde gerçekten küçük kalıyor** (Mw farkı), bu da sonraki doluluğu etkiliyor.
- **Silivri 2019 (Mw 5,8) ve 2025 (Mw 6,2)** hedef büyüklüğün altında; yalnız Kumburgaz-Orta Marmara durumu gösterilebilir.
- Bu bir araştırma modelidir; resmi tehlike değerlendirmesinin (AFAD, KOERI) yerini tutmaz.
