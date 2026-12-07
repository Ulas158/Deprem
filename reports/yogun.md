# Yoğun kayıtlı ağlarda haftalık model (on ikinci tur)

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Ön kayıt: `docs/onkayit_yogun.md`. Kod: `scripts/oncul.py` (sinav12).

## Kısa özet (sade dille)
- Kuzeybatı Pasifik ve Porto Riko'da (USGS, yoğun yerel ağlar) 2010-2025'te faya 10 km içinde yalnız 25 ana şok M≥4 var.
  Ön kayıt gereği (30'dan az) sonuç **"yetersiz veri"**: model 2, sabit harita 2.
- Yeni Zelanda (GeoNet) servisine bu çalışma ortamından erişilemedi.

## Bütün turların özeti (3-12)
| tur | fikir | kilitli sınav sonucu |
|:--|:--|:--|
| 3 | aylık, 8 farklı model | geçmedi (Ege, Doğu Anadolu, KAF orta) |
| 4 | GPS gerilme | geçmedi; GPS katkısı sıfır |
| 5 | haftalık öncü örüntüsü | Orta Anadolu 8'e 3, eşiğin altında (p = 0,03) |
| 6 | Yunanistan, İtalya | aynı yönde, eşiğin altında (p = 0,04) |
| 7 | Kaliforniya | **geçti** (56'ya 34, p = 0,0000015) |
| 8 | uyarısız "yalnız" depremler | yetersiz sınav, tutmadı |
| 10 | dört ülkeyle eğitim | geçmedi (İran, Kafkasya, Balkanlar) |
| 11 | göreli büyüklük | geçmedi (Japonya, Şili, Meksika, Tayvan; küçük deprem kaydı seyrek) |
| 12 | yoğun ağlar | yetersiz veri |

Ortak sonuç: haftalık model, küçük depremlerin yoğun kaydedildiği ve etkinliğin sürdüğü yerlerde ana şokların bir kısmını
sabit haritadan daha iyi yakalıyor; bu yalnız Kaliforniya'da kesin biçimde görüldü. Sessiz bölgede başlayan depremler ve
seyrek kayıtlı bölgeler için bir kazanç gösterilemedi. Geçmiş veride erişilebilen temiz sınav alanı kalmadı; sıradaki
kanıt Türkiye haftalık canlı kaydından (`forecasts/haftalik/`) gelecek.
