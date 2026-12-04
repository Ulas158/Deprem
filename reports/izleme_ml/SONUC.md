# İkinci tur: yapay zekâ ile çok küçük deprem tespiti, Silivri kör testi sonucu

*1 Aralık 2026. Kurallar: [`docs/onkayit/2026-11-30_istanbul_izleme_ml.md`](../../docs/onkayit/2026-11-30_istanbul_izleme_ml.md)
(kayıtlar işlenmeden önce depoya işlendi). Kod: `src/deprem/izleme_ml.py`, `scripts/istanbul_izleme_ml.py`.*

## Kısa sonuç

**Ön kayıtlı test başarısız.** Yapay zekâ kataloğu, resmi katalogdan yaklaşık 5–10 kat fazla deprem buldu.
Buna rağmen ne 2019 Silivri (M5,7) ne de 2025 Silivri (M6,2) depreminden önce hiçbir gösterge alarm vermedi.
Her iki depremden önceki son 30 gün de olağan, hatta sakin geçti.

## Ne yapıldı

- KOERI'nin SLVT, CTKS ve BGKT istasyonlarının sürekli kayıtları (100 Hz) her iki deprem öncesi birer yıl için
  indirildi: 3 istasyon × 732 gün, eksik gün yok.
- PhaseNet varış seçicisiyle varışlar bulundu, depremler ilişkilendirildi ve yerleri belirlendi.
  Büyüklük, katalogla eşleşen olaylardan ayarlandı (2025 penceresinde 291, 2019 penceresinde 153 eşleşme).
- Ön kayıttaki üç gösterge her gün yalnız geçmiş veriyle hesaplandı: J1 deprem hızı, J2 tekrarlayan deprem, J3 b-değeri.

## Sayılar

| | 2025 penceresi | 2019 penceresi |
|---|---|---|
| Yapay zekâ kataloğu, tüm bölge | 4.926 olay | 4.135 olay |
| Episantra 25 km içinde | 482 olay | 463 olay |
| Aynı alanda resmi katalog (ISC) | 50 olay | 107 olay |
| Tamamlanma büyüklüğü (Mc) | 1,8 | 1,9 |
| M<1 olay | 24 | 64 |
| Tekrarlayan deprem | 0 | 0 |
| Isınma sonrası alarmlı gün oranı | %0,4 | %1,6 |

## Hedefler

| Deprem | Alarm | J1 (30 günde olay) | Son 30 günde J1'in en yüksek yüzdeliği | J3 en düşük yüzdelik |
|---|---|---|---|---|
| 2025-04-23 M6,2 | Yok | 6 (pencere ortancası 8) | %29 | %81 |
| 2019-09-26 M5,7 | Yok | 2 (pencere ortancası 6) | %11 | %59 |
| 2019-09-24 M4,7 (ikincil) | Yok | 2 | %11 | %59 |

Ana hedeflerde yakalanan 0/2, kazanç 0, p = 1,0. Ön kayıt tanımına göre **başarısız**.

## Dürüst sınırlar

- **Hassasiyet beklenenden az arttı.** Mc yaklaşık 1,8–1,9 oldu, ilk turda 2,8 idi. Yani yaklaşık bir büyüklük
  birimi kazanıldı, ama hedeflenen "M1'in altı" yalnız 3 istasyonla tam olarak sağlanamadı.
- **Tekrarlayan deprem bulunamadı.** 25 km içindeki yaklaşık 6.000 yakın olay çiftinde en yüksek benzerlik
  0,8 civarında kaldı, eşik 0,90. Küçük depremlerin kayıtları gürültülü olduğu için benzerlik düşüyor.
  Bu yüzden J2 bu testte bilgi taşımadı. Bunun gerçek bir yokluk mu yoksa yöntemin sınırı mı olduğunu ayıramıyoruz.
- İki deprem, bir yöntemin işe yaramadığını kesin göstermez. Gösterdiği şey şu: bu iki depremden önce,
  bu istasyonlarla görülebilen bir deprem artışı, b-değeri düşüşü ya da tekrarlayan deprem dizisi olmadı.

## Ne anlama geliyor

İki tur birlikte aynı şeyi söylüyor: Silivri'deki iki depremden önce, kara istasyonlarıyla görülebilen küçük
deprem öncüsü yoktu. Bundan sonraki gerçekçi yollar:
1. Daha yakın ve daha çok istasyon (deniz tabanı istasyonları, KOERI'nin kapalı ağları) ile şablon eşleme.
   Bu, açık veride olmayan verilere erişim gerektiriyor.
2. Kısa vadeli zamanlama yerine olasılıksal tahmin (ETAS + uzun dönem olasılık). Bu, "ne zaman" sorusuna
   "kesin tarih" değil "yıllık olasılık" olarak cevap verir ve bugünkü bilimin verebildiği cevap budur.
