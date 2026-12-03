# Eski Marmara depremleri fayın hangi kesimlerini kırdı? (literatür derlemesi)

> Bu bir literatür derlemesidir, yeni ölçüm değildir. Senaryo ağırlıkları kanıtların birbirine
> uyumuna göre verilmiş **önsel (uzman yargısı) olasılıklardır**; hiçbiri doğrulanmış kabul edilmemelidir.
> Veri: `tarihsel/data/marmara_kirilmalar/` · Okuyucu: `src/deprem/marmara_kirilmalar.py`

## Kısa özet (sade dille)

- **Kesin bilinen tek kırıklar 1912 ve 1999.** 1912 Mürefte depremi Saros-Ganos-Tekirdağ arasını
  (~110-160 km) kırdı; doğuda nerede durduğu hâlâ tartışmalı. 1999 İzmit'in kırığı ölçüldü.
- **1509, 1766 Ağustos ve 1719 için "orta" düzeyde kanıt var.** Deniz tabanı karotları ve kara hendekleri
  büyük ölçüde aynı kesimleri gösteriyor ama uzunluk 2 kat kadar değişebiliyor.
- **1343, 1659, 1754, 1766 Mayıs ve 1894 için kanıt zayıf.** Aynı deprem için 3-4 farklı kesim önerilmiş.
- **En önemli bulgu:** En yeni çalışma (Çağatay ve ark. 2025) İstanbul açığındaki Orta Yükselim'in
  (Kumburgaz) 1509, 1766 ve 1894'te kırılmış olabileceğini söylüyor. Eski görüşte bu kesim 1766'dan beri
  kırılmamış "sismik boşluk" sayılıyordu. Hangisinin doğru olduğu modelin İstanbul açığı sonucunu doğrudan
  etkiler; bu yüzden ikisi de senaryo olarak dosyada.

## Fay kesimleri (batıdan doğuya, koordinatlar yaklaşık ±5 km)

| kod | kesim | ~uzunluk |
|:--|:--|--:|
| SAR | Saros Körfezi | 54 km |
| GAN | Ganos (karada) | 48 km |
| TEK | Tekirdağ Havzası | 38 km |
| BYK | Batı Yükselimi + Orta Havza | 34 km |
| OYK | Orta Yükselim / Kumburgaz (İstanbul açığı) | 46 km |
| ADA | Adalar fayı / Çınarcık kuzey kenarı | 45 km |
| CGN | Çınarcık güney kenarı (normal bileşenli) | 34 km |
| IZM | İzmit Körfezi | 59 km |
| IZD | İzmit doğusu (karada) | 63 km |

## Deprem başına özet

| deprem | M | en olası kesimler | uzunluk | kanıt | ana kaynaklar |
|:--|:--|:--|:--|:--|:--|
| 1343-44 | ~7,0 | Ganos+Tekirdağ **veya** Adalar (belki iki ayrı deprem) | 30-160 km | zayıf | Aksoy 2023, Drab 2015, Çağatay 2025 |
| 1509 | 7,2±0,3 | İzmit Körfezi+Adalar+Orta Yükselim (%45) / Adalar+Orta Yükselim (%35) / yalnız Adalar (%20) | 40-160 km | orta | Çağatay 2025, Drab 2015, Klinger 2003, Ambraseys ve Jackson 2000 |
| 1659 | ~7,2 | Saros (± Ganos) | 30-100 km | zayıf | Ambraseys ve Jackson 2000, Aksoy 2023 |
| 1719 | ~7,4 | İzmit Körfezi + karada doğusu | 50-180 km | orta | Pondard 2007, Klinger 2003 |
| 1754 | ~6,8 | İzmit Körfezi **veya** Çınarcık güney kenarı | 30-60 km | zayıf | Drab 2015, Pondard 2007 |
| 1766 Mayıs | ~7,1 | Orta Yükselim+Orta Havza (± Tekirdağ) | 60-130 km | zayıf | Pondard 2007, Drab 2015, Çağatay 2025 |
| 1766 Ağustos | ~7,4 | Ganos+Tekirdağ (± Orta Havza) | 45-140 km | orta | Pondard 2007, Aksoy 2023, Çağatay 2025 |
| 1894 | ~7,0-7,3 | Adalar (%40), Adalar+Orta Yükselim, Çınarcık güney kenarı, İzmit Körfezi (%20'şer) | 30-100 km | zayıf-orta | Drab 2015, Çağatay 2025, Pondard 2007 |
| 1912 | 7,3-7,4 | Saros+Ganos+Tekirdağ (± Orta Havza) | 110-160 km | güçlü (karada), orta (doğu ucu) | Aksoy 2023, Armijo 2005, Çağatay 2025 |
| 1999 | 7,4 | İzmit Körfezi + karada doğusu | 110-150 km | güçlü | aletsel |

Tüm senaryolar, ağırlıklar ve gerekçeler: `tarihsel/data/marmara_kirilmalar/kirilma_senaryolari.csv`.

## Kaynaklar arasındaki önemli çelişkiler

1. **Orta Yükselim (Kumburgaz) sessiz mi?** Ambraseys ve Jackson (2000) kuzey-orta Marmara'da 1500-2000
   arasında Ms > 6,6 deprem kanıtı bulmuyor. Çağatay ve ark. (2025) karotlarda 1509, 1766 ve 1894 izleri
   görüyor ve bu kesimi "en riskli" sayıyor. Karotlardaki kayma katmanı başka bir kesimdeki depremin sarsıntısıyla
   da oluşabildiği için, iz bulunması o kesimin kırıldığını tek başına kanıtlamaz.
2. **1912 doğuya ne kadar uzandı?** Armijo (2005) ve Aksoy (2010, 2023): Orta Havza'ya kadar (140-160 km).
   Çağatay (2025): Orta Havza karotlarında 1912 yok, kırık daha batıda durmuş.
3. **1894 nerede?** Dört farklı kesim önerilmiş (Adalar, Çınarcık güney kenarı, İzmit Körfezi, Orta Yükselim).
4. **1509 uzunluğu:** ≤70 km (Ambraseys ve Jackson 2000) ile ≥100 km (çok kesimli, Çağatay 2025) arasında.

## Sınırlamalar

- Makalelerin büyük kısmı tam metin olarak okundu, ancak bazılarının ikinci yarısı yalnız özet olarak
  okunabildi. "Doğrudan okunmadı" diye işaretli kaynaklar (`kaynaklar.csv`) başka makalelerin içinden alıntıdır.
- Meghraoui ve ark. (2012) Güzelköy hendeği makalesine erişilemedi (site engeli); sonuçları yalnız
  Aksoy ve ark. (2023) üzerinden alındı.
- Kesim koordinatları modele eşleme içindir, ±5 km yaklaşıktır; kesin fay izi için MTA Diri Fay Haritası kullanılmalıdır.
- Ağırlıklar benim (Claude'un) literatür okumamdan çıkan önsellerdir. Modelde duyarlılık testi yapılmalı:
  özellikle "Orta Yükselim 1766'dan beri kırılmadı" ile "1894'te de kırıldı" senaryoları ayrı ayrı denenmeli.

## Modele nasıl girer?

`ornekle(load_senaryolar(), rng)` her deprem için ağırlıklara göre bir senaryo seçer, uzunluğu aralıktan,
büyüklüğü belirsizliğinden çeker. Fay hafızası modelinde (PR #26) tarihsel depremlerin "yeri ve boyu her
örnekte yeniden çekilir" adımında, şu anki 30 km konum hatalı rastgele yerleştirme yerine bu senaryolar
kullanılabilir. Bu bağlantı bu PR'da yapılmadı; ayrı bir adım olarak, ön kayıtla yapılmalı.
