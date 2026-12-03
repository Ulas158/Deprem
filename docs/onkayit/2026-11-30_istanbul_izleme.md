# Ön kayıt: İstanbul fay parçalarında küçük deprem izleme ve kör test

*Yazılış: 30 Kasım 2026, test dönemine ait hiçbir gösterge hesaplanmadan önce. Bu dosya depoya
sonuçlardan önce işlenir; sonradan değiştirilirse değişiklik ve nedeni sonuç raporunda açıkça yazılır.*

## Soru

İstanbul önündeki fay parçalarında, küçük depremlerden çıkarılan üç gösterge (deprem hızı,
b-değeri, tekrarlayan depremler) büyük bir depremden önceki günlerde/haftalarda, rastgele bir
zamana göre daha sık "alarm" durumunda mıydı?

Dürüstlük notu: 2019 Silivri (M5,8) ve 2025 Silivri (M6,2) depremlerinin tarihlerini biliyoruz.
"Kör" olan şudur: eşikler yalnız 2009–2018 verisiyle seçilir; kurallar test dönemine
(2019–2026) bakılmadan bu dosyada sabitlenir.

## Veri

- **Katalog:** EMSC FDSN olay servisi (tüm katkı verenler, tercih edilen çözüm, KOERI ve AFAD dahil),
  2008-01-01 – 2026-11-30. Yalnız `earthquake` türü. Büyüklük EMSC'nin verdiği tercih edilen değer.
- **Dalga biçimi:** KOERI EIDA FDSN (KO ağı), düşey bileşen (HHZ, yoksa BHZ), 100 Hz.
- **Bölge A (ana, Orta Marmara: Silivri–Kumburgaz–Orta Çukur):** enlem 40,70–41,05; boylam 27,75–28,80.
- **Bölge B (karşılaştırma, Adalar–Çınarcık):** enlem 40,55–40,95; boylam 28,80–29,40.

## Hedef depremler (test dönemi 2019-01-01 – 2026-11-30)

- **Ana hedef:** Bölge A'da M≥5,0, ve kendisinden önceki 30 gün içinde 30 km'de daha büyük bir deprem
  yok (artçı değil). Beklenen: 2019-09-26 (M5,8) ve 2025-04-23 (M6,2). Kataloğun gösterdiği başka
  M≥5,0 varsa o da sayılır.
- **İkincil hedef:** aynı koşullarla M≥4,0 (daha fazla örnek, daha zayıf sınama).
- Bir hedef, o gün (UTC, hedeften önceki son tam güne kadar olan veriyle) alarm açıksa "yakalandı" sayılır.

## Göstergeler (her gün t için yalnız t'den önceki veriyle)

Tamamlanma büyüklüğü **Mc**, 2009–2018 Bölge A verisinden en büyük eğrilik + 0,2 ile seçilir ve
bütün dönemde sabit tutulur. Artçı ayıklama: Gardner–Knopoff (1974) pencereleri; daha büyük bir
önceki depremin penceresine düşen olaylar sayılmaz (I1 ve I2 için).

- **I1 – Deprem hızı:** son 30 gündeki ayıklanmış M≥Mc olay sayısı / önceki 3 yılın 30 günlük ortalaması.
- **I2 – b-değeri düşüşü:** son 100 ayıklanmış M≥Mc olayın b-değeri (Aki–Utsu, en çok olabilirlik)
  eksi önceki 5 yılın b-değeri. Negatif yönde büyük değer alarm.
- **I3 – Tekrarlayan depremler:** son 90 gündeki tekrarlayan deprem sayısı / önceki 5 yılın 90 günlük ortalaması.
  Tekrarlayan deprem tanımı: M≥1,8 iki olay, katalog konumları ≤5 km, |ΔM| ≤ 0,5, 2–8 Hz süzülmüş
  düşey kayıtta P varışından −1 s ile +9 s arasındaki pencerede çapraz korelasyon ≥ 0,90 en az iki
  istasyonda (yalnız bir istasyon varsa ≥ 0,95). Aileler bu çiftlerin bağlantılı bileşenleridir;
  bir ailenin ilk olayı hariç her üyesi bir "tekrar" sayılır.

## Alarm kuralı

- Her gösterge için eşik, 2009–2018 eğitim günlerinin **%5'inde** alarm verecek şekilde seçilir
  (I1, I3 için üst %5; I2 için alt %5). Gösterge hesaplanamıyorsa (yetersiz veri) alarm kapalıdır.
- **Birleşik alarm:** üç göstergeden herhangi biri alarmda.

## Başarı ölçütü

- Test döneminde: yakalanan hedef oranı (h) ve zamanın alarmda geçen oranı (τ).
- **Olasılık kazancı** = h / τ. Tesadüf olasılığı (p) = binom(hedef sayısı, τ) ile en az h kadar yakalama.
- **"Umut verici" sayılması için:** ana hedeflerde kazanç ≥ 2 ve p < 0,05. Yalnız iki ana hedef
  olduğundan bu ancak ikisi de yakalanır ve τ < 0,22 ise mümkündür.
- Bölge B'de aynı kural yanlış alarm oranını göstermek için çalıştırılır (orada test döneminde M≥5 beklenmez).
- Sonuç ne olursa olsun yayımlanır. Olumsuz sonuç, bu göstergelerin katalog düzeyinde işe yaramadığı
  anlamına gelir; olumlu sonuç bile iki depremle kanıt sayılmaz, yalnız ileriye dönük canlı teste
  geçmeyi haklı kılar.

## Sınırlar (önceden bilinen)

- Katalog 2008–2015 arası Mc≈2 civarında; ağ zamanla sıklaştı. I1 ve I3 oranları kendi geçmişlerine
  göre hesaplandığı için bu kısmen dengelenir.
- Sürekli kayıtlarda yapay zekâ ile yeni deprem bulma bu ilk turda tüm 18 yıl için yapılmaz
  (yaklaşık 20 TB indirme). İlk tur katalogdaki olayların dalga biçimlerini kullanır; yapay zekâ
  tespiti ikinci turda seçili dönemlere uygulanır ve o tur ayrı bir ön kayıt alır.

## Değişiklik 1 (30 Kasım 2026, herhangi bir gösterge hesaplanmadan önce)

- **Katalog EMSC yerine ISC FDSN olay servisi (tüm ajanslar, ISC'nin tercih ettiği çözüm).** Neden:
  EMSC kataloğu bu bölgede 2013–2024 arasında yılda yalnız 40–220 olay veriyor, ISC aynı dönemde
  1,5–3 kat fazla (çoğu KOERI çözümü) ve 2008–2026'yı kesintisiz kapsıyor. AFAD'ın kendi servisi bu
  ortamdan boş yanıt döndürüyor; KOERI'nin web kataloğuna erişim yok. Karar yalnız yıllık olay
  sayılarına bakılarak verildi; hiçbir gösterge veya hedef öncesi pencere incelenmedi.
- **Yinelenen kayıtlar:** origin zamanları 20 s içinde ve 30 km içinde olan iki kayıt aynı deprem sayılır
  (KOERI çözümü tercih edilir). Tekrarlayan deprem çiftlerinde zaman farkı en az 1 saat olmalı.
- Bilinen bir sınır: 2012 öncesi büyüklükler sonraki yıllara göre sistematik olarak yüksek
  (farklı büyüklük türleri). I1 ve I3 oranları kendi geçmişine göre olduğu için bu kısmen dengelenir;
  I2 için 2012 civarı eğitimde yapay bir b-değeri sıçraması görülebilir. Kural değiştirilmedi.
