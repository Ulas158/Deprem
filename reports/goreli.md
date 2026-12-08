# Bölgenin kayıt eşiğine göre ayarlanan haftalık model (on birinci tur)

> Deneysel araştırma çıktısıdır, deprem tahmini değildir. Ön kayıt: `docs/onkayit_goreli.md`. Kod: `scripts/oncul.py` (panel11, sinav11).

## Kısa özet (sade dille)
- EMSC'de Japonya, Şili, Meksika ve Tayvan'ın kayıt eşiği (Mc) 4,2-4,7 çıktı: bu kataloglarda küçük depremlerin çoğu yok.
  Göreli mantıkta hedef M≥5,1-5,6'ya çıktı ve dört bölgede yalnız 67 ana şok kaldı.
- **K1 sağlanmadı:** göreli model 6, sabit harita 5 ana şok yakaladı (yalnız model 5 / yalnız sabit 4; p = 0,50).
- Mutlak eşikli sürüm (karar vermez): 988 ana şoktan model 68, sabit 62 (27 / 21; p = 0,24).
- Bütün turlarla birlikte bakınca: haftalık model yalnız küçük depremleri yoğun kaydedilen yerde (Kaliforniya)
  belirgin biçimde işe yaradı. Küçük deprem kaydı seyrek olan yerlerde sabit haritadan ayırt edilemiyor.
  Türkiye'de 2010 sonrası AFAD kaydı yoğun olduğu için canlı kayıt bu açıdan anlamlı bir sınav.

| bölge | göreli: ana şok / model / sabit | mutlak (M≥4): ana şok / model / sabit |
|:--|:--|:--|
| Japonya (Mc 4,6) | 9 / 0 / 0 | 232 / 21 / 19 |
| Şili (Mc 4,6) | 5 / 1 / 0 | 131 / 7 / 6 |
| Meksika (Mc 4,2) | 46 / 5 / 3 | 564 / 37 / 33 |
| Tayvan (Mc 4,7) | 7 / 0 / 2 | 61 / 3 / 4 |
