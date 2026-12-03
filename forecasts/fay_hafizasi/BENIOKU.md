# Fay hafızası + Marmara yıllık modeli: canlı (ileriye dönük) tahmin kaydı

Ön kayıt: [`docs/onkayit/2026-12-01_fay_hafizasi_canli.md`](../../docs/onkayit/2026-12-01_fay_hafizasi_canli.md).

> Deneysel araştırma çıktısıdır, deprem tahmini veya uyarısı değildir.

Her takvim ayı için, ay başlamadan önce iki tahmin yazılır:

| dosya | ne | birim |
|:--|:--|:--|
| `aylik/YYYY-MM_parca.csv.gz` | Türkiye'deki 1.651 fay parçasında M≥6,5 başlama beklentisi: `etas_m65` (referans), `model_m65` (ETAS × düzeltilmiş fay hafızası çarpanı), `hafizali_m65` / `hafizasiz_m65` (yalnız yenilenme modeli) | olay/pencere |
| `aylik/YYYY-MM_marmara.csv` | Geniş Marmara 0,1° hücrelerinde M≥5 / 5,5 / 6: `etas_*` (referans), `coulomb_*` (ETAS + Coulomb hız-durum) | olay/pencere |
| `aylik_ozet.csv` | okunur özet: Çekirdek Marmara ve İstanbul açıklarında en az bir deprem olasılığı | olasılık |
| `donmus/` | 2026-12-01 bilgisiyle dondurulmuş model parçaları (değişmez; ön kayıt bölüm 5) | |
| `katalog_m45.csv.gz` | tahmin anında bilinen M≥4,5 depremler (2026-12-01 sonrası: AFAD, EMSC, USGS'den en az ikisinde görünenler) | |

Kayıt GitHub Actions ile `fay-canli-kayit` dalına yazılır (`.github/workflows/fay_canli.yml`). İlk pencere
(2026-12-02 → 2027-01-01) proje oturumunda üretildi ve bu dalın ilk tahminidir.

Değerlendirme (her yıl 2 Aralık'ta ara bakış, asıl değerlendirme 2031-12-01):

```bash
python scripts/fay_canli.py degerlendir --yaz
```
