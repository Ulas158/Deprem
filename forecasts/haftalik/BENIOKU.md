# Haftalık öncü modeli canlı kaydı

> Deneysel araştırma çıktısıdır, deprem tahmini veya uyarısı değildir.

Ön kayıt: [`docs/onkayit/2026-12-07_haftalik_canli.md`](../../docs/onkayit/2026-12-07_haftalik_canli.md).
`tahmin/<pencere_bas>.csv`: her fay parçası için skor, model alarmı, sabit harita alarmı.
`degerlendirme.csv`: biten pencerelerde ana şok sayısı ve kimin tutturduğu.
Kod: `scripts/haftalik_canli.py`; iş akışı: `.github/workflows/haftalik_canli.yml` (ana dala birleşince çalışır).
