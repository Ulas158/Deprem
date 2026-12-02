"""Marmara'nın tarihsel büyük depremleri için kırılma senaryoları (literatür derlemesi).

Veri: ``tarihsel/data/marmara_kirilmalar/`` (parcalar.csv, kirilma_senaryolari.csv, kaynaklar.csv).
Rapor: ``reports/marmara_tarihsel_kirilmalar.md``.

Her deprem için birkaç alternatif kırılma senaryosu ve bir ağırlık vardır. Ağırlıklar ölçüm değil,
literatürdeki kanıtların uyumuna göre verilmiş önsel (uzman yargısı) olasılıklardır; fay hafızası
modelinde her örnekte bir senaryo bu ağırlıklarla çekilebilir.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .geo import haversine_km

DATA_DIR = Path(__file__).resolve().parents[2] / "tarihsel" / "data" / "marmara_kirilmalar"


def load_parcalar(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    df = pd.read_csv(data_dir / "parcalar.csv")
    df["uzunluk_km"] = haversine_km(df["lat0"].to_numpy(), df["lon0"].to_numpy(),
                                   df["lat1"].to_numpy(), df["lon1"].to_numpy())
    return df


def load_senaryolar(data_dir: Path = DATA_DIR) -> pd.DataFrame:
    df = pd.read_csv(data_dir / "kirilma_senaryolari.csv", dtype={"olay_id": str})
    df["parca_listesi"] = df["parcalar"].str.split(";")
    return df


def ornekle(senaryolar: pd.DataFrame, rng: np.random.Generator) -> pd.DataFrame:
    """Her deprem için ağırlıklara göre bir senaryo seçer ve uzunluğu aralıktan tekdüze çeker."""
    rows = []
    for _, g in senaryolar.groupby("olay_id", sort=False):
        r = g.iloc[rng.choice(len(g), p=g["agirlik"].to_numpy() / g["agirlik"].sum())].copy()
        r["uzunluk_km"] = rng.uniform(r["uzunluk_km_min"], r["uzunluk_km_max"])
        r["m_ornek"] = rng.normal(r["m"], r["m_belirsizlik"])
        rows.append(r)
    return pd.DataFrame(rows).reset_index(drop=True)
