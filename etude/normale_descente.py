"""Normale de l'altitude de la calotte polaire (65-90°N) : ERA5 1991-2020 de 50 à 1000 hPa, archives NOAA 2000-2019 à 10 hPa.

Le réchauffement dilate l'atmosphère et élève ces niveaux : la tendance 1959-2022 est retirée et la normale ramenée au climat de 2026.
Écrit data/descente/normale.csv (niveau, jour, moyenne, ecart_type), fenêtre de ± 10 jours.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent.parent / "data" / "descente"
sys.path.insert(0, str(D.parent.parent / "src"))
from descente import NIVEAUX

era = pd.read_csv(D / "era5_jour.csv", parse_dates=["date"]).set_index("date")
noaa = pd.read_csv(D / "noaa_z10.csv", parse_dates=["date"]).set_index("date")
lignes = []
for n in NIVEAUX:
    s = noaa["z10"] if n == 10 else era[f"z{n}"]
    if n != 10:
        an = s.index.year + s.index.dayofyear / 366
        ecart = s - s.groupby(s.index.dayofyear).transform("mean")
        s = (s + np.polyfit(an, ecart, 1)[0] * (2026.5 - an))["1991":"2020"]
    rang = s.index.dayofyear.values
    for j in pd.date_range("2020-01-01", "2020-12-31"):
        k = np.abs(rang - j.dayofyear)
        x = s[np.minimum(k, 366 - k) <= 10]
        lignes.append((n, f"{j:%m-%d}", round(x.mean(), 1), round(x.std(), 1)))
pd.DataFrame(lignes, columns=["niveau", "jour", "moyenne", "ecart_type"]).to_csv(D / "normale.csv", index=False)
