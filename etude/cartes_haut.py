"""Cartes quotidiennes ERA5 (archive libre ARCO, 37 niveaux) à 10, 30 et 200 hPa, 20-90°N, un point tous les 3°, 00 UTC, novembre à mars 1959-2022.

Usage : cartes_haut.py PART NOMBRE -> cartes/haut_<part>.npz (jours, z10, z30, z200, en mètres), branche « donnees ».
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

from cartes_era5 import LAT, LON

URL = "gs://gcp-public-data-arco-era5/ar/full_37-1h-0p25deg-chunk-1.zarr-v3"
NIVEAUX = (10, 30, 200)

if __name__ == "__main__":
    part, nombre = int(sys.argv[1]), int(sys.argv[2])
    jours = [j for j in pd.date_range("1959-01-01", "2022-12-31") if j.month in (11, 12, 1, 2, 3)][part::nombre]
    d = xr.open_zarr(URL, storage_options={"token": "anon"}, consolidated=True, chunks=None)["geopotential"]

    def lire(j):
        for essai in range(4):
            try:
                v = d.sel(time=j).sel(level=list(NIVEAUX)).load()
                return (v.transpose("level", "latitude", "longitude").sel(latitude=LAT, longitude=LON).values / 9.80665).round().astype("int16")
            except (OSError, ValueError) as e:
                if essai == 3:
                    raise
                print(j.date(), type(e).__name__, e, file=sys.stderr, flush=True)
    r = []
    with ThreadPoolExecutor(6) as g:
        for i, z in enumerate(g.map(lire, jours)):
            r.append(z)
            if i % 50 == 0:
                print(i, jours[i].date(), z[:, 0, 0], flush=True)
    r = np.array(r)
    Path("cartes").mkdir(exist_ok=True)
    np.savez_compressed(f"cartes/haut_{part}.npz", jours=[int(f"{j:%Y%m%d}") for j in jours], **{f"z{n}": r[:, i] for i, n in enumerate(NIVEAUX)})
    print("écrit", r.shape)
