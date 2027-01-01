"""Cartes quotidiennes ERA5 (WeatherBench2) à 50 hPa et 100 hPa, 20-90°N, un point tous les 3°, novembre à mars 1959-2022. Écrit cartes/era5_z50.npz et cartes/era5_z100.npz (branche « donnees »)."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr

from cartes_era5 import LAT, LON, URL


def annee(a):
    d = xr.open_zarr(URL, storage_options={"token": "anon"}, consolidated=True)["geopotential"].sel(time=slice(f"{a}-01-01", f"{a}-12-31"), level=[50, 100])
    d = d.isel(time=(d.time.dt.hour.values == 0) & np.isin(d.time.dt.month.values, [11, 12, 1, 2, 3]))
    z = d.transpose("time", "level", "latitude", "longitude").sel(latitude=LAT, longitude=LON, method="nearest").load().values / 9.80665
    print(a, z.shape, flush=True)
    return d.time.dt.strftime("%Y%m%d").values.astype(int), z.round().astype("int16")


if __name__ == "__main__":
    Path("cartes").mkdir(exist_ok=True)
    with ThreadPoolExecutor(3) as g:
        r = list(g.map(annee, range(1959, 2023)))
    j, z = np.concatenate([x[0] for x in r]), np.concatenate([x[1] for x in r])
    for i, n in enumerate((50, 100)):
        np.savez_compressed(f"cartes/era5_z{n}.npz", jours=j, z=z[:, i])
    print("écrit", z.shape)
