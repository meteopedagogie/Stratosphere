"""Cartes quotidiennes ERA5 (WeatherBench2, libre), novembre à mars 1959-2022, 00 UTC, un point tous les 3° : altitude à 500 hPa (20-90°N),
températures à 850 hPa et à 2 m (Europe, 30-72°N, 15°O-45°E). Écrit cartes/era5_z500.npz et cartes/era5_t.npz (entiers : m, dixièmes de °C), branche « donnees ».
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import xarray as xr

URL = "gs://weatherbench2/datasets/era5/1959-2023_01_10-6h-240x121_equiangular_with_poles_conservative.zarr"
LAT, LON = np.arange(90, 19, -3), np.arange(0, 360, 3)
LAT_E, LON_E = np.arange(72, 29, -3), np.arange(-15, 46, 3)


def annee(a):
    d = xr.open_zarr(URL, storage_options={"token": "anon"}, consolidated=True).sel(time=slice(f"{a}-01-01", f"{a}-12-31"))
    d = d.isel(time=(d.time.dt.hour.values == 0) & np.isin(d.time.dt.month.values, [11, 12, 1, 2, 3]))
    lire = lambda n, lat, lon, **k: d[n].sel(**k).transpose("time", "latitude", "longitude").sel(latitude=lat, longitude=np.asarray(lon) % 360, method="nearest").load().values
    z = (lire("geopotential", LAT, LON, level=500) / 9.80665).round().astype("int16")
    t8 = ((lire("temperature", LAT_E, LON_E, level=850) - 273.15) * 10).round().astype("int16")
    t2 = ((lire("2m_temperature", LAT_E, LON_E) - 273.15) * 10).round().astype("int16")
    print(a, z.shape, flush=True)
    return d.time.dt.strftime("%Y%m%d").values.astype(int), z, t8, t2


if __name__ == "__main__":
    Path("cartes").mkdir(exist_ok=True)
    with ThreadPoolExecutor(3) as g:
        r = list(g.map(annee, range(1959, 2023)))
    j, z, t8, t2 = (np.concatenate([x[i] for x in r]) for i in range(4))
    np.savez_compressed("cartes/era5_z500.npz", jours=j, lat=LAT, lon=LON, z=z)
    np.savez_compressed("cartes/era5_t.npz", jours=j, lat=LAT_E, lon=LON_E, t850=t8, t2m=t2)
    print("écrit", z.shape, t8.shape)
