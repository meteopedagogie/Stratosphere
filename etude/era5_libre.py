"""Histoire de la descente vers le sol : ERA5 1959-2022 tel que publié librement par WeatherBench2 (Google), 1,5°, 13 niveaux de 50 à 1000 hPa, 00 UTC.

Écrit data/descente/era5_jour.csv : altitude moyenne de la calotte polaire (65-90°N) à chaque niveau, vent à 60°N (50 et 100 hPa), température de la calotte
(50 et 100 hPa), flux de chaleur à 100 hPa, pression (Islande, Açores), température à 2 m (Europe du Nord, de l'Ouest, du Sud).
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import indices

SORTIE = Path(__file__).resolve().parent.parent / "data" / "descente"
URL = "gs://weatherbench2/datasets/era5/1959-2023_01_10-6h-240x121_equiangular_with_poles_conservative.zarr"
BOITES = {"europe_nord": (55, 70, 5, 30), "europe_ouest": (43, 55, -5, 15), "europe_sud": (36, 44, -10, 25)}


def boite(c, lat, lon, b):
    x = (lon + 180) % 360 - 180
    k, l = (lat >= b[0]) & (lat <= b[1]), (x >= b[2]) & (x <= b[3])
    return np.average(c[:, k][:, :, l].mean(2), axis=1, weights=np.cos(np.radians(lat[k])))


def annee(a):
    d = xr.open_zarr(URL, storage_options={"token": "anon"}, consolidated=True).sel(time=slice(f"{a}-01-01", f"{a}-12-31"))
    d = d.isel(time=d.time.dt.hour.values == 0)
    lat, lon = d.latitude.values, d.longitude.values
    prendre = lambda n, **k: d[n].sel(**k).transpose("time", ..., "latitude", "longitude").load().values.astype(float)
    r = {}
    calotte = lat >= 64.9
    w = np.cos(np.radians(lat[calotte])).clip(0)
    z = prendre("geopotential") / 9.80665
    for i, n in enumerate(d.level.values):
        r[f"z{n}"] = np.average(z[:, i][:, calotte].mean(2), axis=1, weights=w)
    c60 = lat >= 59.9
    w60 = np.cos(np.radians(lat[c60])).clip(0)
    for n in (50, 100):
        r[f"u{n}"] = prendre("u_component_of_wind", level=n)[:, int(np.argmin(abs(lat - 60)))].mean(1)
        t = prendre("temperature", level=n)
        r[f"t{n}"] = np.average(t[:, c60].mean(2), axis=1, weights=w60) - 273.15
    v = prendre("v_component_of_wind", level=100)
    r["flux"] = [indices.flux_chaleur(x, y, lat)[0] for x, y in zip(v, t)]
    p = prendre("mean_sea_level_pressure") / 100
    r["islande"], r["acores"] = boite(p, lat, lon, (62, 68, -28, -14)), boite(p, lat, lon, (36, 40, -29, -19))
    t2 = prendre("2m_temperature") - 273.15
    for n, b in BOITES.items():
        r[n] = boite(t2, lat, lon, b)
    print(a, len(v), flush=True)
    return pd.DataFrame(r, index=pd.Index(d.time.dt.strftime("%Y-%m-%d").values, name="date")).round(2)


if __name__ == "__main__":
    SORTIE.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(3) as groupe:
        pd.concat(groupe.map(annee, range(1959, 2023))).to_csv(SORTIE / "era5_jour.csv")
