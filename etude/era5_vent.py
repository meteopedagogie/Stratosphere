"""Vent observé (ERA5) à 10 hPa et 60°N, à 00 UTC, de novembre à février 2006-2021 : référence de l'étude S2S."""
import os
import sys

import numpy as np
import pandas as pd

from s2s import DOSSIER


def main():
    import cdsapi
    import eccodes
    sortie = DOSSIER / "era5_vent.csv"
    if sortie.exists():
        return
    cdsapi.Client(url="https://cds.climate.copernicus.eu/api", key=os.environ["CDSAPI_KEY"].strip(), quiet=True, retry_max=5, sleep_max=30).retrieve(
        "reanalysis-era5-pressure-levels",
        {"product_type": ["reanalysis"], "variable": ["u_component_of_wind"], "pressure_level": ["10"], "year": [str(a) for a in range(2006, 2022)],
         "month": ["01", "02", "11", "12"], "day": [f"{d:02d}" for d in range(1, 32)], "time": ["00:00"], "grid": [1.5, 1.5], "area": [60, -180, 60, 178.5],
         "data_format": "grib", "download_format": "unarchived"}, "/tmp/era5.grib")
    lignes = []
    with open("/tmp/era5.grib", "rb") as f:
        while (g := eccodes.codes_grib_new_from_file(f)) is not None:
            lignes.append((pd.Timestamp(str(eccodes.codes_get(g, "dataDate"))), round(float(np.mean(eccodes.codes_get_values(g))), 2)))
            eccodes.codes_release(g)
    t = pd.DataFrame(lignes, columns=["date", "vent"]).drop_duplicates("date").sort_values("date")
    t.to_csv(sortie, index=False)
    print(len(t), "jours", t.date.min(), t.date.max())


if __name__ == "__main__":
    sys.exit(main())
