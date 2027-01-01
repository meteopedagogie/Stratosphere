"""Normale ERA5 1991-2020, demandée à Copernicus en gardant sa place dans la file.

Une seule demande à la fois ; son numéro est gardé dans data/era5/demande.json. Chaque passage regarde si elle est prête, sinon s'arrête aussitôt.
Une fois les trente années reçues : data/historique.csv et data/normale.csv viennent d'ERA5 au lieu des archives NOAA (gardées dans data/historique_noaa.csv).
"""
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import indices
import normale
from observer import DONNEES

DOSSIER, DEMANDE = DONNEES / "era5", DONNEES / "era5" / "demande.json"
LATITUDES, LONGITUDES = np.arange(90, -0.1, -2.5), np.arange(0, 360, 2.5)
NOMS = {("u", 10): "u10", ("t", 10): "t10", ("v", 100): "v100", ("t", 100): "t100"}
BLOCS = [range(a, a + 5) for a in range(1991, 2021, 5)]


def lire(fichier, annees):
    import eccodes
    champs = {}
    with open(fichier, "rb") as f:
        while (g := eccodes.codes_grib_new_from_file(f)) is not None:
            nom = NOMS.get((eccodes.codes_get(g, "shortName"), eccodes.codes_get(g, "level")))
            if nom:
                v = eccodes.codes_get_values(g).reshape(len(LATITUDES), len(LONGITUDES))
                champs.setdefault(str(eccodes.codes_get(g, "dataDate")), {})[nom] = v
            eccodes.codes_release(g)
    t = pd.DataFrame({pd.Timestamp(j): indices.calculer(c, LATITUDES, LONGITUDES) for j, c in champs.items() if len(c) == 4}).T.sort_index()
    for a in annees:
        x = t[t.index.year == a]
        if len(x) < 365:
            raise ValueError(f"{a} : {len(x)} jours seulement")
        x[["vent", "temperature", "flux"]].astype(float).round(2).to_csv(DOSSIER / f"{a}.csv", index_label="date", date_format="%Y-%m-%d")
    print(f"{annees[0]}-{annees[-1]} : {len(t)} jours", flush=True)


def main():
    from ecmwf.datastores import Client
    client = Client(url="https://cds.climate.copernicus.eu/api", key=os.environ["CDSAPI_KEY"].strip())
    DOSSIER.mkdir(parents=True, exist_ok=True)
    while bloc := next((b for b in BLOCS if not all((DOSSIER / f"{a}.csv").exists() for a in b)), None):
        d = json.loads(DEMANDE.read_text()) if DEMANDE.exists() else None
        if d is None:
            r = client.submit("reanalysis-era5-pressure-levels", {
                "product_type": ["reanalysis"], "variable": ["u_component_of_wind", "v_component_of_wind", "temperature"], "pressure_level": ["10", "100"],
                "year": [str(a) for a in bloc], "month": [f"{m:02d}" for m in range(1, 13)], "day": [f"{j:02d}" for j in range(1, 32)], "time": ["00:00"],
                "grid": [2.5, 2.5], "area": [90, -180, 0, 177.5], "data_format": "grib", "download_format": "unarchived"})
            DEMANDE.write_text(json.dumps({"numero": r.request_id, "annees": [bloc[0], bloc[-1]]}))
            print("Demandé :", bloc[0], "-", bloc[-1], r.request_id)
            return
        r = client.get_remote(d["numero"])
        print(d, r.status, "depuis", r.created_at)
        if r.status in ("accepted", "running"):
            return
        DEMANDE.unlink()
        if r.status != "successful":
            sys.exit("Demande refusée : elle sera refaite au prochain passage.")
        r.download("/tmp/era5.grib")
        lire("/tmp/era5.grib", range(d["annees"][0], d["annees"][1] + 1))
    h = pd.concat(pd.read_csv(DOSSIER / f"{a}.csv", parse_dates=["date"], index_col="date") for a in range(1991, 2021))
    ancien = DONNEES / "historique_noaa.csv"
    if not ancien.exists():
        shutil.copy(DONNEES / "historique.csv", ancien)
        h.to_csv(DONNEES / "historique.csv", index_label="date", date_format="%Y-%m-%d")
        normale.resumer(h).to_csv(normale.NORMALE, index=False)
        print("Normale ERA5 1991-2020 écrite")


if __name__ == "__main__":
    main()
