"""Fiabilité sur plusieurs hivers : vent à 10 hPa et 60°N dans les prévisions rejouées S2S (IFS et GEPS).

Une demande par centre et par date de départ (jour-mois), pour toutes les années de 2006 à 2020 : ce sont les années communes.
Écrit data/s2s/<centre>_<mois-jour>.csv dès réception ; une relance ne reprend que ce qui manque.

Usage : s2s.py [NOMBRE DE DATES]
"""
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

DOSSIER = Path(__file__).resolve().parent.parent / "data" / "s2s"
ANNEES = [str(a) for a in range(2006, 2021)]
# Dates de départ communes aux deux centres, versions actuelles des modèles, des plus proches de la situation présente aux plus lointaines
DATES = ["2026-01-01", "2026-01-05", "2025-12-29", "2026-12-21", "2026-01-15", "2026-12-17", "2026-01-19", "2026-12-07", "2026-12-03", "2026-01-29",
         "2026-11-23", "2026-11-19", "2026-11-09", "2026-11-05",
         "2025-12-01", "2025-12-11", "2025-12-15", "2025-12-25", "2025-11-13", "2025-11-17", "2025-11-27", "2025-11-03"]
ECHEANCES = [str(h) for h in range(24, 337, 24)]
CENTRES = {"ecmwf": ("perturbed_forecast",), "eccc": ("perturbed_forecast",)}


def demander(centre, date, genre, echeances, fichier, annees=None):
    import cdsapi
    a, m, j = date.split("-")
    cdsapi.Client(url="https://ecds.ecmwf.int/api", key=os.environ["CDSAPI_KEY"].strip(), quiet=True, retry_max=5, sleep_max=30).retrieve(
        "s2s-reforecasts",
        {"origin": centre, "year": a, "month": m, "day": j, "time": "00:00", "hyear": annees or ANNEES, "hmonth": [m], "hday": [j], "level_type": "pressure",
         "variable": ["u_component_of_wind"], "level_value": ["10_hpa"], "forecast_type": genre, "leadtime_hour": echeances,
         "data_format": "grib", "area": [61.5, -180, 58.5, 180]}, fichier)


def lire(fichier):
    import eccodes
    lignes = []
    with open(fichier, "rb") as f:
        while (g := eccodes.codes_grib_new_from_file(f)) is not None:
            cle = lambda c: eccodes.codes_get(g, c)
            ni, nj = cle("Ni"), cle("Nj")
            lat = np.linspace(cle("latitudeOfFirstGridPointInDegrees"), cle("latitudeOfLastGridPointInDegrees"), nj)
            v = eccodes.codes_get_values(g).reshape(nj, ni)
            i = int(np.argmin(np.abs(lat - 60)))
            assert abs(lat[i] - 60) < 0.01, lat
            depart = str(cle("hdate")) if eccodes.codes_is_defined(g, "hdate") else str(cle("dataDate"))
            lignes.append((depart, int(cle("endStep")) // 24, cle("number"), round(float(v[i].mean()), 2)))
            eccodes.codes_release(g)
    return pd.DataFrame(lignes, columns=["depart", "echeance", "membre", "vent"])


def main(nombre=None):
    DOSSIER.mkdir(parents=True, exist_ok=True)
    manques = 0
    for date in DATES[:int(nombre) if nombre else None]:
        # l'IFS rejoue aussi 2021-2024 : de quoi le comparer à la NOAA sur des hivers récents
        for centre, genre, annees, suffixe in [("ecmwf", *CENTRES["ecmwf"], ANNEES, ""), ("eccc", *CENTRES["eccc"], ANNEES, ""),
                                              ("ecmwf", *CENTRES["ecmwf"], ["2021", "2022", "2023", "2024"], "_recent")]:
            sortie = DOSSIER / f"{centre}_{date[5:]}{suffixe}.csv"
            if sortie.exists():
                continue
            debut = time.time()
            try:
                demander(centre, date, genre, ECHEANCES, "/tmp/s2s.grib", annees)
                t = lire("/tmp/s2s.grib")
                t.to_csv(sortie, index=False)
                print(f"{centre} {date} : {len(t)} valeurs, {t.depart.nunique()} années, {t.membre.nunique()} scénarios, échéances {t.echeance.min()}-{t.echeance.max()}, {time.time() - debut:.0f} s", flush=True)
            except Exception as e:
                manques += 1
                print(f"{centre} {date} : {type(e).__name__} {str(e)[:400]}", file=sys.stderr, flush=True)
    return 1 if manques else 0


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
