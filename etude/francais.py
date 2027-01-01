"""Pourquoi le vent du modèle français (CNRM) est-il faux dès le premier jour dans la base S2S ?

Profils du vent moyen par latitude, sans découpage géographique, à cinq niveaux, pour le CNRM et l'IFS partis le même jour.
Écrit data/longue/enquete_cnrm.csv (centre, jeu, scenario, echeance, niveau, latitude, vent) et les en-têtes des fichiers dans le journal.
"""
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import longue
import multimodele as M

NIVEAUX = ["10_hpa", "50_hpa", "100_hpa", "200_hpa", "500_hpa"]
ENTETES = ("dataDate", "hdate", "typeOfLevel", "level", "units", "paramId", "shortName", "stepRange", "stepType", "gridType", "Ni", "Nj", "latitudeOfFirstGridPointInDegrees",
           "latitudeOfLastGridPointInDegrees", "jScansPositively", "iScansNegatively", "scaleFactorOfFirstFixedSurface", "scaledValueOfFirstFixedSurface", "number", "min", "max")


def profils(fichier, etiquette):
    import eccodes
    r, premier = [], True
    with open(fichier, "rb") as f:
        while (g := eccodes.codes_grib_new_from_file(f)) is not None:
            cle = lambda c: eccodes.codes_get(g, c) if eccodes.codes_is_defined(g, c) else None
            if premier:
                print(etiquette, {c: cle(c) for c in ENTETES}, flush=True)
                premier = False
            v = eccodes.codes_get_values(g).reshape(cle("Nj"), cle("Ni"))
            lat = np.linspace(cle("latitudeOfFirstGridPointInDegrees"), cle("latitudeOfLastGridPointInDegrees"), cle("Nj"))
            r += [(*etiquette, cle("number"), int(cle("endStep")) // 24, cle("level"), round(a, 1), round(float(x), 2)) for a, x in zip(lat, v.mean(1))]
            eccodes.codes_release(g)
    return r


def demander(jeu, choix, fichier):
    import cdsapi
    for essai in range(10):
        try:
            cdsapi.Client(url=M.API, key=os.environ["CDSAPI_KEY"].strip(), quiet=True, progress=False).retrieve(jeu, {"level_type": "pressure", "variable": ["u_component_of_wind"], "level_value": NIVEAUX, "data_format": "grib", **choix}, fichier)
            return
        except Exception as e:
            if "queued requests" not in str(e) or essai == 9:
                raise
            time.sleep(120)


def main():
    r = []
    reel = {"year": ["2026"], "month": ["12"], "day": ["24"], "time": ["00:00"], "leadtime_hour": ["24", "240"]}
    for centre, genre in (("cnrm", "control_forecast"), ("ecmwf", "control_forecast"), ("cnrm", "perturbed_forecast")):
        try:
            demander("s2s-forecasts", {**reel, "origin": centre, "forecast_type": genre}, "/tmp/f.grib")
            r += profils("/tmp/f.grib", (centre, "réel", genre[:4]))
        except Exception as e:
            print(centre, genre, type(e).__name__, str(e)[:400], flush=True)
    for centre in ("cnrm", "kma"):
        try:
            v = next(x for x, c in M.versions(centre) if c == "01-01")
            demander("s2s-reforecasts", {"origin": centre, "forecast_type": "control_forecast", "year": v[0], "month": v[1], "day": v[2], "time": "00:00", "hyear": ["2009", "2013"],
                                         "hmonth": ["01"], "hday": ["01"], "leadtime_hour": ["24", "240"]}, "/tmp/f.grib")
            r += profils("/tmp/f.grib", (centre, "rejeu", "cont"))
        except Exception as e:
            print(centre, "rejeu", type(e).__name__, str(e)[:400], flush=True)
    pd.DataFrame(r, columns=["centre", "jeu", "genre", "scenario", "echeance", "niveau", "latitude", "vent"]).to_csv(longue.DOSSIER / "enquete_cnrm.csv", index=False)


if __name__ == "__main__":
    main()
