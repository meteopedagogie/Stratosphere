"""Calotte polaire (65-90°N) à 50, 100, 500 et 1000 hPa dans les modèles de la base S2S, jusqu'à 46 jours.

Usage : calotte_s2s.py reel      dernières prévisions -> data/descente/s2s/<centre>/<date>.csv
        calotte_s2s.py rejeux    prévisions rejouées, départs du 20 décembre au 10 janvier -> data/descente/s2s/rejeux/<centre>_<mois-jour>.csv
Une demande à la fois ; ce qui est déjà enregistré n'est pas redemandé. Le modèle français est écarté (niveaux décalés).
"""
import sys

import numpy as np
import pandas as pd

import descente
import multimodele as M

NIVEAUX = (50, 100, 500, 1000)
DOSSIER = descente.DOSSIER / "s2s"
REEL = {"ecmwf": 1, "ukmo": 4, "kma": 4, "cma": 3, "hmcr": 1}
REJEUX = ("ecmwf", "eccc", "kma", "ukmo", "cma", "hmcr")


def lire(fichier):
    import eccodes
    r = []
    with open(fichier, "rb") as f:
        while (g := eccodes.codes_grib_new_from_file(f)) is not None:
            cle = lambda c: eccodes.codes_get(g, c)
            lat = np.linspace(cle("latitudeOfFirstGridPointInDegrees"), cle("latitudeOfLastGridPointInDegrees"), cle("Nj"))
            v = eccodes.codes_get_values(g).reshape(cle("Nj"), cle("Ni")).mean(1)
            k = lat >= 64.9
            depart = cle("hdate") if eccodes.codes_is_defined(g, "hdate") else cle("dataDate")
            r.append((str(depart), int(cle("endStep")) // 24, int(cle("number")), f"z{cle('level')}", round(float(np.average(v[k], weights=np.cos(np.radians(lat[k])).clip(0))), 1)))
            eccodes.codes_release(g)
    return pd.DataFrame(r, columns=["depart", "echeance", "membre", "niveau", "z"]).pivot_table(index=["depart", "echeance", "membre"], columns="niveau", values="z").reset_index()


def main(mode):
    M.BASE = {"level_type": "pressure", "variable": ["geopotential_height"], "level_value": [f"{n}_hpa" for n in NIVEAUX]}
    M.ZONE = [90, -180, 64.5, 180]
    M.lire = lire
    for centre in REEL if mode == "reel" else REJEUX:
        try:
            if mode == "reel":
                M.CENTRES, M.COLONNES = {centre: REEL[centre]}, ["date", "membre", *(f"z{n}" for n in NIVEAUX)]
                M.reel(DOSSIER)
            else:
                M.REJEUX = (centre,)
                M.rejeux(DOSSIER / "rejeux")
        except Exception as e:
            print(f"{centre} : {type(e).__name__} {str(e)[:400]}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
