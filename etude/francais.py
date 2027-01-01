"""Où se trouve le vrai niveau 10 hPa du modèle français dans la base S2S ? Son « 10 hPa » est en fait le 50 hPa (etude/francais_noaa.py).

Une seule demande : vent autour de 60°N au premier jour, tous les niveaux, quatre années. Écrit data/longue/enquete_cnrm.csv, à comparer à profils_noaa.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import longue
import multimodele as M


def niveaux(fichier):
    import eccodes
    r = []
    with open(fichier, "rb") as f:
        while (g := eccodes.codes_grib_new_from_file(f)) is not None:
            cle = lambda c: eccodes.codes_get(g, c)
            lat = np.linspace(cle("latitudeOfFirstGridPointInDegrees"), cle("latitudeOfLastGridPointInDegrees"), cle("Nj"))
            v = eccodes.codes_get_values(g).reshape(cle("Nj"), cle("Ni"))[int(np.argmin(np.abs(lat - 60)))]
            r.append((str(cle("hdate")), cle("level"), cle("typeOfLevel"), cle("scaleFactorOfFirstFixedSurface"), cle("scaledValueOfFirstFixedSurface"), cle("number"), round(float(v.mean()), 2)))
            eccodes.codes_release(g)
    return pd.DataFrame(r, columns=["depart", "niveau", "type", "facteur", "valeur", "scenario", "vent"])


if __name__ == "__main__":
    a, m, j = next(v for v, c in M.versions("cnrm") if c == "12-25")
    choix = {"origin": "cnrm", "forecast_type": "perturbed_forecast", "year": a, "month": m, "day": j, "hmonth": ["12"], "hday": ["25"]}
    p = M.permis("s2s-reforecasts", **choix)
    M.lire = niveaux
    t = M.demander("s2s-reforecasts", {**choix, "time": p["time"][0], "hyear": ["2006", "2008", "2010", "2012"], "leadtime_hour": ["24"],
                                       "level_value": ["10_hpa", "50_hpa", "100_hpa", "200_hpa", "300_hpa", "500_hpa", "700_hpa", "850_hpa", "925_hpa", "1000_hpa"]}, "/tmp/niveaux.grib")
    t.to_csv(longue.DOSSIER / "enquete_cnrm.csv", index=False)
    print(t.groupby(["depart", "niveau"])["vent"].mean().unstack().round(1).to_string())
