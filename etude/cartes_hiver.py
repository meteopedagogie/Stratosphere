"""Mêmes cartes pour l'hiver en cours, analyses GFS de 00 UTC depuis le 1er novembre. Écrit cartes/hiver.npz."""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import gfs
from cartes_era5 import LAT, LAT_E, LON, LON_E

CHAMPS = {":HGT:500 mb:": "z", ":TMP:850 mb:": "t850", ":TMP:2 m above ground:": "t2m"}


gfs.BASE = gfs.BASE.replace("1p00.anl", "1p00.f000")  # la température à 2 m manque dans le fichier d'analyse


def jour(j):
    try:
        c = gfs.analyse(j, 0, CHAMPS)
        prendre = lambda v, lat, lon: v[np.ix_(90 - lat, np.asarray(lon) % 360)]
        return int(f"{j:%Y%m%d}"), prendre(c["z"], LAT, LON).round().astype("int16"), *(((prendre(c[n], LAT_E, LON_E) - 273.15) * 10).round().astype("int16") for n in ("t850", "t2m"))
    except (OSError, ValueError) as e:
        print(j, e, file=sys.stderr)


if __name__ == "__main__":
    Path("cartes").mkdir(exist_ok=True)
    with ThreadPoolExecutor(8) as g:
        r = [x for x in g.map(jour, pd.date_range("2026-11-01", pd.Timestamp.now("UTC").strftime("%Y-%m-%d"))) if x]
    j, z, t8, t2 = (np.array([x[i] for x in r]) for i in range(4))
    np.savez_compressed("cartes/hiver.npz", jours=j, z=z, t850=t8, t2m=t2)
    print(z.shape, j[0], j[-1])
