"""À quel niveau et à quelle latitude réels ressemble le vent du modèle français au premier jour ? Comparaison aux états de départ GEFSv12.

Écrit data/longue/profils_noaa.csv (date, niveau, latitude, vent moyen), pour les lendemains des départs du CNRM, 2000-2019. N'utilise pas Copernicus.
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import cep
import longue


def profils(jour):
    import eccodes
    r = []
    url = longue.REJEU.format(j=jour, m="c00", p="1-10", v="ugrd_pres_abv700mb")
    try:
        l = cep.lire(url + ".idx", essais=4).decode().splitlines()
        for i, x in enumerate(l):
            c = x.split(":")
            if c[3] != "UGRD" or c[5] != "3 hour fcst" or not c[4].endswith(" mb"):
                continue
            g = eccodes.codes_new_from_message(cep.lire(url, f"{c[1]}-{int(l[i + 1].split(':')[1]) - 1 if i + 1 < len(l) else ''}", 4))
            cle = lambda k: eccodes.codes_get(g, k)
            lat = np.linspace(cle("latitudeOfFirstGridPointInDegrees"), cle("latitudeOfLastGridPointInDegrees"), cle("Nj"))
            v = eccodes.codes_get_values(g).reshape(cle("Nj"), cle("Ni")).mean(1)
            eccodes.codes_release(g)
            r += [(f"{jour:%Y-%m-%d}", int(c[4].split()[0]), round(a, 1), round(float(b), 2)) for a, b in zip(lat, v) if abs(a / 1.5 - round(a / 1.5)) < 1e-6]
    except (OSError, ValueError) as e:
        print(jour, e, file=sys.stderr, flush=True)
    return r


if __name__ == "__main__":
    jours = [pd.Timestamp(f"{a}-{d}") + pd.Timedelta(days=1) for a in range(2000, 2020) for d in ("01-01", "01-09", "12-25")]
    with ProcessPoolExecutor(16) as groupe:
        t = pd.DataFrame([x for r in groupe.map(profils, jours) for x in r], columns=["date", "niveau", "latitude", "vent"])
    t.to_csv(longue.DOSSIER / "profils_noaa.csv", index=False)
    print(t["date"].nunique(), "jours, niveaux", sorted(t["niveau"].unique()))
