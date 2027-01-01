"""Normale des indices, calculée une fois : chaque jour de 2000 à 2019 d'après l'état de départ (3 h) des rejeux GEFSv12 de la NOAA.

Données libres sur AWS, sans clé. Écrit data/historique.csv (vent, température, flux de chaque jour) et data/normale.csv.
"""
import sys
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

import cep
import indices
import longue
from observer import DONNEES

NORMALE = DONNEES / "normale.csv"
CHAMPS = {"u10": ("ugrd", "UGRD", "10 mb"), "t10": ("tmp", "TMP", "10 mb"), "v100": ("vgrd", "VGRD", "100 mb"), "t100": ("tmp", "TMP", "100 mb")}
LATITUDES, LONGITUDES = np.arange(90, -1, -1.0), np.arange(0, 360, 1.0)


def lire(jour):
    import eccodes
    try:
        champs, index = {}, {}
        for nom, (variable, court, niveau) in CHAMPS.items():
            url = longue.REJEU.format(j=jour, m="c00", p="1-10", v=f"{variable}_pres_abv700mb")
            if url not in index:
                index[url] = cep.lire(url + ".idx", essais=4).decode().splitlines()
            l = index[url]
            i = next(i for i, x in enumerate(l) if x.split(":")[3:6] == [court, niveau, "3 hour fcst"])
            g = eccodes.codes_new_from_message(cep.lire(url, f"{l[i].split(':')[1]}-{int(l[i + 1].split(':')[1]) - 1 if i + 1 < len(l) else ''}", 4))
            cle = lambda k: eccodes.codes_get(g, k)
            if cle("latitudeOfFirstGridPointInDegrees") != 90 or cle("longitudeOfFirstGridPointInDegrees") != 0:
                raise ValueError("grille inattendue")
            pas = round(cle("Ni") / 360)
            champs[nom] = eccodes.codes_get_values(g).reshape(cle("Nj"), cle("Ni"))[::pas, ::pas][:91]
            eccodes.codes_release(g)
        return f"{jour:%Y-%m-%d}", indices.calculer(champs, LATITUDES, LONGITUDES)
    except (OSError, ValueError, StopIteration) as e:
        print(f"{jour:%Y-%m-%d} : {type(e).__name__} {e}", file=sys.stderr, flush=True)
        return None


def resumer(h, fenetre=7):
    """Moyenne et centiles 10 et 90 par jour de l'année, sur une fenêtre de ± `fenetre` jours."""
    h = h.sort_index().asfreq("D").interpolate(limit=3)
    h["flux40"] = indices.moyenne_glissante(h["flux"])
    lignes, rang = [], h.index.dayofyear.values
    for j in pd.date_range("2020-01-01", "2020-12-31"):  # année bissextile : 366 jours
        ecart = np.abs(rang - j.dayofyear)
        t = h[np.minimum(ecart, 365 - ecart) <= fenetre]
        for nom in ("vent", "temperature", "flux40"):
            v = t[nom].dropna()
            lignes.append((nom, f"{j:%m-%d}", v.mean(), v.quantile(0.1), v.quantile(0.9)))
    return pd.DataFrame(lignes, columns=["indice", "jour", "moyenne", "p10", "p90"]).round(2)


def main():
    with ProcessPoolExecutor(20) as groupe:
        r = [x for x in groupe.map(lire, pd.date_range("2000-01-01", "2019-12-31"), chunksize=4) if x]
    h = pd.DataFrame({pd.Timestamp(j): x for j, x in r}).T.sort_index()[["vent", "temperature", "flux"]].astype(float)
    print(len(h), "jours lus sur 7305")
    if len(h) < 7000:
        sys.exit("Trop de jours manquants : normale non écrite.")
    h.round(2).to_csv(DONNEES / "historique.csv", index_label="date", date_format="%Y-%m-%d")
    resumer(h).to_csv(NORMALE, index=False)
    print("Normale 2000-2019 écrite")


if __name__ == "__main__":
    main()
