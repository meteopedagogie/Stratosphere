"""Met à jour data/indices.csv (moyennes quotidiennes) et la carte du dernier jour, à partir des analyses du CEPMMT.

Usage : observer.py [DEBUT]
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import cep
import indices

DONNEES = Path(__file__).resolve().parent.parent / "data"
SERIE, CARTE = DONNEES / "indices.csv", DONNEES / "carte_z10.npz"
DEBUT = "2026-09-01"


def lire_serie():
    return pd.read_csv(SERIE, parse_dates=["date"], index_col="date") if SERIE.exists() else pd.DataFrame()


def un_jour(jour):
    """(indices moyens des 4 analyses, hauteur moyenne à 10 hPa), ou None si une analyse manque."""
    try:
        champs = [cep.analyse(jour, h) for h in cep.CYCLES]
    except (OSError, ValueError) as e:
        print(f"CEPMMT {jour:%Y-%m-%d} : {type(e).__name__} {e}", file=sys.stderr)
        return None
    r = pd.DataFrame([indices.calculer(c, cep.LATITUDES, cep.LONGITUDES) for c in champs]).mean()
    z = np.mean([c["z10"] for c in champs], axis=0)
    r["centre_lat"], r["centre_lon"], r["etirement"] = indices.geometrie(z, cep.LATITUDES, cep.LONGITUDES)
    return r.round(2), z


def main(debut=DEBUT):
    serie = lire_serie()
    hier = pd.Timestamp(datetime.now(timezone.utc).date()) - pd.Timedelta(days=1)
    manquants = [j for j in pd.date_range(debut, hier) if j not in serie.index]
    with ThreadPoolExecutor(6) as groupe:
        lus = {j: r for j, r in zip(manquants, groupe.map(un_jour, manquants)) if r}
    if lus:
        nouveaux = pd.DataFrame({j: r for j, (r, _) in lus.items()}).T.rename_axis("date")
        serie = pd.concat([serie, nouveaux]).sort_index()
        serie.to_csv(SERIE, date_format="%Y-%m-%d")
        dernier = max(lus)
        if dernier == serie.index[-1]:
            np.savez_compressed(CARTE, date=np.datetime64(dernier, "D"), z=np.round(lus[dernier][1]).astype("int32"))
    print(f"{len(lus)} jours ajoutés, série jusqu'au {serie.index[-1]:%Y-%m-%d}")
    return 0 if (hier - serie.index[-1]).days <= 1 else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
