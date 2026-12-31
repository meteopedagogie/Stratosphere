"""Normale 1991-2020 des indices, calculée une fois à partir d'ERA5 (Copernicus CDS, clé dans CDSAPI_KEY).

Un relevé par jour à 12 UTC, grille de 2,5°. Chaque année est enregistrée dans data/era5/ dès qu'elle est prête :
une relance ne reprend que les années manquantes. Écrit ensuite data/normale.csv.
"""
import os
import sys
from pathlib import Path

import numpy as np
import pandas as pd

import indices
from observer import DONNEES

HISTORIQUE, NORMALE = DONNEES / "era5", DONNEES / "normale.csv"
LATITUDES, LONGITUDES = np.arange(90, -0.1, -2.5), np.arange(0, 360, 2.5)
NOMS = {("u", 10): "u10", ("t", 10): "t10", ("v", 100): "v100", ("t", 100): "t100"}
REFERENCE = range(1991, 2021)
BLOCS = (range(1991, 2001), range(2001, 2011), range(2011, 2021), range(2021, 2026), range(1979, 1991))


def telecharger(annees):
    """{année: indices quotidiens}, en une seule demande : Copernicus limite le nombre de demandes en attente."""
    import cdsapi
    import eccodes
    fichier = f"/tmp/era5_{annees[0]}.grib"
    cdsapi.Client(url="https://cds.climate.copernicus.eu/api", key=os.environ["CDSAPI_KEY"].strip(), quiet=True, retry_max=5, sleep_max=30).retrieve(
        "reanalysis-era5-pressure-levels",
        {"product_type": ["reanalysis"], "variable": ["u_component_of_wind", "v_component_of_wind", "temperature"],
         "pressure_level": ["10", "100"], "year": [str(a) for a in annees], "month": [f"{m:02d}" for m in range(1, 13)],
         "day": [f"{d:02d}" for d in range(1, 32)], "time": ["12:00"], "grid": [2.5, 2.5], "area": [90, -180, 0, 177.5],
         "data_format": "grib", "download_format": "unarchived"}, fichier)
    champs = {}
    with open(fichier, "rb") as f:
        while (g := eccodes.codes_grib_new_from_file(f)) is not None:
            nom = NOMS.get((eccodes.codes_get(g, "shortName"), eccodes.codes_get(g, "level")))
            if nom:
                v = eccodes.codes_get_values(g).reshape(len(LATITUDES), len(LONGITUDES))
                champs.setdefault(str(eccodes.codes_get(g, "dataDate")), {})[nom] = v
            eccodes.codes_release(g)
    Path(fichier).unlink()
    t = pd.DataFrame({pd.Timestamp(j): indices.calculer(c, LATITUDES, LONGITUDES) for j, c in champs.items() if len(c) == 4}).T.sort_index()
    print(f"{annees[0]}-{annees[-1]} : {len(t)} jours", flush=True)
    return {a: t[t.index.year == a] for a in annees}


def resumer(h, fenetre=7):
    """Moyenne et centiles 10 et 90 par jour de l'année, sur une fenêtre de ± `fenetre` jours."""
    h = h.sort_index().asfreq("D")
    h["flux40"] = indices.moyenne_glissante(h["flux"])
    h, lignes = h["1991":"2020"], []
    rang = h.index.dayofyear.values
    for j in pd.date_range("2020-01-01", "2020-12-31"):  # année bissextile : 366 jours
        ecart = np.abs(rang - j.dayofyear)
        t = h[np.minimum(ecart, 365 - ecart) <= fenetre]
        for nom in ("vent", "temperature", "flux40"):
            v = t[nom].dropna()
            lignes.append((nom, f"{j:%m-%d}", v.mean(), v.quantile(0.1), v.quantile(0.9)))
    return pd.DataFrame(lignes, columns=["indice", "jour", "moyenne", "p10", "p90"]).round(2)


def enregistrer(annees):
    """Télécharge les années absentes de data/era5/ ; une erreur sur un bloc n'arrête pas les suivants."""
    absentes = [a for a in annees if not (HISTORIQUE / f"{a}.csv").exists()]
    if not absentes:
        return
    try:
        for a, t in telecharger(absentes).items():
            if len(t) < 365:
                raise ValueError(f"{a} : {len(t)} jours seulement")
            t.round(2).to_csv(HISTORIQUE / f"{a}.csv", index_label="date", date_format="%Y-%m-%d")
    except Exception as e:
        print(f"{absentes[0]}-{absentes[-1]} : {type(e).__name__} {str(e)[:300]}", file=sys.stderr, flush=True)


def main():
    if not os.environ.get("CDSAPI_KEY", "").strip():
        sys.exit("Le secret CDSAPI_KEY est vide ou absent : rien n'est demandé à Copernicus.")
    HISTORIQUE.mkdir(parents=True, exist_ok=True)
    for bloc in BLOCS:  # une demande à la fois, la période de la normale d'abord
        enregistrer(bloc)
        if not NORMALE.exists() and all((HISTORIQUE / f"{a}.csv").exists() for a in REFERENCE):
            h = pd.concat(pd.read_csv(HISTORIQUE / f"{a}.csv", parse_dates=["date"], index_col="date") for a in REFERENCE)
            resumer(h).to_csv(NORMALE, index=False)
            print("Normale 1991-2020 écrite", flush=True)
    manquantes = [a for bloc in BLOCS for a in bloc if not (HISTORIQUE / f"{a}.csv").exists()]
    if manquantes:
        sys.exit(f"Années manquantes : {sorted(manquantes)}. Relancer l'action.")


if __name__ == "__main__":
    main()
