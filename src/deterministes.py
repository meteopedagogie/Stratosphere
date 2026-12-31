"""Prévisions déterministes (un seul scénario, pleine résolution) : IFS, AIFS, GFS et GEM, mêmes indices que les ensembles.

Écrit data/deterministes/<modèle>/<date du calcul>.csv, une ligne par jour à 12 UTC. GEM s'arrête à 10 jours.
Usage : deterministes.py            prévision du jour (à défaut, de la veille)
        deterministes.py archives   rejoue toutes les dates où l'ensemble IFS est archivé
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

import pandas as pd

import cep
import gem
import gfs
import prevoir
from observer import DONNEES

DOSSIER = DONNEES / "deterministes"
GFS = "https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{j:%Y%m%d}/00/atmos/gfs.t00z.pgrb2.1p00.f{e:03d}"
CHAMPS_GEM = {"WindU_IsbL-0010": "u10", "WindV_IsbL-0100": "v100", "AirTemp_IsbL-0100": "t100", "GeopotentialHeight_IsbL-0100": "z100",
              "GeopotentialHeight_IsbL-0500": "z500"}


def cepmmt(jour, e, dossier):
    for i, serveur in enumerate(cep.SERVEURS):
        try:
            base = f"{serveur}{jour:%Y%m%d}/00z/{dossier}/0p25/oper/{jour:%Y%m%d}000000-{e}h-oper-fc"
            index = [json.loads(l) for l in cep.lire(base + ".index", essais=4).decode().splitlines()]
            voulus = {prevoir.CHAMPS[c]: m for m in index if (c := (m["param"], m.get("levelist"))) in prevoir.CHAMPS}
            if len(voulus) < len(prevoir.CHAMPS):
                raise ValueError("champs absents")
            return {n: prevoir.decoder(cep.lire(base + ".grib2", f"{m['_offset']}-{m['_offset'] + m['_length'] - 1}", 4)) for n, m in voulus.items()}
        except (OSError, ValueError):
            if i == len(cep.SERVEURS) - 1:
                raise


def noaa(jour, e):
    url = GFS.format(j=jour, e=e)
    octets = gfs.tranches(cep.lire(url + ".idx").decode(), prevoir.CHAMPS_GEFS)
    return {n: gfs.decoder(cep.lire(url, o)) for n, o in octets.items()}


def canada(jour, e):
    return {n: gem.decoder(cep.lire(gem.URL.replace("/000/", f"/{e:03d}/").replace("PT000H", f"PT{e:03d}H").format(j=jour, h=0, c=c), essais=4))
            for c, n in CHAMPS_GEM.items()}


MODELES = {"ifs": (lambda j, e: cepmmt(j, e, "ifs"), 348), "aifs": (lambda j, e: cepmmt(j, e, "aifs-single"), 348), "gfs": (noaa, 348), "gem": (canada, 228)}


# Modèles ajoutés à la synthèse jusqu'à 10 jours. GEM est écarté : biais de +3 m/s sur le vent de 6 à 10 jours en décembre 2026.
SYNTHESE = {"ifs": "IFS déterministe", "aifs": "AIFS déterministe", "gfs": "GFS (NOAA)"}


def lire(modele, jour):
    """Table au format des ensembles (un seul scénario), ou None."""
    f = DOSSIER / modele / f"{jour:%Y-%m-%d}.csv"
    return pd.read_csv(f, parse_dates=["date"]).assign(membre="0", modele=f"{modele}_det") if f.exists() else None


def garder(modele, jour):
    fichier = DOSSIER / modele / f"{jour:%Y-%m-%d}.csv"
    if fichier.exists():
        return True
    lecteur, fin = MODELES[modele]
    echeances = [e for e in prevoir.ECHEANCES if e <= fin]
    try:
        with ThreadPoolExecutor(6) as groupe:
            champs = list(groupe.map(lambda e: prevoir.resumer(lecteur(jour, e)), echeances))
    except (OSError, ValueError) as x:
        print(f"{modele} {jour:%Y-%m-%d} : {type(x).__name__} {x}", file=sys.stderr, flush=True)
        return False
    fichier.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{"date": f"{(jour + pd.Timedelta(hours=e)):%Y-%m-%d}", **c} for e, c in zip(echeances, champs)]).round(2).to_csv(fichier, index=False)
    print(f"{modele} : déterministe du {jour:%Y-%m-%d}", flush=True)
    return True


def main(mode=None):
    aujourdhui = pd.Timestamp(datetime.now(timezone.utc).date())
    if mode == "archives":
        for f in sorted((prevoir.DOSSIER / "cep").glob("*.csv")):
            for m in MODELES:
                garder(m, pd.Timestamp(f.stem))
        return 0
    return 0 if all([garder(m, aujourdhui) or garder(m, aujourdhui - pd.Timedelta(days=1)) for m in MODELES]) else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
