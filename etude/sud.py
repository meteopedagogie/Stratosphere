"""Hémisphère Sud, mai-novembre 2026 : vent à 10 hPa et 60°S prévu par chaque modèle. Donne plus de cas pour juger l'AIFS.

Écrit data/sud/<modèle>.csv (calcul, échéance, scénario, vent) et data/sud/observe.csv. Usage : sud.py MODELE
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import cep
from gefs import REEL, extraire, vent

DOSSIER = Path(__file__).resolve().parent.parent / "data" / "sud"
CALCULS = pd.date_range("2026-05-14", "2026-11-27", freq="3D")
ECHEANCES = range(12, 349, 24)
GFS = "https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{j:%Y%m%d}/{h:02d}/atmos/gfs.t{h:02d}z.pgrb2.1p00.f{e:03d}"
CEPMMT = {"ifs-ens": ("ifs", "enfo", "enfo-ef"), "aifs-ens": ("aifs-ens", "enfo", "enfo-pf"), "ifs-det": ("ifs", "oper", "oper-fc"), "aifs-det": ("aifs-single", "oper", "oper-fc")}


def lire_cepmmt(jour, h, e, dossier, flux, suffixe):
    for i, serveur in enumerate(cep.SERVEURS):
        base = f"{serveur}{jour:%Y%m%d}/{h:02d}z/{dossier}/0p25/{flux}/{jour:%Y%m%d}{h:02d}0000-{e}h-{suffixe}"
        try:
            index = [json.loads(l) for l in cep.lire(base + ".index", essais=4).decode().splitlines()]
            voulus = [m for m in index if m["param"] == "u" and m.get("levelist") == "10" and m["type"] != "cf"]
            with ThreadPoolExecutor(16) as groupe:
                return list(groupe.map(lambda m: (int(m.get("number", 0)), vent(cep.lire(base + ".grib2", f"{m['_offset']}-{m['_offset'] + m['_length'] - 1}", 4), -60)), voulus))
        except (OSError, ValueError):
            if i == len(cep.SERVEURS) - 1:
                raise


def prevision(modele, jour, e):
    if modele in CEPMMT:
        return lire_cepmmt(jour, 0, e, *CEPMMT[modele])
    if modele == "gfs-det":
        return [(0, extraire(GFS.format(j=jour, h=0, e=e), {e}, -60)[e])]
    with ThreadPoolExecutor(31) as groupe:
        return list(groupe.map(lambda m: (int(m[-2:]), extraire(REEL.format(j=jour, m=m, e=e), {e}, -60)[e]), ["gec00", *(f"gep{n:02d}" for n in range(1, 31))]))


def main(modele):
    DOSSIER.mkdir(parents=True, exist_ok=True)
    lignes = []
    if modele == "observe":
        for j in pd.date_range("2026-05-14", "2026-12-12"):
            try:
                lignes.append((j.date(), round((lire_cepmmt(j, 12, 0, "ifs", "oper", "oper-fc")[0][1] + extraire_analyse(j)) / 2, 2)))
            except (OSError, ValueError, IndexError) as x:
                print(j, type(x).__name__, x, file=sys.stderr, flush=True)
        pd.DataFrame(lignes, columns=["date", "vent"]).to_csv(DOSSIER / "observe.csv", index=False)
        print("observé", len(lignes))
        return
    for j in CALCULS:
        try:
            r = [(f"{j:%Y-%m-%d}", e // 24, n, v) for e in ECHEANCES for n, v in prevision(modele, j, e)]
        except (OSError, ValueError, KeyError) as x:
            print(modele, j.date(), type(x).__name__, x, file=sys.stderr, flush=True)
            continue
        lignes += r
        print(modele, j.date(), len(r), flush=True)
        pd.DataFrame(lignes, columns=["calcul", "echeance", "membre", "vent"]).to_csv(DOSSIER / f"{modele}.csv", index=False)


def extraire_analyse(j):
    url = GFS.format(j=j, h=12, e=0).replace(".f000", ".anl")
    lignes = cep.lire(url + ".idx").decode().splitlines()
    i = next(i for i, l in enumerate(lignes) if ":UGRD:10 mb:" in l)
    return vent(cep.lire(url, f"{lignes[i].split(':')[1]}-{int(lignes[i + 1].split(':')[1]) - 1}"), -60)


if __name__ == "__main__":
    main(sys.argv[1])
