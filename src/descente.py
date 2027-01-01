"""La perturbation descend-elle vers le sol ? Altitude moyenne de la calotte polaire (65-90°N), de 10 à 1000 hPa.

Une altitude plus haute que la normale veut dire un tourbillon polaire affaibli à ce niveau ; à 1000 hPa, elle correspond à une AO négative.
Écrit data/descente/observe.csv (moyenne des analyses NOAA et CEPMMT) et data/descente/previsions/<modèle>/<date>.csv (date, membre, z10…z1000).
Usage : descente.py           ce qui manque depuis le 1er octobre, et les prévisions du jour
        descente.py archive   niveau 10 hPa de 2000 à 2019 (archives GEFSv12), absent d'ERA5 libre
"""
import json
import sys
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor
from datetime import datetime, timezone

import numpy as np
import pandas as pd

import cep
import gfs
import prevoir
from observer import DONNEES

DOSSIER = DONNEES / "descente"
NIVEAUX = (10, 50, 100, 200, 300, 500, 700, 850, 1000)
NIVEAUX_PREVUS = (10, 50, 100, 200, 500, 850, 1000)
COLONNES = [f"z{n}" for n in NIVEAUX]
GEPS = prevoir.GEPS


def calotte(champ):
    k = cep.LATITUDES >= 65
    return round(float(np.average(champ[k].mean(axis=1), weights=np.cos(np.radians(cep.LATITUDES[k])).clip(0))), 1)


def observer(jour):
    """Moyenne des analyses de 00 UTC disponibles."""
    r = []
    try:
        r.append({k: calotte(v) for k, v in gfs.analyse(jour, 0, {f":HGT:{n} mb:": f"z{n}" for n in NIVEAUX}).items()})
    except (OSError, ValueError) as e:
        print("gfs", jour.date(), e, file=sys.stderr)
    try:
        r.append({k: calotte(v) for k, v in cep.analyse(jour, 0, {("gh", str(n)): f"z{n}" for n in NIVEAUX}).items()})
    except (OSError, ValueError) as e:
        print("cep", jour.date(), e, file=sys.stderr)
    return {"date": f"{jour:%Y-%m-%d}", "sources": len(r), **pd.DataFrame(r).mean().round(1)[COLONNES].to_dict()} if r else None


def champs_cep(jour, e, groupe, dossier="ifs", suffixe="ef", parametre="gh", facteur=1.0):
    for i, serveur in enumerate(cep.SERVEURS):
        try:
            base = f"{serveur}{jour:%Y%m%d}/00z/{dossier}/0p25/enfo/{jour:%Y%m%d}000000-{e}h-enfo-{suffixe}"
            index = [json.loads(l) for l in cep.lire(base + ".index", essais=3).decode().splitlines()]
            v = [m for m in index if m["param"] == parametre and m["type"] == "pf" and m.get("levelist") in {str(n) for n in NIVEAUX_PREVUS}]
            un = lambda m: (f"{int(m['number']):02d}", f"z{m['levelist']}", calotte(prevoir.decoder(cep.lire(base + ".grib2", f"{m['_offset']}-{m['_offset'] + m['_length'] - 1}", 4)) * facteur))
            return list(groupe.map(un, v))
        except (OSError, ValueError, KeyError):
            if i == len(cep.SERVEURS) - 1:
                raise


def champs_gefs(jour, e, groupe):
    def un(m):
        url = prevoir.GEFS.format(j=jour, m=m, e=e)
        o = gfs.tranches(cep.lire(url + ".idx", essais=3).decode(), {f":HGT:{n} mb:": f"z{n}" for n in NIVEAUX_PREVUS})
        return [(m[-2:], nom, calotte(prevoir.decoder(cep.lire(url, x, 4)))) for nom, x in o.items()]
    return [x for l in groupe.map(un, ["gec00", *(f"gep{n:02d}" for n in range(1, 31))]) for x in l]


def champs_geps(jour, e, groupe):
    import eccodes

    def un(n):
        grib, r, debut = cep.lire(GEPS.format(j=jour, e=e, c=f"HGT_ISBL_{n:04d}"), essais=4), [], 0
        while (debut := grib.find(b"GRIB", debut)) >= 0:
            fin = debut + int.from_bytes(grib[debut + 8:debut + 16], "big")
            g = eccodes.codes_new_from_message(grib[debut:fin])
            r.append((f"{eccodes.codes_get(g, 'perturbationNumber'):02d}", f"z{n}", calotte(prevoir.regrouper(g))))
            eccodes.codes_release(g)
            debut = fin
        return r
    return [x for l in groupe.map(un, NIVEAUX_PREVUS) for x in l]


MODELES = {"cep": champs_cep, "gefs": champs_gefs, "geps": champs_geps,
           "aifs": lambda j, e, g: champs_cep(j, e, g, "aifs-ens", "pf", "z", 1 / 9.80665)}


def prevoir_modele(modele, jour):
    fichier = DOSSIER / "previsions" / modele / f"{jour:%Y-%m-%d}.csv"
    if fichier.exists():
        return True
    lignes = []
    try:
        with ThreadPoolExecutor(20) as groupe:
            for e in range(24, 361 if modele in ("cep", "aifs") else 385 if modele != "gefs" else 841, 24):
                lignes += [((jour + pd.Timedelta(hours=e)).strftime("%Y-%m-%d"), *x) for x in MODELES[modele](jour, e, groupe)]
    except (OSError, ValueError, KeyError) as e:
        print(modele, jour.date(), type(e).__name__, e, file=sys.stderr, flush=True)
        if not lignes or lignes[-1][0] < f"{jour + pd.Timedelta(days=14):%Y-%m-%d}":
            return False
    t = pd.DataFrame(lignes, columns=["date", "membre", "niveau", "z"]).pivot_table(index=["date", "membre"], columns="niveau", values="z").reset_index()
    fichier.parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(fichier, index=False)
    print(modele, jour.date(), t["membre"].nunique(), "scénarios jusqu'au", t["date"].max(), "niveaux", [c for c in t if c.startswith("z")], flush=True)
    return True


def archive_jour(jour):
    import longue
    try:
        url = longue.REJEU.format(j=jour, m="c00", p="1-10", v="hgt_pres_abv700mb")
        l = cep.lire(url + ".idx", essais=4).decode().splitlines()
        i = next(i for i, x in enumerate(l) if x.split(":")[3:6] == ["HGT", "10 mb", "3 hour fcst"])
        return f"{jour:%Y-%m-%d}", calotte(prevoir.decoder(cep.lire(url, f"{l[i].split(':')[1]}-{int(l[i + 1].split(':')[1]) - 1}", 4)))
    except (OSError, ValueError, StopIteration) as e:
        print(jour.date(), type(e).__name__, e, file=sys.stderr)


def main(mode=None):
    DOSSIER.mkdir(parents=True, exist_ok=True)
    if mode == "archive":
        with ProcessPoolExecutor(20) as groupe:
            r = [x for x in groupe.map(archive_jour, pd.date_range("2000-01-01", "2019-12-31"), chunksize=4) if x]
        pd.DataFrame(r, columns=["date", "z10"]).to_csv(DOSSIER / "noaa_z10.csv", index=False)
        print(len(r), "jours")
        return 0
    aujourdhui = pd.Timestamp(datetime.now(timezone.utc).date())
    fichier = DOSSIER / "observe.csv"
    t = pd.read_csv(fichier) if fichier.exists() else pd.DataFrame()
    faits = set(t["date"]) if len(t) else set()
    debut = pd.Timestamp(f"{aujourdhui.year - (aujourdhui.month < 8)}-10-01")
    with ThreadPoolExecutor(6) as groupe:
        r = [x for x in groupe.map(observer, [j for j in pd.date_range(debut, aujourdhui) if f"{j:%Y-%m-%d}" not in faits]) if x]
    t = pd.concat([t, pd.DataFrame(r)]).sort_values("date")
    t.to_csv(fichier, index=False)
    print(len(t), "jours observés jusqu'au", t["date"].max(), flush=True)
    return 0 if all([prevoir_modele(m, aujourdhui) or prevoir_modele(m, aujourdhui - pd.Timedelta(days=1)) for m in MODELES]) else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
