"""Prévisions à 3-5 semaines du vent à 10 hPa et 60°N : GEFS (31 scénarios, 35 jours) et GEPS (21 scénarios, 39 jours, le jeudi).

Seul le vent est lu. Écrit data/longue/<modèle>/<date du calcul>.csv (date, membre, vent).
Usage : longue.py                      calcul du jour, sinon le dernier disponible
        longue.py rejeux               rejeux GEFSv12 du mercredi (11 scénarios), 2000-2019, novembre à février
        longue.py reference            vent de chaque jour de novembre à mars, 2000-2019, pour juger ces rejeux
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

import numpy as np
import pandas as pd

import cep
import prevoir
from observer import DONNEES

DOSSIER = DONNEES / "longue"
ECHEANCES = {"gefs": range(24, 841, 24), "geps": range(24, 937, 24)}
GEPS = "https://dd.weather.gc.ca/{j:%Y%m%d}/WXO-DD/ensemble/geps/grib2/raw/00/{e:03d}/CMC_geps-raw_UGRD_ISBL_0010_latlon0p5x0p5_{j:%Y%m%d}00_P{e:03d}_allmbrs.grib2"
REJEU = "https://noaa-gefs-retrospective.s3.amazonaws.com/GEFSv12/reforecast/{j:%Y}/{j:%Y%m%d}00/{m}/Days%3A{p}/{v}_{j:%Y%m%d}00_{m}.grib2"


def moyennes(contenu):
    """[(scénario, vent moyen à 60°N)] pour chaque message d'un contenu GRIB."""
    import eccodes
    r, debut = [], 0
    while (debut := contenu.find(b"GRIB", debut)) >= 0:
        fin = debut + int.from_bytes(contenu[debut + 8:debut + 16], "big")
        g = eccodes.codes_new_from_message(contenu[debut:fin])
        cle = lambda c: eccodes.codes_get(g, c)
        ni, nj = cle("Ni"), cle("Nj")
        lat = np.linspace(cle("latitudeOfFirstGridPointInDegrees"), cle("latitudeOfLastGridPointInDegrees"), nj)
        v = eccodes.codes_get_values(g).reshape(nj, ni)[int(np.argmin(np.abs(lat - 60)))]
        r.append((cle("perturbationNumber") if eccodes.codes_is_defined(g, "perturbationNumber") else 0, round(float(v.mean()), 2)))
        eccodes.codes_release(g)
        debut = fin
    return r


def octets(url, echeances):
    """{échéance: tranche d'octets} du vent zonal à 10 hPa d'après l'index."""
    l, r = cep.lire(url + ".idx", essais=4).decode().splitlines(), {}
    for i, x in enumerate(l):
        c = x.split(":")
        if c[3] == "UGRD" and c[4] == "10 mb" and c[5].endswith("hour fcst") and int(c[5].split()[0]) in echeances:
            r[int(c[5].split()[0])] = f"{c[1]}-{int(l[i + 1].split(':')[1]) - 1 if i + 1 < len(l) else ''}"
    return r


def gefs(jour):
    def un(x):
        m, e = x
        url = prevoir.GEFS.format(j=jour, m=m, e=e)
        return m[-2:], e, moyennes(cep.lire(url, octets(url, {e})[e], 4))[0][1]
    with ThreadPoolExecutor(24) as groupe:
        return list(groupe.map(un, [(m, e) for m in ("gec00", *(f"gep{n:02d}" for n in range(1, 31))) for e in ECHEANCES["gefs"]]))


def geps(jour):
    with ThreadPoolExecutor(12) as groupe:
        lus = groupe.map(lambda e: (e, moyennes(cep.lire(GEPS.format(j=jour, e=e), essais=4))), ECHEANCES["geps"])
        return [(f"{n:02d}", e, v) for e, x in lus for n, v in x]


def rejeu(x):
    jour, m = x
    try:
        r = []
        for p, v in (("1-10", "ugrd_pres_abv700mb"), ("10-35", "ugrd_pres")):
            url = REJEU.format(j=jour, m=m, p=p, v=v)
            r += [(m[-2:], e, moyennes(cep.lire(url, o, 4))[0][1]) for e, o in octets(url, set(ECHEANCES["gefs"])).items()]
        return [(f"{jour:%Y-%m-%d}", *l) for l in r]
    except (OSError, ValueError) as e:
        print(f"{jour:%Y-%m-%d} {m} : {type(e).__name__} {e}", file=sys.stderr, flush=True)
        return []


def etat(jour):
    """Vent observé d'après l'état de départ (3 h) du rejeu du jour."""
    try:
        url = REJEU.format(j=jour, m="c00", p="1-10", v="ugrd_pres_abv700mb")
        return f"{jour:%Y-%m-%d}", moyennes(cep.lire(url, octets(url, {3})[3], 4))[0][1]
    except (OSError, ValueError, KeyError, IndexError) as e:
        print(f"{jour:%Y-%m-%d} : {type(e).__name__} {e}", file=sys.stderr, flush=True)
        return None


def garder(modele, jour):
    fichier = DOSSIER / modele / f"{jour:%Y-%m-%d}.csv"
    if fichier.exists():
        return True
    try:
        t = pd.DataFrame({"gefs": gefs, "geps": geps}[modele](jour), columns=["membre", "echeance", "vent"])
    except (OSError, ValueError, KeyError) as e:
        print(f"{modele} {jour:%Y-%m-%d} : {type(e).__name__} {e}", file=sys.stderr, flush=True)
        return False
    t["date"] = (jour + pd.to_timedelta(t["echeance"], unit="h")).dt.strftime("%Y-%m-%d")
    fichier.parent.mkdir(parents=True, exist_ok=True)
    t[["date", "membre", "vent"]].to_csv(fichier, index=False)
    print(f"{modele} : {jour:%Y-%m-%d}, {t['membre'].nunique()} scénarios jusqu'au {t['date'].max()}", flush=True)
    return True


def main(mode=None):
    aujourdhui = pd.Timestamp(datetime.now(timezone.utc).date())
    if mode == "reference":
        jours = [j for j in pd.date_range("2000-11-01", "2019-12-31") if j.month in (11, 12, 1, 2, 3)]
        with ThreadPoolExecutor(24) as groupe:
            t = pd.DataFrame([x for x in groupe.map(etat, jours) if x], columns=["date", "vent"])
        DOSSIER.mkdir(parents=True, exist_ok=True)
        t.to_csv(DOSSIER / "reference.csv", index=False)
        print("référence", len(t), "jours sur", len(jours))
        return 0
    if mode == "rejeux":
        sortie = DOSSIER / "gefs_rejeux.csv"
        # les calculs longs ont lieu une fois par semaine : on demande tous les jours de semaine et on garde ceux qui existent
        jours = [j for j in pd.date_range("2000-11-01", "2019-12-31") if j.month in (11, 12, 1, 2) and j.dayofweek == 2]
        with ThreadPoolExecutor(24) as groupe:
            r = [l for x in groupe.map(rejeu, [(j, m) for j in jours for m in ("c00", *(f"p{n:02d}" for n in range(1, 11)))]) for l in x]
        sortie.parent.mkdir(parents=True, exist_ok=True)
        t = pd.DataFrame(r, columns=["depart", "membre", "echeance", "vent"])
        t["echeance"] //= 24
        t.to_csv(sortie, index=False)
        print("rejeux", t["depart"].nunique(), "départs", t.groupby("depart")["membre"].nunique().median(), "scénarios, jusqu'à", t["echeance"].max(), "jours")
        return 0
    jeudi = aujourdhui - pd.Timedelta(days=(aujourdhui.dayofweek - 3) % 7)
    ok = garder("gefs", aujourdhui) or garder("gefs", aujourdhui - pd.Timedelta(days=1))
    return 0 if (garder("geps", jeudi) or garder("geps", jeudi - pd.Timedelta(days=7))) and ok else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
