"""Température à 10 hPa (30 km) autour du pôle, moyenne 60-90°N, prévue pour chaque scénario.

IFS, AIFS, GEFS et GEPS jusqu'à 15 jours ; ensuite GEFS, GEPS du jeudi et IFS de la base S2S. Écrit data/temperature/<modèle>/<date du calcul>.csv (date, membre, t en °C).
Usage : temperature.py        tous les modèles sauf la base S2S
        temperature.py s2s    IFS de la base S2S (clé CDSAPI_KEY)
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

import numpy as np
import pandas as pd

import cep
import gfs
import indices
import prevoir
from observer import DONNEES
from trajet import jeudi

DOSSIER = DONNEES / "temperature"
calotte = lambda champ: round(float(indices.moyenne_calotte(champ, cep.LATITUDES)) - 273.15, 2)


def lire_cep(jour, e, groupe, dossier="ifs", suffixe="ef"):
    for i, serveur in enumerate(cep.SERVEURS):
        try:
            base = f"{serveur}{jour:%Y%m%d}/00z/{dossier}/0p25/enfo/{jour:%Y%m%d}000000-{e}h-enfo-{suffixe}"
            index = [json.loads(l) for l in cep.lire(base + ".index", essais=3).decode().splitlines()]
            v = [m for m in index if m["param"] == "t" and m["type"] == "pf" and m.get("levelist") == "10"]
            return list(groupe.map(lambda m: (f"{int(m['number']):02d}", calotte(prevoir.decoder(cep.lire(base + ".grib2", f"{m['_offset']}-{m['_offset'] + m['_length'] - 1}", 4)))), v))
        except (OSError, ValueError, KeyError):
            if i == len(cep.SERVEURS) - 1:
                raise


def lire_gefs(jour, e, groupe):
    def un(m):
        url = prevoir.GEFS.format(j=jour, m=m, e=e)
        return m[-2:], calotte(prevoir.decoder(cep.lire(url, gfs.tranches(cep.lire(url + ".idx", essais=3).decode(), {":TMP:10 mb:": "t"})["t"], 4)))
    return list(groupe.map(un, ["gec00", *(f"gep{n:02d}" for n in range(1, 31))]))


def lire_geps(jour, e, groupe):
    import eccodes
    grib, r, debut = cep.lire(prevoir.GEPS.format(j=jour, e=e, c="TMP_ISBL_0010"), essais=4), [], 0
    while (debut := grib.find(b"GRIB", debut)) >= 0:
        fin = debut + int.from_bytes(grib[debut + 8:debut + 16], "big")
        g = eccodes.codes_new_from_message(grib[debut:fin])
        r.append((f"{eccodes.codes_get(g, 'perturbationNumber'):02d}", calotte(prevoir.regrouper(g))))
        eccodes.codes_release(g)
        debut = fin
    return r


# modèle : (lecture, échéances en jours, scénarios au minimum, date du calcul)
MODELES = {"cep": (lire_cep, range(1, 16), 40, None), "aifs": (lambda j, e, g: lire_cep(j, e, g, "aifs-ens", "pf"), range(1, 16), 40, None), "gefs": (lire_gefs, range(1, 36), 25, None),
           "geps": (lire_geps, range(1, 17), 17, None), "geps_long": (lire_geps, range(1, 40), 17, jeudi)}


def garder(modele, jour):
    fichier = DOSSIER / modele / f"{jour:%Y-%m-%d}.csv"
    if fichier.exists():
        return True
    lecture, jours, minimum, _ = MODELES[modele]
    try:
        with ThreadPoolExecutor(24) as groupe:
            t = pd.DataFrame([(f"{jour + pd.Timedelta(days=j):%Y-%m-%d}", m, v) for j in jours for m, v in lecture(jour, 24 * j, groupe)], columns=["date", "membre", "t"])
        if len(t) == 0 or t.groupby("date").size().min() < minimum:
            raise ValueError("trop peu de scénarios")
    except (OSError, ValueError, KeyError) as e:
        print(modele, jour.date(), type(e).__name__, e, file=sys.stderr, flush=True)
        return False
    fichier.parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(fichier, index=False)
    print(modele, jour.date(), t["membre"].nunique(), "scénarios jusqu'au", t["date"].max(), flush=True)
    return True


def s2s():
    import eccodes
    import multimodele as M

    def lire(fichier):
        r = []
        with open(fichier, "rb") as f:
            while (g := eccodes.codes_grib_new_from_file(f)) is not None:
                cle = lambda c: eccodes.codes_get(g, c)
                lat = np.linspace(cle("latitudeOfFirstGridPointInDegrees"), cle("latitudeOfLastGridPointInDegrees"), cle("Nj"))
                v = eccodes.codes_get_values(g).reshape(cle("Nj"), cle("Ni")).mean(1)
                r.append((str(cle("dataDate")), int(cle("endStep")) // 24, int(cle("number")), round(float(np.average(v, weights=np.cos(np.radians(lat)).clip(0))) - 273.15, 2)))
                eccodes.codes_release(g)
        return pd.DataFrame(r, columns=["depart", "echeance", "membre", "t"])
    M.BASE = {"level_type": "pressure", "variable": ["temperature"], "level_value": ["10_hpa"]}
    M.ZONE, M.lire, M.CENTRES, M.COLONNES = [90, -180, 60, 180], lire, {"ecmwf": 1}, ["date", "membre", "t"]
    M.reel(DOSSIER)


CENTRES = {"IFS": ("cep", "ecmwf"), "AIFS": ("aifs",), "NOAA": ("gefs",), "Canada": ("geps", "geps_long")}


def resumer(jour, derniere):
    """(table quotidienne de la synthèse : p10, mediane, p90, modeles ; {modèle: médiane par date}) après la dernière observation, modèles à parts égales ; None s'il manque des modèles."""
    lus = {}
    for centre, dossiers in CENTRES.items():
        for d in dossiers:  # la prévision courte d'abord, puis la longue prend le relais
            f = sorted((DOSSIER / d).glob("*.csv"))
            if f and (jour - pd.Timestamp(f[-1].stem)).days <= (8 if d in ("ecmwf", "geps_long") else 2):
                t = pd.read_csv(f[-1], parse_dates=["date"]).pivot(index="date", columns="membre", values="t")
                t = t[t.index > derniere]
                lus.setdefault(centre, {}).update({j: v.dropna().values for j, v in t.iterrows() if j not in lus.get(centre, {})})
    r = []
    for j in pd.date_range(derniere + pd.Timedelta(days=1), periods=40):
        x = [q[j] for q in lus.values() if j in q]
        if len(x) < 3:
            break
        v, p = np.concatenate(x), np.concatenate([np.full(len(q), 1 / len(q) / len(x)) for q in x])
        i = np.argsort(v)
        r.append((j, *np.interp([.1, .5, .9], np.cumsum(p[i]) - p[i] / 2, v[i]), len(x)))
    if len(r) < 10:
        return None
    return pd.DataFrame(r, columns=["date", "p10", "mediane", "p90", "modeles"]).set_index("date"), {c: pd.Series({j: float(np.median(v)) for j, v in q.items()}) for c, q in lus.items()}


def evolution(t, actuelle):
    """(creux, date, sommet, date) de la médiane prévue : la plus forte hausse entre un creux et un sommet qui le suit."""
    m = pd.concat([pd.Series({t.index[0] - pd.Timedelta(days=1): actuelle}), t["mediane"]])
    creux = m.cummin()
    fin = (m - creux).idxmax()
    debut = m[:fin].idxmin()
    return float(m[debut]), debut, float(m[fin]), fin


def main(mode=None):
    if mode == "s2s":
        s2s()
        return 0
    a, ok = pd.Timestamp(datetime.now(timezone.utc).date()), True
    for m, (_, _, _, calcul) in MODELES.items():
        j, recul = (calcul(a), 7) if calcul else (a, 1)
        ok &= garder(m, j) or garder(m, j - pd.Timedelta(days=recul))
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
