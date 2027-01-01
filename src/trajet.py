"""Les anomalies anticycloniques et dépressionnaires, de 30 km d'altitude jusqu'à 5 km : cartes d'altitude prévues à 10, 50, 100 et 500 hPa.

Moyennes sur 5 jours de chaque scénario : IFS, AIFS, GEFS et GEPS jusqu'à 15 jours ; ensuite GEFS du jour, GEPS du jeudi et IFS de la base S2S, jusqu'à 35 jours.
Usage : trajet.py                  tous les modèles sauf la base S2S
        trajet.py s2s              IFS de la base S2S (clé CDSAPI_KEY)
        trajet.py MODELE DOSSIER   un seul modèle, enregistré dans DOSSIER
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import cep
import gfs
import prevoir
from observer import DONNEES

DOSSIER = DONNEES / "trajet"
NIVEAUX = (10, 50, 100, 500)
LAT, LON = np.arange(90, 20, -3), np.arange(0, 360, 6)
DEBUTS = (1, 6, 11, 16, 21, 26, 31)
COURT, LONG = range(1, 16), range(16, 36)


def reduire(champ):
    return champ[np.ix_(90 - LAT, LON)]


def lire_cep(jour, e, groupe, dossier="ifs", suffixe="ef", parametre="gh", facteur=1.0):
    for i, serveur in enumerate(cep.SERVEURS):
        try:
            base = f"{serveur}{jour:%Y%m%d}/00z/{dossier}/0p25/enfo/{jour:%Y%m%d}000000-{e}h-enfo-{suffixe}"
            index = [json.loads(l) for l in cep.lire(base + ".index", essais=3).decode().splitlines()]
            v = [m for m in index if m["param"] == parametre and m["type"] == "pf" and m.get("levelist") in {str(n) for n in NIVEAUX}]
            return list(groupe.map(lambda m: (f"{int(m['number']):02d}", int(m["levelist"]), reduire(prevoir.decoder(cep.lire(base + ".grib2", f"{m['_offset']}-{m['_offset'] + m['_length'] - 1}", 4))) * facteur), v))
        except (OSError, ValueError, KeyError):
            if i == len(cep.SERVEURS) - 1:
                raise


def lire_gefs(jour, e, groupe):
    def un(m):
        url = prevoir.GEFS.format(j=jour, m=m, e=e)
        o = gfs.tranches(cep.lire(url + ".idx", essais=3).decode(), {f":HGT:{n} mb:": n for n in NIVEAUX})
        return [(m[-2:], n, reduire(prevoir.decoder(cep.lire(url, x, 4)))) for n, x in o.items()]
    return [x for l in groupe.map(un, ["gec00", *(f"gep{n:02d}" for n in range(1, 31))]) for x in l]


def lire_geps(jour, e, groupe):
    import eccodes

    def un(n):
        grib, r, debut = cep.lire(prevoir.GEPS.format(j=jour, e=e, c=f"HGT_ISBL_{n:04d}"), essais=4), [], 0
        while (debut := grib.find(b"GRIB", debut)) >= 0:
            fin = debut + int.from_bytes(grib[debut + 8:debut + 16], "big")
            g = eccodes.codes_new_from_message(grib[debut:fin])
            r.append((f"{eccodes.codes_get(g, 'perturbationNumber'):02d}", n, reduire(prevoir.regrouper(g))))
            eccodes.codes_release(g)
            debut = fin
        return r
    return [x for l in groupe.map(un, NIVEAUX) for x in l]


jeudi = lambda j: j - pd.Timedelta(days=(j.dayofweek - 3) % 7)
# modèle : (lecture, jours couverts à partir d'aujourd'hui, date du calcul)
MODELES = {"cep": (lire_cep, COURT, None), "aifs": (lambda j, e, g: lire_cep(j, e, g, "aifs-ens", "pf", "z", 1 / 9.80665), COURT, None), "gefs": (lire_gefs, (*COURT, *LONG), None),
           "geps": (lire_geps, COURT, None), "geps_long": (lire_geps, LONG, jeudi)}


def assembler(champs, jour):
    """champs : {(date, scénario, niveau): carte}. -> (débuts de période, scénarios, moyennes sur 5 jours) ; une période ou un scénario incomplet est écarté."""
    membres, periodes, z = sorted({k[1] for k in champs}), [], []
    for d in DEBUTS:
        jours = [jour + pd.Timedelta(days=d + i) for i in range(5)]
        q = [[[champs.get((j, m, n)) for j in jours] for n in NIVEAUX] for m in membres]
        if all(c is not None for m in q for n in m for c in n):
            periodes.append(d)
            z.append(np.array(q).mean(axis=2))
    if not periodes:
        raise ValueError("aucune période complète")
    return np.array(periodes), np.array(membres), np.array(z).round().astype("int16")


def telecharger(modele, jour, dossier):
    lecture, jours, calcul = MODELES[modele]
    depart = calcul(jour) if calcul else jour
    champs = {}
    with ThreadPoolExecutor(24) as groupe:
        for j in jours:
            e = (jour - depart).days + j
            for m, n, c in lecture(depart, 24 * e, groupe):
                champs[jour + pd.Timedelta(days=j), m, n] = c
    p, m, z = assembler(champs, jour)
    dossier.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(dossier / f"trajet_{modele}.npz", jour=f"{jour:%Y-%m-%d}", calcul=f"{depart:%Y-%m-%d}", periodes=p, membres=m, z=z)
    print(modele, f"calcul du {depart:%Y-%m-%d}", z.shape, "périodes", p, flush=True)


def s2s(jour, dossier):
    """IFS de la base S2S (100 scénarios) : mêmes cartes, du 16e au 35e jour."""
    import eccodes
    import multimodele as M
    M.BASE = {"level_type": "pressure", "variable": ["geopotential_height"], "level_value": [f"{n}_hpa" for n in NIVEAUX]}
    M.ZONE = [90, -180, 19.5, 180]
    choix = {"origin": "ecmwf", "forecast_type": "perturbed_forecast"}
    depart = None
    for a in (str(jour.year), str(jour.year - 1)):
        for m in sorted(M.permis("s2s-forecasts", **choix, year=[a]).get("month", []), reverse=True):
            if (q := M.permis("s2s-forecasts", **choix, year=[a], month=[m]).get("day", [])):
                depart = pd.Timestamp(f"{a}-{m}-{max(q)}")
                break
        if depart is not None:
            break
    p = M.permis("s2s-forecasts", **choix, year=[f"{depart:%Y}"], month=[f"{depart:%m}"], day=[f"{depart:%d}"])
    retard, champs = (jour - depart).days, {}

    def lire(fichier):
        with open(fichier, "rb") as f:
            while (g := eccodes.codes_grib_new_from_file(f)) is not None:
                cle = lambda c: eccodes.codes_get(g, c)
                ni, nj = cle("Ni"), cle("Nj")
                lat = np.linspace(cle("latitudeOfFirstGridPointInDegrees"), cle("latitudeOfLastGridPointInDegrees"), nj)
                lon = (cle("longitudeOfFirstGridPointInDegrees") + np.arange(ni) * 360 / ni) % 360
                v = eccodes.codes_get_values(g).reshape(nj, ni)
                i, k = [int(np.argmin(abs(lat - x))) for x in LAT], [int(np.argmin(abs(lon - x))) for x in LON]
                champs[depart + pd.Timedelta(hours=int(cle("endStep"))), f"{int(cle('number')):02d}", int(cle("level"))] = v[np.ix_(i, k)]
                eccodes.codes_release(g)
    M.lire = lire
    M.demander("s2s-forecasts", {**choix, "year": [f"{depart:%Y}"], "month": [f"{depart:%m}"], "day": [f"{depart:%d}"], "time": p["time"][:1],
                                 "leadtime_hour": [str(24 * (retard + j)) for j in LONG if 24 * (retard + j) <= 1104]}, "/tmp/trajet.grib")
    q, m, z = assembler(champs, jour)
    dossier.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(dossier / "trajet_s2s.npz", jour=f"{jour:%Y-%m-%d}", calcul=f"{depart:%Y-%m-%d}", periodes=q, membres=m, z=z)
    print("s2s", f"calcul du {depart:%Y-%m-%d}", z.shape, "périodes", q, flush=True)


def main(mode=None, dossier=None):
    jour, dossier = pd.Timestamp(datetime.now(timezone.utc).date()), Path(dossier) if dossier else DOSSIER / "brut"
    if mode == "s2s":
        s2s(jour, dossier)
        return 0
    ok = True
    for m in [mode] if mode else MODELES:
        for j in (jour, jour - pd.Timedelta(days=1)):
            try:
                telecharger(m, j, dossier)
                break
            except (OSError, ValueError, KeyError) as e:
                print(m, j.date(), type(e).__name__, e, file=sys.stderr, flush=True)
        else:
            ok = False
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
