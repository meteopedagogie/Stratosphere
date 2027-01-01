"""Les anomalies anticycloniques et dépressionnaires, de 30 km d'altitude jusqu'à 5 km : cartes d'altitude prévues à 10, 50, 100 et 500 hPa.

Moyennes sur 5 jours de chaque scénario : IFS, AIFS, GEFS et GEPS jusqu'à 15 jours ; ensuite GEFS du jour, GEPS du jeudi et IFS de la base S2S, jusqu'à 35 jours.
Écrit data/trajet/<modèle>/<date>.npz : moyenne des scénarios (dizaines de m) par période et par niveau ; centre et découpage du vortex dans chaque scénario.
Usage : trajet.py                  tous les modèles sauf la base S2S
        trajet.py s2s              IFS de la base S2S (clé CDSAPI_KEY)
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

DOSSIER = DONNEES / "trajet"
NIVEAUX = (10, 50, 100, 500)
LAT, LON = np.arange(90, 20, -3), np.arange(0, 360, 6)
DEBUTS = (1, 6, 11, 16, 21, 26, 31)
COURT, LONG = range(1, 16), range(16, 36)
DEPLACE, SCINDE = 66, 0.3  # centre du vortex au sud de 66°N ; deuxième morceau d'au moins 30 % du premier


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
# modèle : (lecture, jours voulus à partir d'aujourd'hui, échéance maximale en jours, date du calcul)
MODELES = {"cep": (lire_cep, COURT, 15, None), "aifs": (lambda j, e, g: lire_cep(j, e, g, "aifs-ens", "pf", "z", 1 / 9.80665), COURT, 15, None), "gefs": (lire_gefs, COURT, 16, None),
           "geps": (lire_geps, COURT, 16, None), "gefs_long": (lire_gefs, LONG, 35, None), "geps_long": (lire_geps, LONG, 39, jeudi)}
COURTS, LONGS = ("cep", "aifs", "gefs", "geps"), ("s2s", "gefs_long", "geps_long")
BORD = indices.BORD


def morceaux(z):
    """Aires des morceaux du vortex (air plus bas que son bord, au nord de 36°N), de la plus grande à la plus petite."""
    dedans = (z < BORD) & (LAT[:, None] >= 36)
    dedans[0] = dedans[0].any()
    reste, aires = {(0, 0) if i == 0 else (i, j) for i, j in zip(*np.where(dedans))}, []
    while reste:
        pile, aire = [reste.pop()], 0.0
        while pile:
            i, j = pile.pop()
            aire += np.cos(np.radians(LAT[i]))
            autour = [(1, k) for k in range(len(LON))] if i == 0 else [(0, 0) if i + a == 0 else (i + a, (j + b) % len(LON)) for a in (-1, 0, 1) for b in (-1, 0, 1)]
            for v in autour:
                if v in reste:
                    reste.remove(v)
                    pile.append(v)
        aires.append(aire)
    return sorted(aires, reverse=True)


def assembler(champs, jour):
    """champs : {(date, scénario, niveau): carte} -> (débuts des périodes, cartes [période, scénario, niveau]) ; il faut au moins 4 jours sur 5."""
    membres, debuts, z = sorted({k[1] for k in champs}), [], []
    for d in DEBUTS:
        jours = [j for i in range(5) if ((j := jour + pd.Timedelta(days=d + i)), membres[0], NIVEAUX[0]) in champs]
        if len(jours) < 4:
            continue
        q = {m: [[champs.get((j, m, n)) for j in jours] for n in NIVEAUX] for m in membres}
        complets = [np.array(v).mean(axis=1) for v in q.values() if all(c is not None for n in v for c in n)]
        if len(complets) >= 15:
            debuts.append(jour + pd.Timedelta(days=d))
            z.append(np.array(complets))
    if not debuts:
        raise ValueError("aucune période complète")
    return debuts, z


def enregistrer(modele, jour, calcul, debuts, z):
    n = min(len(q) for q in z)
    g = np.array([[(*indices.geometrie(c, LAT, LON)[:2], (a := [*morceaux(c), 0, 0])[1] / max(a[0], 1e-9)) for c in q[:n, 0]] for q in z], dtype="float32")
    f = DOSSIER / modele / f"{jour:%Y-%m-%d}.npz"
    f.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(f, calcul=int(f"{calcul:%Y%m%d}"), debuts=[int(f"{d:%Y%m%d}") for d in debuts], z=np.array([q.mean(0) / 10 for q in z]).round().astype("int16"), vortex=g)
    print(modele, f"calcul du {calcul:%Y-%m-%d}", n, "scénarios, périodes du", [f"{d:%d/%m}" for d in debuts], flush=True)


def telecharger(modele, jour, depart):
    lecture, jours, limite, _ = MODELES[modele]
    champs = {}
    with ThreadPoolExecutor(24) as groupe:
        for j in jours:
            e = (jour - depart).days + j
            if e <= limite:
                for m, n, c in lecture(depart, 24 * e, groupe):
                    champs[jour + pd.Timedelta(days=j), m, n] = c
    enregistrer(modele, jour, depart, *assembler(champs, jour))


def s2s(jour):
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
    enregistrer("s2s", jour, depart, *assembler(champs, jour))


def normales(debut):
    """Normale ERA5 (1979-2022, ramenée au climat actuel) de la période de 5 jours qui commence ce jour : [niveau, latitude, longitude]."""
    c = np.load(DOSSIER / "normale.npz")
    j = pd.date_range(debut, periods=5)
    a = 2 * np.pi * ((j.dayofyear.values + 60) % 366) / 366
    x = np.array([np.ones(5), (j.year + j.dayofyear / 366 - 2010) / 10, *(f(k * a) for k in (1, 2, 3) for f in (np.cos, np.sin))]).mean(1)
    return np.array([np.tensordot(x, c[f"z{n}"], 1) for n in NIVEAUX])


def lieu(lat, lon):
    """Région survolée, avec son article."""
    if lat >= 84:
        return "le pôle"
    lon = (lon + 180) % 360 - 180
    for limite, nom in ((-168, "le détroit de Béring"), (-140, "l’Alaska"), (-60, "le Canada"), (-20, "le Groenland"), (5, "la mer de Norvège"), (40, "la Scandinavie"), (90, "l’Oural"), (150, "la Sibérie"), (181, "le détroit de Béring")):
        if lon < limite:
            return nom


def centres(ecart):
    """((lat, lon, valeur) de l'anomalie anticyclonique la plus forte, puis de la dépressionnaire), au nord de 45°N."""
    q = ecart[LAT >= 45]
    return [(int(LAT[i]), int(LON[j]), float(q[i, j])) for i, j in (np.unravel_index(f(q), q.shape) for f in (np.argmax, np.argmin))]


def resumer(jour):
    """Une entrée par période : cartes [niveau] (altitude et écart à la normale), modèles à parts égales, et part des scénarios où le vortex est déplacé ou scindé."""
    lus = {}
    for m in (*COURTS, *LONGS):
        f = sorted((DOSSIER / m).glob("*.npz"))
        if f and 0 <= (jour - pd.Timestamp(f[-1].stem)).days <= 2:
            with np.load(f[-1]) as c:
                lus[m] = {k: c[k] for k in c}
    r = []
    for d in DEBUTS:
        debut, z, v, n = jour + pd.Timedelta(days=d), [], [], 0
        for m in COURTS if d < LONG[0] else LONGS:
            for i, x in enumerate(lus[m]["debuts"] if m in lus else ()):
                if abs((pd.Timestamp(str(x)) - debut).days) <= 1 and len(z) == n:
                    z.append(lus[m]["z"][i] * 10.0 - normales(pd.Timestamp(str(x))))
                    v.append(lus[m]["vortex"][i])
            n = len(z)
        if n < 2:
            continue
        ecart = np.mean(z, axis=0)
        part = lambda f: round(100 * float(np.mean([f(q).mean() for q in v])))
        r.append({"debut": debut, "fin": debut + pd.Timedelta(days=4), "modeles": n, "ecart": ecart, "z": ecart + normales(debut), "deplace": part(lambda q: q[:, 0] < DEPLACE), "scinde": part(lambda q: q[:, 2] > SCINDE)})
    return r


def main(mode=None):
    jour, ok = pd.Timestamp(datetime.now(timezone.utc).date()), True
    if mode == "s2s":
        s2s(jour)
        return 0
    for m, (_, _, _, calcul) in MODELES.items():
        if (DOSSIER / m / f"{jour:%Y-%m-%d}.npz").exists():
            continue
        for depart in [calcul(jour), calcul(jour) - pd.Timedelta(days=7)] if calcul else [jour, jour - pd.Timedelta(days=1)]:
            try:
                telecharger(m, jour, depart)
                break
            except (OSError, ValueError, KeyError) as e:
                print(m, depart.date(), type(e).__name__, e, file=sys.stderr, flush=True)
        else:
            ok = False
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
