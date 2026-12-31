"""Blocages nordiques à 500 hPa : part de chaque secteur bloquée, et carte des crêtes et des creux.

Un point est bloqué quand le gradient d'altitude s'inverse à son sud et qu'un fort courant d'ouest
subsiste à son nord (critère de Tibaldi et Molteni, étendu à chaque latitude). Aucune normale n'est nécessaire.
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

import numpy as np
import pandas as pd

import cep
import gem
import gfs
import indices
from observer import CARTES, CYCLES, DEBUT, DONNEES, jusqu_au_complet, lire_table, noms_presents, premier_jour

LECTEURS = {"cep": (cep.analyse, cep.Z500), "gfs": (gfs.analyse, gfs.Z500), "gem": (gem.analyse, gem.Z500)}
SERIE = DONNEES / "blocages.csv"
SECTEURS = {"scandinavie": (0, 40), "oural": (40, 90), "pacifique": (180, 240)}  # degrés est
NOMS = {"scandinavie": "Scandinavie", "oural": "Oural", "pacifique": "Alaska et Pacifique Nord-Est"}
COURTS = {**NOMS, "pacifique": "Alaska"}
SUD, NORD, PAS = 50, 75, 15
JOURS_CARTE = 3
SEUIL = 20  # % du secteur : blocage net ; limité à partir de la moitié


def points_bloques(z, latitudes):
    """Masque des points bloqués ; toujours faux hors de 35-75°N."""
    r, position = np.zeros(z.shape, bool), {round(l): i for i, l in enumerate(latitudes)}
    for lat in range(35, 76):
        i, n, s = position[lat], position[lat + PAS], position[lat - PAS]
        r[i] = ((z[i] - z[s]) / PAS > 0) & ((z[n] - z[i]) / PAS < -10)
    return r


def ondes(z):
    """Écart à la moyenne du cercle de latitude : crêtes positives, creux négatifs."""
    return z - z.mean(axis=1, keepdims=True)


def cretes(z, latitudes, longitudes):
    """{crete_<zone>: écart moyen (m) à la moyenne du cercle de latitude, 50-70°N} : crête si positif, creux si négatif."""
    zone = (latitudes >= 50) & (latitudes <= 70)
    par_longitude = np.average(ondes(z)[zone], axis=0, weights=np.cos(np.radians(latitudes[zone])))
    return {f"crete_{n}": float(par_longitude[(longitudes >= o) & (longitudes < e)].mean()) for n, (o, e) in indices.ZONES.items()}


def part_bloquee(masque, latitudes, longitudes):
    """{secteur: % de la surface bloquée entre 50 et 75°N}."""
    poids = np.cos(np.radians(latitudes))[:, None] * np.ones(len(longitudes))
    zone = ((latitudes >= SUD) & (latitudes <= NORD))[:, None]
    r = {}
    for nom, (ouest, est) in SECTEURS.items():
        p = poids * (zone & (longitudes >= ouest) & (longitudes <= est))
        r[nom] = 100 * float((masque * p).sum() / p.sum())
    return r


def un_jour(nom, jour):
    analyse, champs = LECTEURS[nom]
    try:
        z = np.mean([analyse(jour, h, champs)["z500"] for h in CYCLES[nom]], axis=0)
    except (OSError, ValueError) as e:
        print(f"blocages {nom} {jour:%Y-%m-%d} : {type(e).__name__} {e}", file=sys.stderr)
        return None
    return pd.Series(part_bloquee(points_bloques(z, cep.LATITUDES), cep.LATITUDES, cep.LONGITUDES) | cretes(z, cep.LATITUDES, cep.LONGITUDES)).round(1), z


def lire_cartes(nom):
    fichier = CARTES / f"{nom}_z500.npz"
    if not fichier.exists():
        return {}
    with np.load(fichier) as f:
        return {pd.Timestamp(str(d)): z.astype(float) for d, z in zip(f["dates"], f["z"])}


def mettre_a_jour(nom, debut, hier):
    fichier, cartes = CARTES / f"{nom}_blocages.csv", lire_cartes(nom)
    debut = premier_jour(nom, debut, hier)
    serie = lire_table(fichier)
    manquants = [j for j in pd.date_range(debut, hier) if j not in serie.index or not np.isfinite(serie.loc[j].get("crete_oural", np.nan))]
    with ThreadPoolExecutor(6) as groupe:
        lus = {j: r for j, r in zip(manquants, groupe.map(lambda j: un_jour(nom, j), manquants)) if r}
    if lus:
        nouveaux = pd.DataFrame({j: r for j, (r, _) in lus.items()}).T
        serie = pd.concat([serie.drop(index=nouveaux.index, errors="ignore"), nouveaux]).sort_index()
        serie.to_csv(fichier, date_format="%Y-%m-%d", index_label="date")
        cartes.update({j: z for j, (_, z) in lus.items()})
        gardes = sorted(cartes)[-JOURS_CARTE:]
        np.savez_compressed(CARTES / f"{nom}_z500.npz", dates=[f"{j:%Y-%m-%d}" for j in gardes],
                            z=np.round([cartes[j] for j in gardes]).astype("int16"))
    print(f"blocages {nom} : {len(lus)} jours lus")
    return len(serie) > 0 and (hier - serie.index[-1]).days <= 1


def lire_serie():
    t = lire_table(SERIE)
    return jusqu_au_complet(t) if len(t) else t


def titre(serie):
    """Secteur le plus bloqué du dernier jour, et sens de l'évolution."""
    d = serie[list(SECTEURS)].iloc[-1]
    if d.max() < SEUIL / 2:
        return "Pas de blocage nordique marqué"
    if d.max() < SEUIL:
        return f"Blocage limité : {COURTS[d.idxmax()]}"
    return {"scandinavie": "Blocage sur la Scandinavie", "oural": "Blocage sur l’Oural", "pacifique": "Blocage vers l’Alaska"}[d.idxmax()]


def lire_carte(jour):
    """Altitude à 500 hPa, moyenne des sources qui ont ce jour ; None si aucune."""
    champs = [c[jour] for c in map(lire_cartes, LECTEURS) if jour in c]
    return np.mean(champs, axis=0) if champs else None


def main(debut=DEBUT):
    hier = pd.Timestamp(datetime.now(timezone.utc).date()) - pd.Timedelta(days=1)
    a_jour = [mettre_a_jour(nom, debut, hier) for nom in LECTEURS]
    tables = {n: t for n in LECTEURS if len(t := lire_table(CARTES / f"{n}_blocages.csv"))}
    tout = pd.concat(tables.values()).groupby(level=0)
    tout.mean().round(1).assign(sources=tout.size(), noms=noms_presents(tables)).to_csv(SERIE, date_format="%Y-%m-%d", index_label="date")
    for nom in [n for n in tables if n != "cep" and "cep" in tables]:
        e = (tables[nom] - tables["cep"]).abs().mean(numeric_only=True)
        print(f"écart {nom} - cep : " + ", ".join(f"{i} {e[i]:.1f}" for i in SECTEURS) + " points")
    return 0 if all(a_jour) else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
