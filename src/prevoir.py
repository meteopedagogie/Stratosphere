"""Prévisions d'ensemble de la chaîne : blocages à 500 hPa, flux de chaleur à 100 hPa, vent à 10 hPa et 60°N.

Un relevé par jour à 12 UTC, jusqu'à 14 jours, pour chaque scénario du CEPMMT (IFS, 50 ; AIFS,
fondé sur l'intelligence artificielle, 50), de la NOAA (GEFS, 31) et du Canada (GEPS, 21).
Écrit data/previsions/<modèle>/<date du calcul>.csv ; ces fichiers sont gardés pour noter les prévisions.
"""
import json
import sys
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

import numpy as np
import pandas as pd

import blocages
import cep
import indices
from observer import DONNEES

DOSSIER = DONNEES / "previsions"
ECHEANCES = range(12, 349, 24)
CHAMPS = {("u", "10"): "u10", ("v", "100"): "v100", ("t", "100"): "t100", ("gh", "500"): "z500"}
CHAMPS_AIFS = {("u", "10"): "u10", ("v", "100"): "v100", ("t", "100"): "t100", ("z", "500"): "z500"}  # z : géopotentiel
CHAMPS_GEPS = {"UGRD_ISBL_0010": "u10", "VGRD_ISBL_0100": "v100", "TMP_ISBL_0100": "t100", "HGT_ISBL_0500": "z500"}
GEPS = "https://dd.weather.gc.ca/{j:%Y%m%d}/WXO-DD/ensemble/geps/grib2/raw/00/{e:03d}/CMC_geps-raw_{c}_latlon0p5x0p5_{j:%Y%m%d}00_P{e:03d}_allmbrs.grib2"
CHAMPS_GEFS = {":UGRD:10 mb:": "u10", ":VGRD:100 mb:": "v100", ":TMP:100 mb:": "t100", ":HGT:500 mb:": "z500"}
GEFS = "https://noaa-gefs-pds.s3.amazonaws.com/gefs.{j:%Y%m%d}/00/atmos/pgrb2ap5/{m}.t00z.pgrb2a.0p50.f{e:03d}"
MEMBRES_MIN = {"cep": 40, "aifs": 40, "gefs": 25, "geps": 17}  # en dessous, la prévision du jour n'est pas gardée


def decoder(grib):
    """Champ 91 x 360 (90°N à l'équateur, 0° à 359°E), depuis une grille de 0,25° ou 0,5°."""
    import eccodes
    g = eccodes.codes_new_from_message(grib)
    try:
        return regrouper(g)
    finally:
        eccodes.codes_release(g)


def regrouper(g):
    import eccodes
    ni, nj = eccodes.codes_get(g, "Ni"), eccodes.codes_get(g, "Nj")
    lat, lon = (eccodes.codes_get(g, f"{c}OfFirstGridPointInDegrees") for c in ("latitude", "longitude"))
    v = eccodes.codes_get_values(g).reshape(nj, ni)
    pas = ni // 360
    if abs(lat) != 90 or ni % 360 or nj != 180 * pas + 1:
        raise ValueError(f"grille inattendue : {ni} x {nj}, départ {lat}")
    if lat < 0:
        v = v[::-1]
    return np.roll(v, int(round((lon % 360) * pas)), axis=1)[:90 * pas + 1:pas, ::pas]


def resumer(c):
    """Indices d'un scénario à une échéance."""
    flux, ondes = indices.flux_chaleur(c["v100"], c["t100"], cep.LATITUDES)
    bloc = blocages.part_bloquee(blocages.points_bloques(c["z500"], cep.LATITUDES), cep.LATITUDES, cep.LONGITUDES)
    return {"vent": indices.moyenne_zonale(c["u10"], cep.LATITUDES), "flux": flux, "flux_onde1": ondes[0], "flux_onde2": ondes[1], **bloc}


def echeance_cep(jour, e, groupe, dossier="ifs", suffixe="ef", champs=CHAMPS):
    """{membre: indices}, sur le premier serveur qui répond."""
    for i, serveur in enumerate(cep.SERVEURS):
        try:
            base = f"{serveur}{jour:%Y%m%d}/00z/{dossier}/0p25/enfo/{jour:%Y%m%d}000000-{e}h-enfo-{suffixe}"
            index = [json.loads(l) for l in cep.lire(base + ".index", essais=3).decode().splitlines()]
            voulus = [(m["number"], champs[c], m) for m in index if (c := (m["param"], m.get("levelist"))) in champs and m["type"] == "pf"]

            def un(x):
                n, nom, m = x
                return n, nom, decoder(cep.lire(base + ".grib2", f"{m['_offset']}-{m['_offset'] + m['_length'] - 1}", 4))
            membres = defaultdict(dict)
            for n, nom, champ in groupe.map(un, voulus):
                membres[f"{int(n):02d}"][nom] = champ
            if ("z", "500") in champs:
                for c in membres.values():
                    c["z500"] = c["z500"] / 9.80665
            return {n: resumer(c) for n, c in membres.items() if len(c) == len(champs)}
        except (OSError, ValueError, KeyError) as erreur:
            if i == len(cep.SERVEURS) - 1:
                print(f"{dossier}, échéance {e} h : {type(erreur).__name__} {erreur}", file=sys.stderr)
    return {}


def echeance_gefs(jour, e, groupe):
    import gfs

    def un(m):
        url = GEFS.format(j=jour, m=m, e=e)
        try:
            octets = gfs.tranches(cep.lire(url + ".idx", essais=3).decode(), CHAMPS_GEFS)
            return m, resumer({nom: decoder(cep.lire(url, o, 4)) for nom, o in octets.items()})
        except (OSError, ValueError) as erreur:
            print(f"gefs {m}, échéance {e} h : {type(erreur).__name__} {erreur}", file=sys.stderr)
            return m, None
    return {m[-2:]: r for m, r in groupe.map(un, ["gec00", *(f"gep{n:02d}" for n in range(1, 31))]) if r}


def echeance_aifs(jour, e, groupe):
    return echeance_cep(jour, e, groupe, "aifs-ens", "pf", CHAMPS_AIFS)


def echeance_geps(jour, e, groupe):
    """Un fichier par champ, tous les scénarios à la suite."""
    import eccodes

    def un(x):
        c, nom = x
        grib, r, debut = cep.lire(GEPS.format(j=jour, e=e, c=c), essais=4), [], 0
        while (debut := grib.find(b"GRIB", debut)) >= 0:
            longueur = int.from_bytes(grib[debut + 8:debut + 16], "big")
            g = eccodes.codes_new_from_message(grib[debut:debut + longueur])
            r.append((f"{eccodes.codes_get(g, 'perturbationNumber'):02d}", nom, regrouper(g)))
            eccodes.codes_release(g)
            debut += longueur
        return r
    membres = defaultdict(dict)
    try:
        for liste in groupe.map(un, CHAMPS_GEPS.items()):
            for n, nom, champ in liste:
                membres[n][nom] = champ
    except (OSError, ValueError) as erreur:
        print(f"geps, échéance {e} h : {type(erreur).__name__} {erreur}", file=sys.stderr)
        return {}
    return {n: resumer(c) for n, c in membres.items() if len(c) == len(CHAMPS_GEPS)}


COURTS = {"cep": "CEPMMT", "aifs": "AIFS (IA)", "gefs": "NOAA", "geps": "Canada"}
MODELES = {"cep": echeance_cep, "aifs": echeance_aifs, "gefs": echeance_gefs, "geps": echeance_geps}


def calculer(modele, jour):
    lignes = []
    with ThreadPoolExecutor(20) as groupe:
        for e in ECHEANCES:
            valide = (jour + pd.Timedelta(hours=e)).normalize()
            membres = MODELES[modele](jour, e, groupe)
            if len(membres) < MEMBRES_MIN[modele]:
                raise ValueError(f"{len(membres)} scénarios à {e} h")
            lignes += [{"date": f"{valide:%Y-%m-%d}", "membre": n, **r} for n, r in sorted(membres.items())]
    return pd.DataFrame(lignes).round(2)


def lire_derniere(modele, retard_max=2, reference=None):
    """(date du calcul, table) de la dernière prévision d'un modèle, ou None si elle est trop ancienne."""
    fichiers = sorted((DOSSIER / modele).glob("*.csv"))
    if not fichiers:
        return None
    calcul = pd.Timestamp(fichiers[-1].stem)
    reference = reference or pd.Timestamp(datetime.now(timezone.utc).date())
    if (reference - calcul).days > retard_max:
        return None
    return calcul, pd.read_csv(fichiers[-1], parse_dates=["date"], dtype={"membre": str})


def reunir(reference=None):
    """({modèle: (date du calcul, table)}, table commune avec un poids par ligne : chaque modèle pèse autant)."""
    modeles = {m: r for m in MODELES if (r := lire_derniere(m, reference=reference))}
    tables = [t.assign(modele=m, poids=1 / t["membre"].nunique()) for m, (_, t) in modeles.items()]
    return modeles, pd.concat(tables, ignore_index=True) if tables else None


def quantiles(t, nom, niveaux=(0.1, 0.5, 0.9)):
    """Quantiles pondérés par date ; seulement les dates communes à tous les modèles."""
    communes = t.groupby("date")["modele"].nunique()
    t, r = t[t["date"].isin(communes.index[communes == t["modele"].nunique()])], {}
    for d, g in t.groupby("date"):
        g = g.sort_values(nom)
        rang = (g["poids"].cumsum() - g["poids"] / 2) / g["poids"].sum()
        r[d] = np.interp(niveaux, rang, g[nom])
    return pd.DataFrame(r, index=niveaux).T


def probabilite_est(t):
    """Part des scénarios dont le vent passe à l'est au moins un jour de l'échéance."""
    return float((t.groupby("membre")["vent"].min() < 0).mean())


def medianes(t, nom="vent"):
    """{modèle: médiane par date}."""
    return {m: g.groupby("date")[nom].median() for m, g in t.groupby("modele")}


def titre(vent_actuel, t):
    """Évolution prévue du vent d'ici la fin de l'échéance ; « net » seulement si tous les modèles sont d'accord."""
    ecarts = [float(m.iloc[-1]) - vent_actuel for m in medianes(t).values()]
    est = [probabilite_est(g) for _, g in t.groupby("modele")]
    if min(est) >= 0.5:
        return "Rupture du vortex probable d’ici deux semaines"
    baisse = sum(x <= -10 for x in ecarts)
    if baisse == len(ecarts):
        return "Vortex : net affaiblissement prévu"
    if baisse:
        return f"Vortex : affaiblissement net pour {baisse} modèle{'s' if baisse > 1 else ''} sur {len(ecarts)}"
    if min(ecarts) >= 10:
        return "Vortex : renforcement prévu"
    return "Vortex : pas de grand changement prévu"


def garder(modele, jour):
    """Calcule et enregistre une prévision si elle n'existe pas ; vrai si elle est disponible."""
    (DOSSIER / modele).mkdir(parents=True, exist_ok=True)
    fichier = DOSSIER / modele / f"{jour:%Y-%m-%d}.csv"
    if fichier.exists():
        return True
    try:
        t = calculer(modele, jour)
    except (OSError, ValueError) as e:
        print(f"{modele} {jour:%Y-%m-%d} : {type(e).__name__} {e}", file=sys.stderr)
        return False
    t.to_csv(fichier, index=False)
    print(f"{modele} : prévision du {jour:%Y-%m-%d}, {t['membre'].nunique()} scénarios", flush=True)
    return True


def main(debut=None, fin=None, pas=3):
    """Sans argument : prévision du jour (à défaut, de la veille). Avec DEBUT FIN PAS : rattrapage des archives."""
    if debut:
        for jour in pd.date_range(debut, fin, freq=f"{pas}D"):
            for modele in MODELES:
                garder(modele, jour)
        return 0
    aujourdhui = pd.Timestamp(datetime.now(timezone.utc).date())
    return 0 if all([garder(m, aujourdhui) or garder(m, aujourdhui - pd.Timedelta(days=1)) for m in MODELES]) else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
