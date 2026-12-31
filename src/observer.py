"""Met à jour les indices quotidiens de chaque source (data/sources/), leur moyenne (data/indices.csv) et la carte du dernier jour.

Usage : observer.py [DEBUT]
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

import cep
import gem
import gfs
import indices

DONNEES = Path(__file__).resolve().parent.parent / "data"
SERIE, CARTES = DONNEES / "indices.csv", DONNEES / "sources"
SOURCES = {"cep": cep.analyse, "gfs": gfs.analyse, "gem": gem.analyse}
CYCLES = {"cep": cep.CYCLES, "gfs": cep.CYCLES, "gem": gem.CYCLES}
ARCHIVE = {"gem": 29}  # jours gardés par le serveur
NOMS = {"cep": "CEPMMT (IFS)", "gfs": "NOAA (GFS)", "gem": "Canada (GEM)"}
DEBUT = "2026-09-01"
JOURS_CARTE = 3  # cartes gardées par source


def lire_table(fichier):
    return pd.read_csv(fichier, parse_dates=["date"], index_col="date") if fichier.exists() else pd.DataFrame()


def jusqu_au_complet(s):
    """Série arrêtée au dernier jour où toutes les sources sont là, sauf si l'une manque depuis plus de 2 jours."""
    complet = s.index[s["sources"] == len(SOURCES)]
    return s[:complet[-1]] if len(complet) and (s.index[-1] - complet[-1]).days < JOURS_CARTE else s


def lire_serie():
    return jusqu_au_complet(lire_table(SERIE))


def noms_presents(tables):
    """Pour chaque jour, les sources présentes, par exemple « cep+gfs »."""
    presence = pd.DataFrame({n: t.iloc[:, 0].notna() for n, t in tables.items()}).fillna(False).astype(bool)
    return presence.apply(lambda l: "+".join(n for n in tables if l[n]), axis=1)


def lire_sources():
    return {nom: t for nom in SOURCES if len(t := lire_table(CARTES / f"{nom}.csv"))}


def un_jour(nom, jour):
    """(indices moyens des analyses du jour, hauteur moyenne à 10 hPa), ou None si une analyse manque."""
    try:
        champs = [SOURCES[nom](jour, h) for h in CYCLES[nom]]
    except (OSError, ValueError) as e:
        print(f"{nom} {jour:%Y-%m-%d} : {type(e).__name__} {e}", file=sys.stderr)
        return None
    r = pd.DataFrame([indices.calculer(c, cep.LATITUDES, cep.LONGITUDES) for c in champs]).mean()
    z = np.mean([c["z10"] for c in champs], axis=0)
    r["centre_lat"], r["centre_lon"], r["etirement"] = indices.geometrie(z, cep.LATITUDES, cep.LONGITUDES)
    return r.round(2), z


def lire_cartes(nom):
    """{date: altitude du niveau 10 hPa} des derniers jours d'une source."""
    fichier = CARTES / f"{nom}_z10.npz"
    if not fichier.exists():
        return {}
    with np.load(fichier) as f:
        return {pd.Timestamp(str(d)): z.astype(float) + 30000 for d, z in zip(f["dates"], f["ecarts"])} if "dates" in f else {}


def premier_jour(nom, debut, hier):
    return max(pd.Timestamp(debut), hier - pd.Timedelta(days=ARCHIVE.get(nom, 10000)))


def mettre_a_jour(nom, debut, hier):
    debut = premier_jour(nom, debut, hier)
    fichier, cartes = CARTES / f"{nom}.csv", lire_cartes(nom)
    serie = lire_table(fichier)
    recents = set(pd.date_range(hier - pd.Timedelta(days=JOURS_CARTE - 1), hier))
    manquants = [j for j in pd.date_range(debut, hier) if j not in serie.index or (j in recents and j not in cartes)
                 or not np.isfinite(serie.loc[j].get(indices.COLONNES_ZONES[0], np.nan))]
    with ThreadPoolExecutor(6) as groupe:
        lus = {j: r for j, r in zip(manquants, groupe.map(lambda j: un_jour(nom, j), manquants)) if r}
    if lus:
        nouveaux = pd.DataFrame({j: r for j, (r, _) in lus.items()}).T
        serie = pd.concat([serie.drop(index=nouveaux.index, errors="ignore"), nouveaux]).sort_index()
        serie.to_csv(fichier, date_format="%Y-%m-%d", index_label="date")
        cartes.update({j: z for j, (_, z) in lus.items()})
        gardes = sorted(cartes)[-JOURS_CARTE:]
        np.savez_compressed(CARTES / f"{nom}_z10.npz", dates=[f"{j:%Y-%m-%d}" for j in gardes],
                            ecarts=np.round([cartes[j] - 30000 for j in gardes]).astype("int16"))
    print(f"{nom} : {len(lus)} jours lus, jusqu'au {serie.index[-1]:%Y-%m-%d}" if len(serie) else f"{nom} : aucune donnée")
    return len(serie) > 0 and (hier - serie.index[-1]).days <= 1


def combiner(tables):
    """Moyenne à parts égales des sources disponibles chaque jour ; `sources` donne leur nombre."""
    def cartesien(t):
        r, a = 90 - t["centre_lat"], np.radians(t["centre_lon"])
        return t.drop(columns=["centre_lat", "centre_lon"]).assign(x=r * np.cos(a), y=r * np.sin(a))
    tout = pd.concat([cartesien(t) for t in tables.values()])
    m = tout.groupby(level=0).mean()
    zones = [c for c in indices.COLONNES_ZONES if c in m]
    if zones:  # chaque source ne donne pas toujours les zones : les ramener au flux moyen affiché
        m[zones] = m[zones].add((m["flux"] - m[zones].sum(axis=1, min_count=1)) / len(zones), axis=0)
    m["centre_lat"], m["centre_lon"] = 90 - np.hypot(m["x"], m["y"]), np.degrees(np.arctan2(m["y"], m["x"])) % 360
    m["vent_max"] = tout.groupby(level=0)["vent"].max()  # sous 0 seulement si toutes les sources sont à l'est
    m["sources"] = tout.groupby(level=0).size()
    return m.drop(columns=["x", "y"]).round(2).assign(noms=noms_presents(tables))


def lire_carte(jour):
    """Altitude du niveau 10 hPa, moyenne des sources qui ont ce jour."""
    return np.mean([c[jour] for c in map(lire_cartes, SOURCES) if jour in c], axis=0)


def main(debut=DEBUT):
    CARTES.mkdir(parents=True, exist_ok=True)
    hier = pd.Timestamp(datetime.now(timezone.utc).date()) - pd.Timedelta(days=1)
    a_jour = [mettre_a_jour(nom, debut, hier) for nom in SOURCES]
    tables = lire_sources()
    combiner(tables).to_csv(SERIE, date_format="%Y-%m-%d", index_label="date")
    for nom in [n for n in tables if n != "cep" and "cep" in tables]:
        for i in ("vent", "temperature", "flux"):
            e = (tables[nom][i] - tables["cep"][i]).dropna()
            print(f"écart {nom} - cep, {i} : moyen {e.mean():.2f}, absolu {e.abs().mean():.2f}, max {e.abs().max():.2f} ({len(e)} jours)")
    return 0 if all(a_jour) else 1


if __name__ == "__main__":
    sys.exit(main(*sys.argv[1:]))
