"""Où se place l'anticyclone ? Position du plus fort écart à 500 hPa sur l'Atlantique et l'Europe, et froid réel qu'il apporte, scénario par scénario.

Vrai froid : température à 850 hPa (vers 1 500 m) parmi les 20 % les plus froides des périodes de 5 jours d'hiver. Froid de basse couche : plus froid que la normale
à 2 m (< -1 °C) alors que l'air est plus doux que la normale à 850 hPa. Références : ERA5 1959-2022 (etude/position_passee.py).
Écrit data/position/previsions/<modèle>/<date>.csv (periode, membre, latitude, longitude, ecart, t850 et t2m France et Allemagne-Alpes).
"""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone

import numpy as np
import pandas as pd

import cep
import gfs
import prevoir
from observer import DONNEES

DOSSIER = DONNEES / "position"
LAT, LON, LAT_E, LON_E = np.arange(90, 19, -3), np.arange(0, 360, 3), np.arange(72, 29, -3), np.arange(-15, 46, 3)
CENTRE_LAT, CENTRE_LON = (36, 78), (-60, 60)
REGIONS = {"france": ((43, 50), (-3, 7)), "allemagne": ((46, 54), (7, 15))}
REGIMES, ACCORD_MIN = ("NAO+", "NAO−", "Blocage scandinave", "Dorsale atlantique"), 0.25
PERIODES = {"6-10": range(6, 11), "11-15": range(11, 16)}


def normale(jours):
    """Normale à ces dates : trois harmoniques et tendance (climat actuel)."""
    c = np.load(DOSSIER / "normale.npz")
    a = 2 * np.pi * ((jours.dayofyear.values + 60) % 366) / 366
    x = np.array([np.ones(len(jours)), (jours.year + jours.dayofyear / 366 - 2010) / 10, *(f(k * a) for k in (1, 2, 3) for f in (np.cos, np.sin))]).T
    return {n: np.tensordot(x, c[n], 1) for n in ("z500", "t850", "t2m")}


def reduire(champ, nom):
    """Un point tous les 3° ; °C pour les températures, m pour l'altitude."""
    lat, lon = (LAT, LON) if nom == "z500" else (LAT_E, LON_E)
    v = champ[np.ix_(90 - lat, lon % 360)]
    return (v if nom == "z500" else v - 273.15).astype("float32")


def centre(ecart):
    """(latitude, longitude, écart) du plus fort anticyclone dont le centre est dans le domaine ; rien si aucun n'atteint 100 m.

    Un centre dépasse tous ses voisins à 6° de latitude et environ 10° de grand cercle : un écart dont le maximum est hors du domaine ne compte pas.
    """
    lon = (LON + 180) % 360 - 180
    i, j = np.where((LAT >= CENTRE_LAT[0]) & (LAT <= CENTRE_LAT[1]))[0], np.where((lon >= CENTRE_LON[0]) & (lon <= CENTRE_LON[1]))[0]
    q = ecart[np.ix_(i, j)]
    for k in np.argsort(-q, axis=None):
        a, b = np.unravel_index(k, q.shape)
        if q[a, b] < 100:
            break
        demi = min(6, round(3.3 / np.cos(np.radians(LAT[i][a]))))
        voisins = ecart[max(i[a] - 2, 0):i[a] + 3].take(range(j[b] - demi, j[b] + demi + 1), axis=1, mode="wrap")
        if q[a, b] >= voisins.max():
            return int(LAT[i][a]), int(lon[j][b]), round(float(q[a, b]))
    return np.nan, np.nan, np.nan


def regimes(z, dates):
    """Régime du dépôt MJO (NAO+, NAO−, blocage scandinave, dorsale atlantique) pour des cartes d'altitude à 500 hPa ; « Peu marqué » si aucune carte type ne ressemble.

    Même modèle (data/modele_regimes.npz du dépôt MJO, quatre groupes), appliqué à nos cartes à 3° ramenées sur sa grille à 2,5°.
    """
    m = np.load(DOSSIER / "modele_regimes.npz")
    la, lo = np.arange(20, 80.1, 2.5), np.arange(-90, 40.1, 2.5)
    x, y = (lo % 360) / 3, np.clip((90 - la) / 3, 0, len(LAT) - 1)
    j, i = x.astype(int), np.minimum(y.astype(int), len(LAT) - 2)
    a = z[..., j] * (1 - (x - j)) + z[..., (j + 1) % len(LON)] * (x - j)
    a = a[..., i, :] * (1 - (y - i))[:, None] + a[..., i + 1, :] * (y - i)[:, None]
    t = 2 * np.pi * np.outer(dates.dayofyear, (1, 2, 3)) / 365.25
    saison = np.hstack([np.ones((len(dates), 1)), np.stack([np.cos(t), np.sin(t)], axis=2).reshape(len(dates), 6)])
    a = a - (saison @ m["saison"]).reshape(a.shape) - np.polyval(m["tendance"], np.asarray((dates - pd.Timestamp("1979-01-01")).days) / 365.25)[:, None, None]
    a = (a * np.sqrt(np.cos(np.radians(la)))[:, None]).reshape(len(a), -1)
    n = (((a - m["moyenne"]) @ m["eof"].T)[:, None] - m["centres"])
    n = (n ** 2).sum(axis=2).argmin(axis=1)
    types = (m["centres"] @ m["eof"] + m["moyenne"])[n]
    a, types = a - a.mean(1, keepdims=True), types - types.mean(1, keepdims=True)
    accord = (a * types).sum(1) / np.sqrt((a ** 2).sum(1) * (types ** 2).sum(1))
    return np.where(accord >= ACCORD_MIN, np.array(REGIMES)[n], "Peu marqué")


def region(ecart, nom):
    (a, b), (c, d) = REGIONS[nom]
    return float(ecart[np.ix_((LAT_E >= a) & (LAT_E <= b), (LON_E >= c) & (LON_E <= d))].mean())


def lire_cep(jour, e, groupe, dossier="ifs", suffixe="ef", voulus=None):
    voulus = voulus or {("gh", "500"): "z500", ("t", "850"): "t850", ("2t", None): "t2m"}
    for i, serveur in enumerate(cep.SERVEURS):
        try:
            base = f"{serveur}{jour:%Y%m%d}/00z/{dossier}/0p25/enfo/{jour:%Y%m%d}000000-{e}h-enfo-{suffixe}"
            index = [json.loads(l) for l in cep.lire(base + ".index", essais=3).decode().splitlines()]
            v = [(m, voulus[c]) for m in index if m["type"] == "pf" and (c := (m["param"], m.get("levelist"))) in voulus]
            f = lambda x: (f"{int(x[0]['number']):02d}", x[1], reduire(prevoir.decoder(cep.lire(base + ".grib2", f"{x[0]['_offset']}-{x[0]['_offset'] + x[0]['_length'] - 1}", 4)) / (9.80665 if ("z", "500") in voulus and x[1] == "z500" else 1), x[1]))
            return list(groupe.map(f, v))
        except (OSError, ValueError, KeyError):
            if i == len(cep.SERVEURS) - 1:
                raise


def lire_gefs(jour, e, groupe):
    def un(m):
        url = prevoir.GEFS.format(j=jour, m=m, e=e)
        o = gfs.tranches(cep.lire(url + ".idx", essais=3).decode(), {":HGT:500 mb:": "z500", ":TMP:850 mb:": "t850", ":TMP:2 m above ground:": "t2m"})
        return [(m[-2:], n, reduire(prevoir.decoder(cep.lire(url, x, 4)), n)) for n, x in o.items()]
    return [x for l in groupe.map(un, ["gec00", *(f"gep{n:02d}" for n in range(1, 31))]) for x in l]


def lire_geps(jour, e, groupe):
    import eccodes

    def un(x):
        grib, r, debut = cep.lire(prevoir.GEPS.format(j=jour, e=e, c=x[0]), essais=4), [], 0
        while (debut := grib.find(b"GRIB", debut)) >= 0:
            fin = debut + int.from_bytes(grib[debut + 8:debut + 16], "big")
            g = eccodes.codes_new_from_message(grib[debut:fin])
            r.append((f"{eccodes.codes_get(g, 'perturbationNumber'):02d}", x[1], reduire(prevoir.regrouper(g), x[1])))
            eccodes.codes_release(g)
            debut = fin
        return r
    return [x for l in groupe.map(un, (("HGT_ISBL_0500", "z500"), ("TMP_ISBL_0850", "t850"), ("TMP_TGL_2m", "t2m"))) for x in l]


MODELES = {"cep": lire_cep, "gefs": lire_gefs, "geps": lire_geps,
           "aifs": lambda j, e, g: lire_cep(j, e, g, "aifs-ens", "pf", {("z", "500"): "z500", ("t", "850"): "t850", ("2t", None): "t2m"})}


def calculer(modele, jour):
    lignes = []
    for nom, jours in PERIODES.items():
        dates = pd.DatetimeIndex([jour + pd.Timedelta(days=j) for j in jours])
        n, sommes = normale(dates), {}
        with ThreadPoolExecutor(20) as groupe:
            for i, j in enumerate(jours):
                for membre, champ, v in MODELES[modele](jour, 24 * j, groupe):
                    sommes.setdefault(membre, {}).setdefault(champ, []).append(v - n[champ][i])
        for membre, c in sorted(sommes.items()):
            if all(len(c.get(x, ())) == len(jours) for x in n):
                m = {x: np.mean(c[x], axis=0) for x in n}
                regime = regimes((m["z500"] + n["z500"].mean(0))[None], dates[2:3])[0]
                lignes.append((nom, f"{dates[0]:%Y-%m-%d}", f"{dates[-1]:%Y-%m-%d}", membre, *centre(m["z500"]), *(round(region(m[t], r), 1) for r in REGIONS for t in ("t850", "t2m")), regime))
    return pd.DataFrame(lignes, columns=["periode", "debut", "fin", "membre", "latitude", "longitude", "ecart", *(f"{t}_{r}" for r in REGIONS for t in ("t850", "t2m")), "regime"])


def garder(modele, jour):
    fichier = DOSSIER / "previsions" / modele / f"{jour:%Y-%m-%d}.csv"
    if fichier.exists():
        return True
    try:
        t = calculer(modele, jour)
        if t["periode"].nunique() < 2 or t.groupby("periode")["membre"].size().min() < prevoir.MEMBRES_MIN[modele]:
            raise ValueError("trop peu de scénarios")
    except (OSError, ValueError, KeyError) as e:
        print(modele, jour.date(), type(e).__name__, e, file=sys.stderr, flush=True)
        return False
    fichier.parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(fichier, index=False)
    print(modele, jour.date(), t.groupby("periode").size().to_dict(), flush=True)
    return True


def resumer(jour):
    """{période: (table des scénarios de tous les modèles, résumé à parts égales entre modèles)}"""
    tables = []
    for m in MODELES:
        f = sorted((DOSSIER / "previsions" / m).glob("*.csv"))
        if f and -1 <= (jour - pd.Timestamp(f[-1].stem)).days <= 2:
            tables.append(pd.read_csv(f[-1], dtype={"membre": str}).assign(modele=m))
    if len(tables) < 2:
        return None
    c, t, r = np.load(DOSSIER / "normale.npz"), pd.concat(tables), {}
    for nom, g in t.groupby("periode"):
        p = lambda masque: round(100 * float(masque.groupby(g["modele"]).mean().mean()))
        r[nom] = (g, {"debut": g["debut"].min(), "fin": g["fin"].max(), "modeles": len(tables), "vrai_froid_france": p(g["t850_france"] < float(c["seuil_france"])),
                      "vrai_froid_allemagne_alpes": p(g["t850_allemagne"] < float(c["seuil_allemagne"])), "froid_basse_couche_france": p((g["t850_france"] > 0) & (g["t2m_france"] < -1)),
                      "regimes": {q: p(g["regime"] == q) for q in (*REGIMES, "Peu marqué")} if "regime" in g else {},
                      "ecart_t850_france": round(float(g.groupby("modele")["t850_france"].median().mean()), 1), "ecart_t2m_france": round(float(g.groupby("modele")["t2m_france"].median().mean()), 1)})
    return r


def main():
    a = pd.Timestamp(datetime.now(timezone.utc).date())
    return 0 if all([garder(m, a) or garder(m, a - pd.Timedelta(days=1)) for m in MODELES]) else 1


if __name__ == "__main__":
    sys.exit(main())
