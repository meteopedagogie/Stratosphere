"""Semaines 3 et 4 : mélange pondéré de sept modèles, à partir des prévisions longues de data/longue.

Réglages vérifiés sur 14 hivers (etude/melange_long.py) : moitié du biais moyen retirée ; poids selon le gain de chaque modèle sur la
saison seule à l'échéance concernée, ramené vers la moyenne des modèles quand peu d'hivers le jugent. Au-delà de 4 semaines, aucun gain.
Le modèle français (son niveau 10 hPa contient le 50 hPa) et le chinois IAP (gain nul en semaine 3) sont écartés ; NCEP n'est jugé que sur
5 hivers, et le japonais sur aucun : écartés aussi.
"""
import numpy as np
import pandas as pd

from etat import date_fr
from observer import DONNEES

LONGUE = DONNEES / "longue"
# dossier : (nom affiché, modèle qui le juge dans bilan.csv, âge maximal en jours du calcul)
MODELES = {"ecmwf": ("IFS", "ecmwf", 5), "geps": ("Canada", "eccc", 8), "gefs": ("NOAA", "gefs", 4), "ukmo": ("Royaume-Uni", "ukmo", 11),
           "kma": ("Corée du Sud", "kma", 6), "cma": ("Chine", "cma", 9), "hmcr": ("Russie", "hmcr", 11)}
SEMAINES = {3: (15, 21), 4: (22, 28)}
FIABILITE = {3: 45, 4: 15}  # gain (%) du mélange sur la saison seule, hivers non vus
RAPPEL_HIVERS = 10


def plage(r):
    """« Du 15 au 21 janvier »."""
    a, b = pd.Timestamp(r["debut"]), pd.Timestamp(r["fin"])
    return f"Du {a.day if a.month == b.month else date_fr(a, False)} au {date_fr(b, False)}"


def scenarios(dossier, jour):
    """Scénarios (date en ligne) des calculs récents d'un modèle, biais à moitié retiré, et âge moyen des calculs."""
    nom, juge, age = MODELES[dossier]
    biais = pd.read_csv(LONGUE / "biais.csv").query("modele == @juge").set_index("echeance")["biais"]
    r, ages = [], []
    for f in sorted((LONGUE / dossier).glob("*.csv")):
        calcul = pd.Timestamp(f.stem)
        if not 0 <= (jour - calcul).days <= age:
            continue
        t = pd.read_csv(f, parse_dates=["date"]).pivot(index="date", columns="membre", values="vent").dropna(axis=1)
        t = t.sub(0.5 * biais.reindex((t.index - calcul).days).ffill().values, axis=0)
        r.append(t.rename(columns=lambda m: f"{f.stem} {m}"))
        ages.append((jour - calcul).days)
    if dossier in ("gefs", "geps", "ecmwf", "hmcr"):  # grands ensembles : le dernier calcul seulement
        r, ages = r[-1:], ages[-1:]
    return (pd.concat(r, axis=1), float(np.mean(ages))) if r else (None, None)


def poids(ages, jours, tailles):
    """{dossier: poids} à partir du gain de chaque modèle à son échéance réelle ; un modèle de quelques scénarios pèse moins."""
    b = pd.read_csv(LONGUE / "bilan.csv")
    b = b[b["modele"].isin([x[1] for x in MODELES.values()])]
    moyen, r = b.groupby("semaine")["gain"].mean(), {}
    for d, age in ages.items():
        x = b[b["modele"] == MODELES[d][1]].set_index("semaine")
        g = (x["hivers"] * x["gain"] + RAPPEL_HIVERS * moyen.reindex(x.index)) / (x["hivers"] + RAPPEL_HIVERS)
        gain = np.interp(np.mean(jours) + age, [7 * n - 3 for n in g.index], g)
        r[d] = (1 - gain) ** -2.0 * tailles[d] / (tailles[d] + 3)
    return {d: p / sum(r.values()) for d, p in r.items()}


def saison(jours):
    """Vent moyen et fréquence du vent d'est, hivers 2000-2001 à 2019-2020, à moins de 10 jours de ces dates : une seule semaine par hiver donnerait un repère trop irrégulier."""
    o = pd.read_csv(LONGUE / "reference.csv", parse_dates=["date"]).set_index("date")["vent"]
    x = [o.reindex([j - pd.DateOffset(years=jours[0].year - a) + pd.Timedelta(days=d) for j in jours]).dropna() for a in range(2000, 2021) for d in (-10, -5, 0, 5, 10)]
    x = [v for v in x if len(v) >= 5]
    return (np.quantile([v.mean() for v in x], [.1, .5, .9]), float(np.mean([v.min() < 0 for v in x]))) if len(x) >= 50 else None


def resumer(jour):
    """[{semaine, debut, fin, synthese, probabilite, saison, modeles}] ou [] s'il manque trop de modèles ou hors saison."""
    if not (LONGUE / "bilan.csv").exists():
        return []
    lus = {d: x for d in MODELES if (x := scenarios(d, jour))[0] is not None}
    r = []
    for n, (a, b) in SEMAINES.items():
        jours = pd.date_range(jour + pd.Timedelta(days=a), jour + pd.Timedelta(days=b))
        if jours[0].month not in (11, 12, 1, 2) or (s := saison(jours)) is None:
            continue
        t = {d: x.reindex(jours).dropna(how="all") for d, (x, _) in lus.items()}
        t = {d: x.dropna(axis=1) for d, x in t.items() if len(x) >= 5}
        if len(t) < 4:
            continue
        w = poids({d: lus[d][1] for d in t}, [a, b], {d: x.shape[1] for d, x in t.items()})
        v = np.concatenate([x.mean().values for x in t.values()])
        p = np.concatenate([np.full(x.shape[1], w[d] / x.shape[1]) for d, x in t.items()])
        i = np.argsort(v)
        q = np.interp([.1, .5, .9], np.cumsum(p[i]) - p[i] / 2, v[i])
        est = {d: float((x.min() < 0).mean()) for d, x in t.items()}
        r.append({"semaine": n, "debut": f"{jours[0]:%Y-%m-%d}", "fin": f"{jours[-1]:%Y-%m-%d}", "vent": dict(zip(("p10", "mediane", "p90"), q.round(1).tolist())),
                  "probabilite_vent_est": round(100 * sum(w[d] * est[d] for d in t)), "fiabilite": FIABILITE[n],
                  "saison": {**dict(zip(("p10", "mediane", "p90"), np.round(s[0], 1).tolist())), "probabilite_vent_est": round(100 * s[1])},
                  "modeles": {MODELES[d][0]: {"scenarios": x.shape[1], "poids": round(100 * w[d]), "probabilite_vent_est": round(100 * est[d]),
                                              "vent": dict(zip(("p10", "mediane", "p90"), x.mean().quantile([.1, .5, .9]).round(1).tolist()))} for d, x in t.items()}})
    return r
