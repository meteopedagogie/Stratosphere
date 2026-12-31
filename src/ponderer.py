"""Poids de chaque modèle, par indice et tranche d'échéance, d'après les prévisions déjà notées.

Le score d'un modèle est son CRPS rapporté à celui de l'IFS sur leurs cas communs. Avec peu de cas, les poids
restent proches de l'égalité (RAPPEL : nombre de calculs qui pèse autant que ce point de départ).
Corriger aussi les biais a été testé le 31 décembre 2026 et écarté : l'erreur sur l'Oural augmentait hors échantillon.
"""
import numpy as np
import pandas as pd

import noter
import prevoir

RAPPEL = 10
PLAFOND = 0.45


def tranche(echeance):
    return next((t for t in noter.TRANCHES if t[0] <= echeance <= t[1]), noter.TRANCHES[0])


def regler(e, modeles=None):
    """{(indice, tranche): {modèle: poids}} à partir de noter.erreurs()."""
    modeles, r = list(modeles or prevoir.MODELES), {}
    e = e.assign(tranche=e["echeance"].map(tranche))
    for (indice, t), g in e.groupby(["indice", "tranche"]):
        scores = {}
        ref = g[g["modele"] == "cep"].set_index(["calcul", "echeance"])["crps"]
        for m in modeles:
            x = g[g["modele"] == m].set_index(["calcul", "echeance"])
            communs = x.index.intersection(ref.index)
            n = communs.get_level_values(0).nunique() if len(communs) else 0
            rapport = x.loc[communs, "crps"].mean() / ref.loc[communs].mean() if n else 1.0
            confiance = n / (n + RAPPEL)
            scores[m] = np.exp(confiance * np.log(rapport))
        p = pd.Series(scores) ** -2.0
        p /= p.sum()
        for _ in range(10):  # aucun modèle ne décide seul
            trop = p > PLAFOND
            if not trop.any() or trop.all():
                break
            p[~trop] *= (1 - PLAFOND * trop.sum()) / p[~trop].sum()
            p[trop] = PLAFOND
        r[(indice, t)] = p.to_dict()
    return r


def reglages_du_jour(modeles):
    return regler(noter.erreurs(), modeles)


def appliquer(t, reglages, indice, calculs):
    """Table (date, modele, valeur, poids) pour un indice, aux dates communes à tous les modèles présents."""
    x = t[["date", "modele", "membre", indice]].rename(columns={indice: "valeur"})
    x = x[x.groupby("date")["modele"].transform("nunique") == x["modele"].nunique()].copy()
    echeance = (x["date"] - x["modele"].map(calculs)).dt.days
    poids = [reglages.get((indice, tranche(k)), {}).get(m, 1 / len(calculs)) for k, m in zip(echeance, x["modele"])]
    x["poids"] = np.array(poids) / x.groupby(["date", "modele"])["valeur"].transform("size")
    x["poids"] /= x.groupby("date")["poids"].transform("sum")
    return x


def quantiles(x, niveaux=(0.1, 0.5, 0.9)):
    """Quantiles pondérés par date, à partir de appliquer()."""
    r = {}
    for d, g in x.groupby("date"):
        g = g.sort_values("valeur")
        r[d] = np.interp(niveaux, g["poids"].cumsum() - g["poids"] / 2, g["valeur"])
    return pd.DataFrame(r, index=list(niveaux)).T

