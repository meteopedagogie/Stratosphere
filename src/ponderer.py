"""Poids de chaque modèle, par indice et tranche d'échéance, d'après les prévisions déjà notées.

Le score d'un modèle est son CRPS rapporté à celui de l'IFS sur leurs cas communs. Avec peu de cas, un modèle
est ramené vers le niveau moyen des modèles, et non vers celui de l'IFS (RAPPEL : nombre de cas indépendants qui pèse autant
que ce niveau moyen). Des calculs séparés de moins de 3 jours se ressemblent : ils comptent pour un seul cas.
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


def cas_independants(calculs, jours=3):
    return len({(c - pd.Timestamp("2000-01-01")).days // jours for c in calculs})


def regler(e, modeles=None):
    """{(indice, tranche): {modèle: poids}} à partir de noter.erreurs()."""
    modeles, r = list(modeles or prevoir.MODELES), {}
    e = e.assign(tranche=e["echeance"].map(tranche))
    for (indice, t), g in e.groupby(["indice", "tranche"]):
        logs, cas = {}, {}
        ref = g[g["modele"] == "cep"].set_index(["calcul", "echeance"])["crps"]
        for m in modeles:
            x = g[g["modele"] == m].set_index(["calcul", "echeance"])["crps"]
            communs = x.index.intersection(ref.index)
            cas[m] = cas_independants(communs.get_level_values(0)) if len(communs) else 0
            logs[m] = np.log(x.loc[communs].mean() / ref.loc[communs].mean()) if cas[m] else 0.0
        total = sum(cas.values())
        niveau = sum(cas[m] * logs[m] for m in modeles) / total if total else 0.0
        scores = {m: np.exp((cas[m] * logs[m] + RAPPEL * niveau) / (cas[m] + RAPPEL)) for m in modeles}
        p = pd.Series(scores) ** -2.0
        if t == noter.TRANCHES[-1]:  # au-delà de 10 jours, un scénario unique n'aide plus (vérifié hors échantillon)
            p[[m for m in modeles if m.endswith("_det")]] = 0.0
        p /= p.sum()
        for _ in range(10):  # aucun modèle ne décide seul
            trop = p > PLAFOND
            if not trop.any() or trop.all():
                break
            if not p[~trop].sum():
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


def moyenne(x):
    return (x["valeur"] * x["poids"]).groupby(x["date"]).sum()


def quantiles(x, niveaux=(0.1, 0.5, 0.9)):
    """Quantiles pondérés par date, à partir de appliquer()."""
    r = {}
    for d, g in x.groupby("date"):
        g = g.sort_values("valeur")
        r[d] = np.interp(niveaux, g["poids"].cumsum() - g["poids"] / 2, g["valeur"])
    return pd.DataFrame(r, index=list(niveaux)).T

