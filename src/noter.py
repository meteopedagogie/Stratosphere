"""Note les prévisions archivées contre les observations (moyenne des sources) : data/notes.csv.

Pour chaque modèle, indice et tranche d'échéance, sur les seuls couples calcul-échéance communs aux modèles comparés :
biais et erreur absolue de la médiane, et CRPS (erreur de tout l'ensemble, dans l'unité de l'indice ; 0 = parfait).
"""
import sys

import numpy as np
import pandas as pd

import deterministes
import indices
import observer
import prevoir

TRANCHES = ((1, 5), (6, 10), (11, 14))
INDICES = ("vent", "flux", *indices.COLONNES_ZONES)
SORTIE = observer.DONNEES / "notes.csv"


def crps(x, obs):
    """Version sans avantage au nombre de scénarios (estimateur équitable)."""
    x, n = np.sort(np.asarray(x, float)), len(x)
    dispersion = 2 * np.sum((2 * np.arange(1, n + 1) - n - 1) * x) / (n * (n - 1))
    return float(np.abs(x - obs).mean() - dispersion / 2)


def erreurs():
    """Une ligne par modèle, calcul, échéance et indice."""
    obs = observer.lire_serie().reindex(columns=INDICES)
    lignes = []
    for modele in prevoir.MODELES:
        for fichier in sorted((prevoir.DOSSIER / modele).glob("*.csv")):
            calcul = pd.Timestamp(fichier.stem)
            for d, g in pd.read_csv(fichier, parse_dates=["date"]).groupby("date"):
                echeance = (d - calcul).days
                if d not in obs.index or echeance < 1:
                    continue
                for i in INDICES:
                    if i not in g:
                        continue
                    o = obs.loc[d, i]
                    if np.isfinite(o):
                        lignes.append((modele, calcul, echeance, i, g[i].median() - o, crps(g[i], o)))
    for modele in deterministes.SYNTHESE:
        for fichier in sorted((deterministes.DOSSIER / modele).glob("*.csv")):
            calcul = pd.Timestamp(fichier.stem)
            for _, l in pd.read_csv(fichier, parse_dates=["date"]).iterrows():
                echeance = (l["date"] - calcul).days
                if l["date"] in obs.index and echeance >= 1:
                    for i in INDICES:
                        if np.isfinite(obs.loc[l["date"], i]):
                            ecart = l[i] - obs.loc[l["date"], i]
                            lignes.append((f"{modele}_det", calcul, echeance, i, ecart, abs(ecart)))
    return pd.DataFrame(lignes, columns=["modele", "calcul", "echeance", "indice", "ecart", "crps"])


def noter(e, modeles):
    e = e[e["modele"].isin(modeles)]
    n = e.groupby(["calcul", "echeance", "indice"])["modele"].transform("nunique")
    e, r = e[n == len(modeles)], []
    for debut, fin in TRANCHES:
        for (i, m), g in e[e["echeance"].between(debut, fin)].groupby(["indice", "modele"]):
            r.append({"comparaison": "+".join(modeles), "indice": i, "echeance": f"{debut}-{fin}", "modele": m, "calculs": g["calcul"].nunique(),
                      "biais": g["ecart"].mean(), "erreur": g["ecart"].abs().mean(), "crps": g["crps"].mean()})
    return pd.DataFrame(r)


def main():
    e = erreurs()
    tables = [noter(e, ["cep", "aifs", "gefs"]), noter(e, ["cep", "aifs", "gefs", "geps"])]
    t = pd.concat([x for x in tables if len(x)]).round(2)
    t.to_csv(SORTIE, index=False)
    print(t.to_string(index=False))


if __name__ == "__main__":
    sys.exit(main())
