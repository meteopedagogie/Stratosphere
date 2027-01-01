"""Que valent les prévisions à 2, 3, 4, 5 et 6 semaines ? Vent moyen de la semaine et probabilité de rupture, rejeux de data/longue.

Repère : la saison seule (le vent des mêmes jours, les autres hivers). Gain = 1 - score / score du repère ; 0 = n'apporte rien.
Le biais moyen de chaque modèle est retiré d'après les autres hivers. Intervalle à 80 % par tirage d'hivers entiers.
Écrit data/longue/bilan.csv et data/longue/biais.csv (biais moyen de chaque échéance, départs de décembre et janvier).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

RACINE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RACINE / "src"))
import noter

LONGUE = RACINE / "data" / "longue"
SEMAINES = {1: (1, 7), 2: (8, 14), 3: (15, 21), 4: (22, 28), 5: (29, 35), 6: (36, 42)}


def observe():
    o = [pd.read_csv(f, parse_dates=["date"]) for f in (LONGUE / "reference.csv", RACINE / "data" / "s2s" / "reference.csv")]
    return pd.concat(o).groupby("date")["vent"].first()


def tables():
    if (LONGUE / "gefs_rejeux.csv").exists():
        yield "gefs", pd.read_csv(LONGUE / "gefs_rejeux.csv", dtype={"membre": str})
    par = {}
    for f in sorted((LONGUE / "rejeux").glob("*.csv")):
        par.setdefault(f.stem.rsplit("_", 1)[0], []).append(pd.read_csv(f, dtype={"depart": str}))
    for m, x in par.items():
        yield m, pd.concat(x)


def hiver(d):
    return d.year + (d.month > 6)


def cas(t, obs, bornes):
    """[(départ, hiver, scénarios de la semaine, observé, rupture par scénario, rupture observée, saison, ruptures de saison)]"""
    a, b = bornes
    t = t[t["echeance"].between(a, b)]
    r = []
    hivers = sorted({hiver(d) for d in obs.index})
    for d, g in t.groupby("depart"):
        g = g.pivot_table(index="echeance", columns="membre", values="vent").dropna(axis=1)
        jours = [d + pd.Timedelta(days=k) for k in range(a, b + 1)]
        o = obs.reindex(jours)
        if len(g) < 5 or g.shape[1] < 2 or o.notna().sum() < 5:
            continue
        s = []
        for h in hivers:
            if h != hiver(d):
                x = obs.reindex([j + pd.DateOffset(years=h - hiver(d)) for j in jours])
                if x.notna().sum() >= 5:
                    s.append((x.mean(), x.min() < 0))
        s = np.array(s, float)
        r.append((d, hiver(d), g.mean().values, o.mean(), (g.min() < 0).mean(), o.min() < 0, s[:, 0], s[:, 1].mean()))
    return r


def main():
    obs, lignes, biais_jour = observe(), [], []
    for modele, t in tables():
        t["depart"] = pd.to_datetime(t["depart"])
        x = t[t["depart"].dt.month.isin([12, 1])].groupby(["depart", "echeance"])["vent"].mean().reset_index()
        x["biais"] = x["vent"] - obs.reindex(x["depart"] + pd.to_timedelta(x["echeance"], unit="D")).values
        x = x.groupby("echeance")["biais"].mean().rolling(7, center=True, min_periods=1).mean().round(2).reset_index()
        biais_jour.append(x.assign(modele=modele)[["modele", "echeance", "biais"]])
        for n, bornes in SEMAINES.items():
            c = cas(t, obs, bornes)
            if len(c) < 12:
                continue
            h = np.array([x[1] for x in c])
            biais = np.array([x[2].mean() - x[3] for x in c])
            z = []
            for x in c:
                b = biais[h != x[1]].mean()
                z.append((noter.crps(x[2] - b, x[3]), noter.crps(x[2], x[3]), noter.crps(x[6], x[3]), (x[4] - x[5]) ** 2, (x[7] - x[5]) ** 2))
            z = pd.DataFrame(z).groupby(h).sum().values
            i = np.random.default_rng(0).integers(0, len(z), (4000, len(z)))
            q = z[i].sum(1)
            f = lambda s: (1 - s[..., 0] / s[..., 2], 1 - s[..., 1] / s[..., 2], 1 - s[..., 3] / np.maximum(s[..., 4], 1e-9))
            v, w = f(z.sum(0)), f(q)
            corr = np.corrcoef([x[2].mean() for x in c], [x[3] for x in c])[0, 1]
            lignes.append([modele, n, len(c), len(z), int(sum(x[5] for x in c)), round(biais.mean(), 1), round(corr, 2), round(v[0], 2), *np.quantile(w[0], [.1, .9]).round(2),
                           round(v[1], 2), round(v[2], 2), *np.quantile(w[2], [.1, .9]).round(2)])
    r = pd.DataFrame(lignes, columns=["modele", "semaine", "previsions", "hivers", "ruptures", "biais", "correlation", "gain", "bas", "haut", "gain_brut", "gain_rupture", "rupture_bas", "rupture_haut"])
    r.to_csv(LONGUE / "bilan.csv", index=False)
    pd.concat(biais_jour).to_csv(LONGUE / "biais.csv", index=False)
    print(r.sort_values(["semaine", "gain"], ascending=[True, False]).to_string(index=False))


if __name__ == "__main__":
    main()
