"""Descente : quel modèle croire à 100 hPa (15 km) et au sol, semaine par semaine ? Six modèles S2S et GEFS, rejeux, jugés par ERA5.

Gain sur la saison seule (CRPS, biais retiré d'après les autres hivers), à côté de GEFS pour les mêmes hivers et la même saison. Écrit data/descente/bilan_modeles.csv.
Teste aussi si le signal prévu à 100 hPa annonce mieux le sol que la prévision directe du sol.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import noter
from descente import DOSSIER

SEMAINES = {1: (1, 7), 2: (8, 14), 3: (15, 21), 4: (22, 28), 5: (29, 35)}
e = pd.read_csv(DOSSIER / "era5_jour.csv", parse_dates=["date"]).set_index("date")
hiver = lambda d: d.year + (d.month > 6)
pentes = {n: np.polyfit(e.index.year, e[n] - e.groupby(e.index.dayofyear)[n].transform("mean"), 1)[0] for n in ("z50", "z100", "z500", "z1000")}
for n, p in pentes.items():
    e[n] -= p * (e.index.year - 2010)


def tables():
    g = pd.concat([pd.read_csv(f, parse_dates=["depart"]) for f in sorted(DOSSIER.glob("rejeux_gefs_*.csv"))])
    yield "gefs", g[(g["depart"].dt.month == 12) & (g["depart"].dt.day >= 17) | (g["depart"].dt.month == 1) & (g["depart"].dt.day <= 13)]
    par = {}
    for f in sorted((DOSSIER / "s2s" / "rejeux").glob("*.csv")):
        t = pd.read_csv(f, dtype={"depart": str})
        par.setdefault(f.stem.rsplit("_", 1)[0], []).append(t.assign(depart=pd.to_datetime(t["depart"])))
    for m, x in par.items():
        yield m, pd.concat(x)


def cas(t, n, a, b):
    t = t[t["echeance"].between(a, b)]
    r = []
    for d, g in t.groupby("depart"):
        p = g.groupby("membre")[n].mean().dropna() - pentes[n] * (d.year - 2010)
        jours = sorted(g["echeance"].unique())
        o = e[n].reindex([d + pd.Timedelta(days=int(j)) for j in jours])
        if o.notna().mean() < .9 or len(p) < 2:
            continue
        s = [e[n].reindex([d + pd.DateOffset(years=y - hiver(d)) + pd.Timedelta(days=int(j)) for j in jours]).mean() for y in range(1985, 2022) if y != hiver(d)]
        r.append((d, hiver(d), p.values, o.mean(), np.array([v for v in s if v == v])))
    return r


def main():
    lignes, garde, tirage = [], {}, np.random.default_rng(0)
    for m, t in tables():
        for n in ("z100", "z1000"):
            for s, (a, b) in SEMAINES.items():
                c = cas(t, n, a, b)
                if len(c) < 20:
                    continue
                h = np.array([x[1] for x in c])
                biais = np.array([x[2].mean() - x[3] for x in c])
                z = pd.DataFrame([(noter.crps(x[2] - biais[h != x[1]].mean(), x[3]), noter.crps(x[4], x[3])) for x in c])
                garde[m, n, s] = (c, z, h, biais)
                g = z.groupby(h).sum().values
                q = g[tirage.integers(0, len(g), (3000, len(g)))].sum(1)
                lignes.append([m, n, s, len(c), len(g), round(1 - g[:, 0].sum() / g[:, 1].sum(), 2), *np.quantile(1 - q[:, 0] / q[:, 1], [.1, .9]).round(2), round(biais.mean(), 1)])
    r = pd.DataFrame(lignes, columns=["modele", "niveau", "semaine", "previsions", "hivers", "gain", "bas", "haut", "biais"])
    for i, l in r.iterrows():  # GEFS sur les mêmes hivers
        _, z, h, _ = garde.get(("gefs", l["niveau"], l["semaine"]))
        k = np.isin(h, np.unique(garde[l["modele"], l["niveau"], l["semaine"]][2]))
        r.loc[i, "gefs_memes_hivers"] = round(1 - z[0][k].sum() / z[1][k].sum(), 2)
    r.to_csv(DOSSIER / "bilan_modeles.csv", index=False)
    print(r.pivot_table(index=["niveau", "modele"], columns="semaine", values="gain").to_string())
    print(r[["modele", "niveau", "semaine", "previsions", "hivers", "gain", "bas", "haut", "gefs_memes_hivers"]][r["semaine"].isin([2, 3, 4])].to_string(index=False))
    print("\nSol prévu directement, ou d'après le signal prévu à 100 hPa (corrélation avec le sol observé, tous modèles)")
    for s in (2, 3, 4, 5):
        x = []
        for m in {k[0] for k in garde}:
            if (m, "z100", s) in garde:
                a, b = {c[0]: c for c in garde[m, "z100", s][0]}, {c[0]: c for c in garde[m, "z1000", s][0]}
                u = [(c[2].mean() - c[4].mean(), b[d][2].mean() - b[d][4].mean(), b[d][3] - b[d][4].mean()) for d, c in a.items() if d in b]
                x.append((len(u), *np.corrcoef(np.array(u).T)[2, :2]))
        x = np.array(x)
        print(f"semaine {s} : par 100 hPa {np.average(x[:, 1], weights=x[:, 0]):.2f}, directement {np.average(x[:, 2], weights=x[:, 0]):.2f}")


if __name__ == "__main__":
    main()
