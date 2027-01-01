"""Un même régime donne-t-il le même temps partout ? Régimes du dépôt MJO, position de l'anticyclone et vrai froid, 1979-2022, décembre à février, périodes de 5 jours.

Usage : regimes_position.py DOSSIER_CARTES REGIMES_CSV (data/regimes.csv du dépôt MJO, pour vérifier que le classement est le même).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parent.parent / "src")]
import position as P
from position_passee import base, zone


def main(dossier, fichier):
    z, t, c = np.load(f"{dossier}/era5_z500.npz"), np.load(f"{dossier}/era5_t.npz"), np.load(P.DOSSIER / "normale.npz")
    j = pd.to_datetime(z["jours"].astype(str))
    k = np.where(j.year >= 1979)[0]
    x, j = base(j)[k], j[k]
    Z = z["z"][k].astype("float32")
    officiel = pd.read_csv(fichier, parse_dates=["date"]).set_index("date")["regime"].reindex(j)
    P.ACCORD_MIN = -1
    notre = P.regimes(Z, j)
    ok = officiel.notna().values
    print(f"Même régime que le dépôt MJO : {(notre[ok] == np.array(P.REGIMES)[officiel[ok].astype(int)]).mean():.0%} de {ok.sum()} jours")
    P.ACCORD_MIN = 0.25
    a = {"z": Z - np.tensordot(x, c["z500"], 1), "t8": t["t850"][k] * .1 - np.tensordot(x, c["t850"], 1), "t2": t["t2m"][k] * .1 - np.tensordot(x, c["t2m"], 1)}
    l = []
    for i in range(0, len(j) - 4, 5):
        if (j[i + 4] - j[i]).days != 4 or j[i].month not in (12, 1, 2):
            continue
        la, lo, _ = P.centre(a["z"][i:i + 5].mean(0))
        t8, g8, t2 = P.region(a["t8"][i:i + 5].mean(0), "france"), P.region(a["t8"][i:i + 5].mean(0), "allemagne"), P.region(a["t2"][i:i + 5].mean(0), "france")
        l.append((P.regimes(Z[i:i + 5].mean(0)[None], j[i + 2:i + 3])[0], zone(la, lo) if la == la else "aucun", la, t8 < c["seuil_france"], g8 < c["seuil_allemagne"], t8 > 0 and t2 < -1))
    g = pd.DataFrame(l, columns=["regime", "zone", "latitude", "froid_france", "froid_allemagne", "basse_couche"])
    f = ["froid_france", "froid_allemagne", "basse_couche"]
    print(g.groupby("regime")[f].mean().round(2).assign(n=g["regime"].value_counts()).to_string())
    print(g.pivot_table(index="regime", columns="zone", values="froid_france", aggfunc=["mean", "size"]).round(2).to_string())
    b = g[g["regime"] == "Blocage scandinave"]
    print("Blocage scandinave, selon la latitude du centre")
    print(b.groupby(pd.cut(b["latitude"], [30, 53, 62, 80], labels=["sous 54°N", "54-60°N", "63°N et plus"]), observed=True)[f].agg(["mean", "size"]).round(2).to_string())


if __name__ == "__main__":
    main(*sys.argv[1:])
