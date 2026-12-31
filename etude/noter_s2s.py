"""Compare l'IFS et GEPS sur les rejeux S2S (15 hivers) : CRPS, biais et prévision des fortes baisses du vent.

L'IFS a 10 scénarios et GEPS 3 : le CRPS équitable retire cet avantage. Incertitude : tirage au sort des hivers entiers.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import noter
from s2s import CENTRES, DATES, DOSSIER

TRANCHES = noter.TRANCHES


def charger():
    era5, reference = DOSSIER / "era5_vent.csv", DOSSIER / "reference.csv"
    obs = pd.read_csv(era5 if era5.exists() else reference, parse_dates=["date"]).groupby("date")["vent"].first()
    r = []
    for date in DATES:
        fichiers = {c: DOSSIER / f"{c}_{date[5:]}.csv" for c in CENTRES}
        if not all(f.exists() for f in fichiers.values()):
            continue
        for c, f in fichiers.items():
            t = pd.read_csv(f, dtype={"depart": str})
            for (d, e), g in t.groupby(["depart", "echeance"]):
                depart = pd.Timestamp(d)
                jour = depart + pd.Timedelta(days=e)
                if jour in obs.index and depart in obs.index:
                    r.append((c, depart, e, depart.year + (depart.month >= 7), g.vent.mean(), noter.crps(g.vent, obs[jour]), obs[jour], obs[depart]))
    return pd.DataFrame(r, columns=["centre", "depart", "echeance", "hiver", "moyenne", "crps", "obs", "initial"])


def rapport(t, tirages=2000):
    """CRPS de GEPS rapporté à celui de l'IFS, et intervalle à 80 %."""
    p = t.pivot_table(index=["hiver", "depart", "echeance"], columns="centre", values="crps").dropna().groupby("hiver").sum()
    h = np.random.default_rng(0).integers(0, len(p), (tirages, len(p)))
    b = p["eccc"].values[h].sum(1) / p["ecmwf"].values[h].sum(1)
    return p["eccc"].sum() / p["ecmwf"].sum(), *np.quantile(b, [0.1, 0.9])


def main():
    t = charger()
    print(t.groupby("centre").depart.nunique().to_dict(), "départs,", t.hiver.nunique(), "hivers")
    t["biais"] = t.moyenne - t.obs
    for a, b in TRANCHES:
        x = t[t.echeance.between(a, b)]
        g = x.groupby("centre")
        r = rapport(x)
        print(f"{a}-{b} j | CRPS {g.crps.mean().round(2).to_dict()} | rapport GEPS/IFS {r[0]:.2f} [{r[1]:.2f}-{r[2]:.2f}] | biais {g.biais.mean().round(2).to_dict()}")
        baisse = x[x.obs - x.initial <= -15]
        if baisse.depart.nunique() > 5:
            r = rapport(baisse)
            g = baisse.groupby("centre")
            print(f"        baisses de 15 m/s ou plus ({baisse.depart.nunique()} départs) : rapport {r[0]:.2f} [{r[1]:.2f}-{r[2]:.2f}] | biais {g.biais.mean().round(2).to_dict()}")


if __name__ == "__main__":
    main()
