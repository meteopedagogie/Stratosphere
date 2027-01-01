"""Où l'anticyclone doit-il se placer pour donner un vrai froid, et où se place-t-il après une rupture du vortex ? ERA5, hivers 1959-2022, périodes de 5 jours.

Lit les cartes de la branche « donnees » (etude/cartes_era5.py) : position_passee.py DOSSIER_CARTES
Écrit data/position/efficacite.csv (part de vrai froid selon la position du plus fort écart à 500 hPa) et data/position/normale.npz.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parent.parent / "src")]
import descente_passee as dp
import position as P

GLA, GLO = np.arange(36, 79, 3), np.arange(-60, 61, 3)


def base(j):
    a = 2 * np.pi * ((j.dayofyear.values + 60) % 366) / 366
    return np.array([np.ones(len(j)), (j.year + j.dayofyear / 366 - 2010) / 10, *(f(k * a) for k in (1, 2, 3) for f in (np.cos, np.sin))]).T


def lisser(q, c):
    """Part de cas `c` autour de chaque position (environ 3,5° de latitude et 5° de grand cercle en longitude), et nombre efficace de cas."""
    r, n = np.zeros((len(GLA), len(GLO))), np.zeros((len(GLA), len(GLO)))
    for i, a in enumerate(GLA):
        for j, b in enumerate(GLO):
            w = np.exp(-.5 * ((q["la"] - a) / 3.5) ** 2 - .5 * ((q["lo"] - b) * np.cos(np.radians(a)) / 5) ** 2)
            r[i, j], n[i, j] = (w * c).sum() / max(w.sum(), 1e-9), w.sum() ** 2 / max((w ** 2).sum(), 1e-9)
    return r, n


def zone(la, lo):
    """Favorable au vrai froid en France, au-dessus de l'Europe (doux), ou ailleurs."""
    if (60 <= la <= 69 and -42 <= lo <= -3) or (51 <= la < 60 and -42 <= lo <= -18):
        return "favorable"
    return "europe" if (36 <= la <= 57 and -3 <= lo <= 30) else "ailleurs"


def main(dossier):
    z, t = np.load(f"{dossier}/era5_z500.npz"), np.load(f"{dossier}/era5_t.npz")
    j = pd.to_datetime(z["jours"].astype(str))
    x, k = base(j), j.year >= 1979
    champs, coefs = {"z500": z["z"].astype("float32"), "t850": t["t850"] * np.float32(.1), "t2m": t["t2m"] * np.float32(.1)}, {}
    for n, f in champs.items():
        plat = f.reshape(len(f), -1)
        b = np.linalg.lstsq(x[k], plat[k].astype(float), rcond=None)[0]
        coefs[n], champs[n] = b.reshape(8, *f.shape[1:]).astype("float32"), (plat - x @ b).reshape(f.shape).astype("float32")

    def periode(i):
        la, lo, v = P.centre(champs["z500"][i].mean(0))
        return dict(la=la, lo=lo, v=v, **{f"{n}_{r}": P.region(champs[n][i].mean(0), r) for n in ("t850", "t2m") for r in P.REGIONS})
    q = pd.DataFrame([periode(slice(i, i + 5)) | {"h": j[i].year + (j[i].month > 6)} for i in range(0, len(j) - 4, 5) if (j[i + 4] - j[i]).days == 4 and j[i].month in (12, 1, 2)])
    seuils = {r: q[f"t850_{r}"].quantile(.2) for r in P.REGIONS}
    print(f"{len(q)} périodes, {q['v'].notna().mean():.0%} avec un anticyclone marqué ; sans : vrai froid France {(q['t850_france'] < seuils['france'])[q['v'].isna()].mean():.0%}")
    q = q[q["v"].notna()]
    cas = {r: (q[f"t850_{r}"] < s) * 1. for r, s in seuils.items()}
    basse = ((q["t850_france"] > 0) & (q["t2m_france"] < -1)) * 1.
    (f, n), (a, _), (b, _) = lisser(q, cas["france"]), lisser(q, cas["allemagne"]), lisser(q, basse)
    pd.DataFrame([(la, lo, f[i, k].round(3), a[i, k].round(3), b[i, k].round(3), n[i, k].round(1)) for i, la in enumerate(GLA) for k, lo in enumerate(GLO)],
                 columns=["latitude", "longitude", "froid_france", "froid_allemagne", "basse_couche_france", "cas"]).to_csv(P.DOSSIER / "efficacite.csv", index=False)
    for nom, a_, b_ in (("appris avant 1991", q["h"] <= 1990, q["h"] > 1990), ("appris après 1990", q["h"] > 1990, q["h"] <= 1990)):
        g, _ = lisser(q[a_], cas["france"][a_])
        p = np.array([g[abs(GLA - la).argmin(), abs(GLO - lo).argmin()] for la, lo in zip(q["la"][b_], q["lo"][b_])])
        y = cas["france"][b_].values
        print(nom, ", jugé sur le reste :", pd.Series(y).groupby(pd.cut(p, [-.01, .05, .15, .3, .45, 1]), observed=True).agg(["mean", "size"]).round(2).to_dict("index"), "gain", round(1 - ((p - y) ** 2).mean() / ((cas["france"][a_].mean() - y) ** 2).mean(), 2))
    np.savez_compressed(P.DOSSIER / "normale.npz", **coefs, **{f"seuil_{r}": s for r, s in seuils.items()})
    rang = pd.Series(range(len(j)), index=j)
    ruptures = [d for d in dp.DATES if d.month != 3]
    tous = [d for m in sorted({f"{d:%m-%d}" for d in ruptures} - {"02-29"}) for y in range(1960, 2022) if (d := pd.Timestamp(f"{y}-{m}")).year + (d.month > 6) < 2022]
    sans = [d for d in tous if abs(dp.DATES - d).min().days > 60]
    for nom, liste in (("Tous les hivers", tous), ("Sans rupture", sans), ("Après une rupture", ruptures)):
        r = []
        for d in liste:
            for s in range(8, 49, 5):
                dates = [d + pd.Timedelta(days=s + i) for i in range(5)]
                if all(u in rang.index for u in dates):
                    r.append(periode(rang[dates].values) | {"d": d})
        r = pd.DataFrame(r)
        r["zone"] = [zone(a, b) for a, b in zip(r["la"], r["lo"])]
        part = lambda m: f"{m.groupby(r['d']).mean().mean():.0%}"
        print(f"{nom} ({len(liste)}) : vrai froid France {part(r['t850_france'] < seuils['france'])}, Allemagne-Alpes {part(r['t850_allemagne'] < seuils['allemagne'])} ; anticyclone favorable {part(r['zone'] == 'favorable')}, sur l'Europe {part(r['zone'] == 'europe')}")
        if nom == "Tous les hivers":
            print("   par zone, vrai froid France :", r.assign(f=r["t850_france"] < seuils["france"]).groupby("zone")["f"].agg(["mean", "size"]).round(2).to_dict("index"))


if __name__ == "__main__":
    main(sys.argv[1])
