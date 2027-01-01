"""Le mélange des modèles fait-il mieux que le meilleur modèle aux semaines 2 à 5 ? Jugé hiver par hiver, réglages appris sur les autres hivers.

Trois rendez-vous par hiver (25 décembre, 1er et 8 janvier) ; chaque modèle y vient avec son calcul le plus proche, de 4 jours avant à 1 jour après.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parent.parent / "src")]
import noter
import noter_longue as L
from dispersion import couverture, crps

ECARTES = {"cnrm", "iap_cas", "ncep"}


def preparer():
    obs = L.observe()
    T = {m: t.assign(depart=pd.to_datetime(t["depart"])) for m, t in L.tables() if m not in ECARTES}
    biais = {}
    for m, t in T.items():
        x = t.groupby(["depart", "echeance"])["vent"].mean().reset_index()
        x = x[x["depart"].dt.month.isin([12, 1])]
        x["e"] = x["vent"] - obs.reindex(x["depart"] + pd.to_timedelta(x["echeance"], unit="D")).values
        x["h"] = [L.hiver(d) for d in x["depart"]]
        biais[m] = x
    T = {m: {d: g.pivot(index="echeance", columns="membre", values="vent").dropna(axis=1) for d, g in t[t["depart"].dt.month.isin([12, 1])].groupby("depart")} for m, t in T.items()}
    return obs, T, biais


def main():
    obs, T, biais = preparer()
    cas = {n: [] for n in (2, 3, 4, 5)}
    hivers = sorted({L.hiver(d) for d in obs.index})
    lisse = {(m, h): b[b["h"] != h].groupby("echeance")["e"].mean().rolling(7, center=True, min_periods=1).mean() for m, b in biais.items() for h in hivers}
    for h in range(2007, 2021):
        for mj in ("12-25", "01-01", "01-08"):
            A = pd.Timestamp(f"{h - (mj > '06')}-{mj}")
            for n in cas:
                jours = pd.date_range(A + pd.Timedelta(days=L.SEMAINES[n][0]), A + pd.Timedelta(days=L.SEMAINES[n][1]))
                o = obs.reindex(jours)
                if o.notna().sum() < 5:
                    continue
                mod = {}
                for m, t in T.items():
                    c = [d for d in t if -4 <= (d - A).days <= 1]
                    if c:
                        d = min(c, key=lambda d: abs((d - A).days))
                        e = [(j - d).days for j in jours]
                        g = t[d].reindex(e).dropna()
                        if len(g) >= 5:
                            mod[m] = (g, lisse[m, h].reindex(g.index).values)
                s = [obs.reindex([j + pd.DateOffset(years=k - h) for j in jours]) for k in hivers if k != h]
                s = [x for x in s if x.notna().sum() >= 5]
                cas[n].append((h, mod, o.mean(), o.min() < 0, np.array([x.mean() for x in s]), np.mean([x.min() < 0 for x in s])))
    for n, c in cas.items():
        hs = np.array([x[0] for x in c])
        print(f"\nSemaine {n} : {len(c)} cas, {len(set(hs))} hivers, {sum(x[3] for x in c)} semaines avec rupture")
        for part in (0, .5, 1):
            val = [{m: (g.values - part * b[:, None]) for m, (g, b) in x[1].items()} for x in c]
            sc = pd.DataFrame([{m: noter.crps(v.mean(0), x[2]) for m, v in z.items()} for z, x in zip(val, c)])
            ref = np.array([noter.crps(x[4], x[2]) for x in c])
            res = []
            for i, (z, x) in enumerate(zip(val, c)):
                a = hs != x[0]
                rap = {}
                for m in z:
                    k = a & sc[m].notna().values & sc["gefs"].notna().values
                    rap[m] = (k.sum() * np.log(sc[m][k].mean() / sc["gefs"][k].mean()) + 0) / (k.sum() + 10)
                w = {m: np.exp(-2 * r) for m, r in rap.items()}
                w = {m: v / sum(w.values()) for m, v in w.items()}
                ms = list(z)
                moy = [z[m].mean(0) for m in ms]
                pr = [(z[m].min(0) < 0).mean() for m in ms]
                e = [1 / len(ms)] * len(ms)
                p = [w[m] for m in ms]
                res.append([sc["gefs"][i], sc["eccc"][i], sc["ecmwf"][i], crps(moy, e, x[2]), crps(moy, p, x[2]), couverture(moy, p, x[2]),
                            ((z["gefs"].min(0) < 0).mean() - x[3]) ** 2 if "gefs" in z else np.nan, (np.dot(e, pr) - x[3]) ** 2, (np.dot(p, pr) - x[3]) ** 2, (x[5] - x[3]) ** 2, np.dot(p, pr), x[3]])
            r = np.array(res, float)
            g = lambda j: 1 - np.nanmean(r[:, j]) / ref[np.isfinite(r[:, j])].mean()
            sais = np.nanmean(r[:, 9])
            d = pd.DataFrame({"h": hs, "d": r[:, 0] - r[:, 4]}).groupby("h")["d"].mean().dropna().values
            q = np.quantile(np.random.default_rng(0).choice(d, (4000, len(d))).mean(1), [.1, .9]) / ref.mean()
            P, O = r[:, 10], r[:, 11]
            print(f" biais retiré {part:.0%} | gain NOAA {g(0):.0%} Canada {g(1):.0%} IFS {g(2):.0%} égal {g(3):.0%} pondéré {g(4):.0%} (mieux que NOAA de {q[0]:+.0%} à {q[1]:+.0%}) couverture 8/10 {np.nanmean(r[:,5]):.0%}"
                  f" | rupture : NOAA {1-np.nanmean(r[:,6])/sais:.0%} égal {1-r[:,7].mean()/sais:.0%} pondéré {1-r[:,8].mean()/sais:.0%} | annoncé<20 %: {O[P<.2].sum():.0f}/{(P<.2).sum()}, 20-50 %: {O[(P>=.2)&(P<.5)].sum():.0f}/{((P>=.2)&(P<.5)).sum()}, >50 %: {O[P>=.5].sum():.0f}/{(P>=.5).sum()}")
        print(" poids", {m: round(v, 2) for m, v in w.items()})


if __name__ == "__main__":
    main()
