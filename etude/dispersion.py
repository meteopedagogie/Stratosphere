"""Faut-il écarter les scénarios trop serrés ? Rejeux 2006-2020 (IFS, Canada, NOAA), réglage vérifié hiver par hiver sur des hivers non vus.

Pour chaque modèle et tranche d'échéances : facteur d'écartement autour de la médiane, choisi sur les autres hivers, puis effet sur le mélange pondéré.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

RACINE = Path(__file__).resolve().parent.parent
sys.path[:0] = [str(RACINE / "src"), str(RACINE / "etude")]
import bilan
import noter

FACTEURS = np.round(np.arange(0.8, 2.61, 0.1), 1)
POIDS = {(1, 5): (.42, .36, .22), (6, 10): (.40, .39, .21), (11, 14): (.34, .43, .23)}
NOMS = {"ecmwf": 0, "eccc": 1, "gefs": 2}


def crps(x, w, o):
    """CRPS d'un mélange pondéré ; scénarios du même modèle traités sans biais de taille (fair) par modèle."""
    x, w = np.concatenate(x), [np.full(len(a), p / len(a)) for a, p in zip(x, w)]
    n = np.repeat(np.arange(len(w)), [len(a) for a in w])
    t = np.array([len(a) for a in w])[n]
    w = np.concatenate(w)
    d = abs(x[:, None] - x[None])
    f = np.where(n[:, None] == n[None], t / np.maximum(t - 1, 1), 1.0)
    return (w * abs(x - o)).sum() - 0.5 * (w[:, None] * w[None] * f * d).sum()


def donnees():
    obs = pd.concat([pd.read_csv(f, parse_dates=["date"]) for f in [bilan.S2S / "reference.csv"]]).groupby("date")["vent"].first()
    r = {}
    for f in bilan.S2S.glob("*_[01][0-9]-[0-9][0-9].csv"):
        t = pd.read_csv(f, dtype={"depart": str}).assign(depart=lambda x: pd.to_datetime(x["depart"]))
        for (d, e), g in t.groupby(["depart", "echeance"]):
            j = d + pd.Timedelta(days=int(e))
            if j in obs.index and np.isfinite(obs[j]):
                r.setdefault((d, int(e)), [None] * 3 + [obs[j]])[NOMS[f.name.split("_")[0]]] = g["vent"].values
    return {k: v for k, v in r.items() if all(x is not None for x in v[:3])}


def ecarter(x, k, biais=0.0):
    m = np.median(x)
    return m - biais + k * (x - m)


def couverture(x, w, o, bas=.1, haut=.9):
    v, p = np.concatenate(x), np.concatenate([np.full(len(a), q / len(a)) for a, q in zip(x, w)])
    i = np.argsort(v)
    c = np.cumsum(p[i]) - p[i] / 2
    return np.interp(bas, c, v[i]) <= o <= np.interp(haut, c, v[i])


def main():
    d = donnees()
    hiver = {k: k[0].year + (k[0].month > 6) for k in d}
    print(len({k[0] for k in d}), "prévisions communes,", len(set(hiver.values())), "hivers")
    for tr in noter.TRANCHES:
        cles = [k for k in d if tr[0] <= k[1] <= tr[1]]
        h = np.array([hiver[k] for k in cles])
        b = np.array([[np.median(d[k][i]) - d[k][3] for i in range(3)] for k in cles])
        s = np.array([[[noter.crps(ecarter(d[k][i], f, 0), d[k][3]) for f in FACTEURS] for i in range(3)] for k in cles])
        sb = np.array([[noter.crps(ecarter(d[k][2], f, b[h != h_, 2].mean()), d[k][3]) for f in FACTEURS] for k, h_ in zip(cles, h)])
        s[:, 2] = sb
        res = []
        for k, h_ in zip(cles, h):
            autres = h != h_
            fs = FACTEURS[s[autres].mean(0).argmin(1)]
            x, o = d[k][:3], d[k][3]
            debiais = [0, 0, b[autres, 2].mean()]
            brut = [ecarter(a, 1, z) for a, z in zip(x, debiais)]
            large = [ecarter(a, f, z) for a, f, z in zip(x, fs, debiais)]
            w = POIDS[tr]
            res.append([crps(x[:1], [1], o), crps(large[:1], [1], o), crps(x, w, o), crps(brut, w, o), crps(large, w, o),
                        couverture(brut, w, o), couverture(large, w, o), couverture(x[:1], [1], o), couverture(large[:1], [1], o)])
        res = np.array(res, float)
        g = FACTEURS[s.mean(0).argmin(1)]
        gain = pd.Series(res[:, 4] - res[:, 3]).groupby(h).sum().values
        n = pd.Series(1, range(len(h))).groupby(h).sum().values
        i = np.random.default_rng(0).integers(0, len(n), (4000, len(n)))
        q = np.quantile(gain[i].sum(1) / n[i].sum(1), [.1, .9])
        m = res.mean(0)
        print(f"{tr} n={len(cles)} facteurs IFS {g[0]} Canada {g[1]} NOAA {g[2]} | CRPS IFS {m[0]:.3f} -> {m[1]:.3f} ; mélange brut {m[2]:.3f}, sans biais NOAA {m[3]:.3f}, écarté {m[4]:.3f} (gain {q[0]:+.3f} à {q[1]:+.3f})"
              f" | fourchette 8/10 : mélange {m[5]:.0%} -> {m[6]:.0%}, IFS {m[7]:.0%} -> {m[8]:.0%}", flush=True)


if __name__ == "__main__":
    main()
