"""L'anomalie anticyclonique garde-t-elle sa place en descendant ? ERA5, hivers 1959-2022, périodes de 5 jours de décembre à février.

Usage : colonne_passee.py DOSSIER_CARTES (branche « donnees » : haut_*.npz, era5_z50, era5_z100, era5_z500). Écrit data/trajet/normale.npz.
Affiche, pour les anomalies plus fortes que la médiane, la part des cas où le centre est dans le même quart d'hémisphère plus bas, au même moment et plus tard (entre parenthèses : hasard).
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parent.parent / "src")]
import trajet as T
from position_passee import base


def main(dossier):
    h = [np.load(f) for f in sorted(Path(dossier).glob("haut_*.npz"))]
    jours = np.concatenate([x["jours"] for x in h])
    o = np.argsort(jours)
    jours, cartes = jours[o], {10: np.concatenate([x["z10"] for x in h])[o]}
    cartes |= {n: np.load(f"{dossier}/era5_z{n}.npz")["z"] for n in (50, 100, 500)}
    j = pd.to_datetime(jours.astype(str))
    x, k, sortie, m = base(j), j.year >= 1979, {}, {}
    debuts = [i for i in range(0, len(j) - 4, 5) if (j[i + 4] - j[i]).days == 4]
    hiver = np.isin(j[debuts].month, [12, 1, 2])
    for n, z in cartes.items():
        v = z[:, :len(T.LAT), ::2].astype("float32")
        p = v.reshape(len(j), -1)
        b = np.linalg.lstsq(x[k], p[k].astype(float), rcond=None)[0]
        a = (p - x @ b).reshape(v.shape)
        m[n] = np.array([a[i:i + 5].mean(0) for i in debuts])
        sortie |= {f"z{n}": b.reshape(8, *v.shape[1:]).astype("float32"), f"s{n}": m[n][hiver].std(0).astype("float32")}
    np.savez_compressed(T.DOSSIER / "normale.npz", **sortie)
    c = {n: np.array([T.centres(e)[0] for e in q]) for n, q in m.items()}
    quart = lambda l: np.select([(l >= 240) & (l < 330), (l >= 330) | (l < 50), (l >= 50) & (l < 140)], [0, 1, 2], 3)
    rang, hasard = {d: i for i, d in enumerate(j[debuts])}, np.random.default_rng(0)
    for haut, bas in ((10, 50), (50, 100), (100, 500), (10, 500)):
        fort, r = c[haut][:, 2] > np.median(c[haut][hiver, 2]), []
        for s in range(5):
            a, b = np.array([(i, rang[f]) for i, d in enumerate(j[debuts]) if hiver[i] and fort[i] and (f := d + pd.Timedelta(days=5 * s)) in rang]).T
            q, w = quart(c[haut][a, 1]), quart(c[bas][b, 1])
            r.append(f"+{5 * s} j : {(q == w).mean():.0%} ({np.mean([(q == hasard.permutation(w)).mean() for _ in range(50)]):.0%})")
        print(f"{haut} -> {bas} hPa", " ; ".join(r))


if __name__ == "__main__":
    main(sys.argv[1])
