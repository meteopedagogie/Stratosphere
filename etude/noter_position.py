"""Jusqu'à quand peut-on croire la position prévue de l'anticyclone et le vrai froid ? 335 prévisions rejouées GEFSv12, 20 hivers, jugées par ERA5.

Usage : noter_position.py DOSSIER_CARTES (branche « donnees »). Écrit data/position/bilan.csv.
Repère : la fréquence aux mêmes dates des autres hivers. Biais de température retiré d'après les autres hivers. Intervalle à 80 % par tirage d'hivers.
Scores corrigés de la taille de l'ensemble (5 scénarios). « confiance » : part de l'écart à la fréquence habituelle à garder, apprise sur les autres hivers.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parent.parent / "src")]
import position as P
from position_passee import base, zone


def confiance(p, y, f, n=5):
    """Pente de l'observé sur le prévu (écarts à la fréquence habituelle), bruit d'échantillon retiré ; entre 0 et 1."""
    return float(np.clip(((p - f) * (y - f)).sum() / max(((p - f) ** 2 - p * (1 - p) / (n - 1)).sum(), 1e-9), 0, 1))


def gains(p, y, f, h, tirage):
    """(gain brut, gain après retour vers la fréquence habituelle, bas, haut, confiance)"""
    w = np.array([confiance(p[h != k], y[h != k], f[h != k]) for k in h])
    bruit = p * (1 - p) / 4
    s = pd.DataFrame({"brut": (p - y) ** 2 - bruit, "regle": (f + w * (p - f) - y) ** 2 - w ** 2 * bruit, "repere": (f - y) ** 2}).groupby(h).sum().values
    b = s[tirage.integers(0, len(s), (4000, len(s)))].sum(1)
    q = 1 - b[:, 1] / b[:, 2]
    g = 1 - s.sum(0) / s[:, 2].sum()
    return round(g[0], 2), round(g[1], 2), round(np.quantile(q, .1), 2), round(np.quantile(q, .9), 2), round(confiance(p, y, f), 2)


def main(dossier):
    z, t, c = np.load(f"{dossier}/era5_z500.npz"), np.load(f"{dossier}/era5_t.npz"), np.load(P.DOSSIER / "normale.npz")
    jours = pd.to_datetime(z["jours"].astype(str))
    x, rang = base(jours), pd.Series(range(len(jours)), index=jours)
    Z, T = (z["z"] - np.tensordot(x, c["z500"], 1)).astype("float32"), (t["t850"] * .1 - np.tensordot(x, c["t850"], 1)).astype("float32")
    memoire = {}

    def observe(d):
        if d not in memoire:
            q = [d + pd.Timedelta(days=i) for i in range(5)]
            if all(u in rang.index for u in q):
                i = rang[q].values
                la, lo, _ = P.centre(Z[i].mean(0))
                m = T[i].mean(0)
                memoire[d] = (zone(la, lo) if la == la else "aucun", P.region(m, "france"), P.region(m, "allemagne"), la, lo)
            else:
                memoire[d] = None
        return memoire[d]
    r = pd.concat([pd.read_csv(f, parse_dates=["depart"]) for f in sorted(P.DOSSIER.glob("rejeux_*.csv"))])
    r["zone"] = [zone(a, b) if a == a else "aucun" for a, b in zip(r["latitude"], r["longitude"])]
    lignes, tirage = [], np.random.default_rng(0)
    for debut, g in r.groupby("debut"):
        cas = []
        for d, q in g.groupby("depart"):
            s = d + pd.Timedelta(days=int(debut))
            o = observe(s)
            if o is None or len(q) < 5:
                continue
            h = s.year + (s.month > 6)
            autres = [v for y in range(1980, 2022) if y != h for k in (-5, 0, 5) if (v := observe(s + pd.DateOffset(years=y - h) + pd.Timedelta(days=k)))]
            cas.append((d.year + (d.month > 6), q, o, autres))
        h = np.array([k[0] for k in cas])
        ligne = {"jours": f"{debut}-{debut + 4}", "cas": len(cas)}
        for n, reg in enumerate(P.REGIONS):
            e, seuil = np.array([k[1][f"t850_{reg}"].mean() - k[2][1 + n] for k in cas]), float(c[f"seuil_{reg}"])
            p = np.array([((k[1][f"t850_{reg}"] - e[h != k[0]].mean()) < seuil).mean() for k in cas])
            y, f = np.array([k[2][1 + n] < seuil for k in cas]) * 1., np.array([np.mean([v[1 + n] < seuil for v in k[3]]) for k in cas])
            ligne |= dict(zip((f"froid_{reg}_{u}" for u in ("brut", "gain", "bas", "haut", "confiance")), gains(p, y, f, h, tirage)))
            ligne |= {f"correlation_{reg}": round(np.corrcoef([k[1][f"t850_{reg}"].mean() for k in cas], [k[2][1 + n] for k in cas])[0, 1], 2)}
            if reg == "france":
                ligne |= {"annonce_0": f"{y[p == 0].mean():.0%} ({(p == 0).sum()})", "annonce_60": f"{y[p >= .6].mean():.0%} ({(p >= .6).sum()})"}
        for nom in ("favorable", "europe"):
            p, y = np.array([(k[1]["zone"] == nom).mean() for k in cas]), np.array([k[2][0] == nom for k in cas]) * 1.
            f = np.array([np.mean([v[0] == nom for v in k[3]]) for k in cas])
            ligne |= dict(zip((f"zone_{nom}_{u}" for u in ("brut", "gain", "bas", "haut", "confiance")), gains(p, y, f, h, tirage)))
            ligne[f"si_majorite_{nom}"] = f"{y[p >= .6].mean():.0%} ({(p >= .6).sum()})"
        lignes.append(ligne)
    b = pd.DataFrame(lignes)
    b.to_csv(P.DOSSIER / "bilan.csv", index=False)
    print(b.T.to_string())


if __name__ == "__main__":
    main(sys.argv[1])
