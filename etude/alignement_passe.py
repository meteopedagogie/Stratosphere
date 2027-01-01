"""L'alignement des maillons annonce-t-il une rupture ? 1959-2022, un jour sur quatre du 20 novembre au 10 mars, hors 40 jours suivant une rupture.

Usage : alignement_passe.py DOSSIER_CARTES (branche « donnees »). Écrit data/alignement/reference.json et normale_flux.csv, lus par src/alignement.py.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parent.parent / "src")]
import alignement as al
import descente
import descente_passee as dp
import position as P
from position_passee import base


def main(dossier):
    al.DOSSIER.mkdir(parents=True, exist_ok=True)
    z = np.load(f"{dossier}/era5_z500.npz")
    j = pd.to_datetime(z["jours"].astype(str))
    e = pd.read_csv(dp.D / "era5_jour.csv", parse_dates=["date"]).set_index("date")
    b = pd.DataFrame(al.secteurs(z["z"] - np.tensordot(base(j), np.load(P.DOSSIER / "normale.npz")["z500"], 1)), index=j).reindex(e.index)
    f, rang, lignes = e["flux"]["1991":"2020"], e["flux"]["1991":"2020"].index.dayofyear.values, []
    for d in pd.date_range("2020-01-01", "2020-12-31"):
        k = np.abs(rang - d.dayofyear)
        x = f[np.minimum(k, 366 - k) <= 10]
        lignes.append((f"{d:%m-%d}", round(x.mean(), 2), round(x.std(), 2)))
    nf = pd.DataFrame(lignes, columns=["jour", "moyenne", "ecart_type"])
    nf.to_csv(al.DOSSIER / "normale_flux.csv", index=False)
    jours = [d for d in pd.date_range("1959-11-20", "2022-03-10") if (d.month, d.day) >= (11, 20) or (d.month, d.day) <= (3, 10)][::4]
    delai = np.array([(dp.DATES - d).days for d in jours])
    garde = ~((delai <= 0) & (delai > -40)).any(1)
    ref = {"ecart_type": b.std().round(1).to_dict(), "blocages": 1.0, "energie": 1.0}
    brut = al.signaux(b, e["flux"], descente.ecarts(e[["z50"]])[50], ref, nf.set_index("jour")).reindex(jours)[garde]
    ref |= {"blocages": round(brut["blocages"].std(), 3), "energie": round(brut["energie"].std(), 3)}
    s = al.signaux(b, e["flux"], descente.ecarts(e[["z50"]])[50], ref, nf.set_index("jour")).reindex(jours)[garde]
    y = pd.Series(((delai >= 1) & (delai <= 15)).any(1)[garde], index=s.index)[s.notna().all(axis=1)]
    s = s.dropna()
    n, h = (s > al.SEUIL).sum(axis=1), s.index.year + (s.index.month > 6)
    ref |= {"frequences": {str(k): round(100 * y[n == k].mean()) for k in range(4)}, "habituel": round(100 * y.mean())}
    (al.DOSSIER / "reference.json").write_text(json.dumps(ref, ensure_ascii=False, indent=1))
    print(ref, n.value_counts().sort_index().to_dict())
    for nom, m in (("avant 1991", h <= 1990), ("depuis 1991", h > 1990)):
        print(nom, {k: f"{y[m & (n == k)].mean():.0%}" for k in range(4)})
    print("signal seul :", {c: f"{y[s[c] > al.SEUIL].mean():.0%}" for c in s})


if __name__ == "__main__":
    main(sys.argv[1])
