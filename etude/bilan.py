"""Bilan de fiabilité sur le vent du vortex, chaque modèle étant comparé à l'ensemble IFS sur leurs cas communs.

Trois terrains : hivers 2006-2025 (rejeux), hémisphère Sud 2026, hiver 2026-27. Rapport de CRPS : 1 = aussi bon que l'IFS, plus = moins bon.
Intervalle à 80 % par tirage de blocs entiers (un hiver, ou deux semaines). Écrit data/bilan.csv.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

RACINE = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(RACINE / "src"))
import deterministes
import noter
import observer
import prevoir

S2S, SUD = RACINE / "data" / "s2s", RACINE / "data" / "sud"


def score(x, o):
    return abs(float(np.mean(x)) - o) if len(x) == 1 else noter.crps(x, o)


def lignes(modele, t, obs, bloc):
    """t : depart, date, vent (une ligne par scénario)."""
    r = []
    for (d, j), g in t.groupby(["depart", "date"]):
        if j in obs.index and np.isfinite(obs[j]):
            e = (j - d).days
            if 1 <= e <= 14:
                r.append((modele, d, e, bloc(d), g["vent"].median() - obs[j], score(g["vent"].values, obs[j]), obs[j] - obs.get(d, np.nan)))
    return pd.DataFrame(r, columns=["modele", "depart", "echeance", "bloc", "ecart", "crps", "evolution"])


def hivers():
    ref = [pd.read_csv(S2S / f, parse_dates=["date"]) for f in ("era5_vent.csv", "reference.csv") if (S2S / f).exists()]
    if not ref:
        return None
    obs, r = pd.concat(ref).groupby("date")["vent"].first(), []
    for f in sorted(S2S.glob("*_[01][0-9]-[0-9][0-9]*.csv")):
        t = pd.read_csv(f, dtype={"depart": str}).assign(depart=lambda x: pd.to_datetime(x["depart"]))
        t["date"] = t["depart"] + pd.to_timedelta(t["echeance"], unit="D")
        nom = {"ecmwf": "ifs-ens", "eccc": "geps-ens", "gefs": "gefs-ens"}[f.name.split("_")[0]]
        r.append(lignes(nom, t, obs, lambda d: d.year + (d.month > 6)))
    return pd.concat(r).assign(terrain="hivers 2006-2025")


def sud():
    if not (SUD / "observe.csv").exists():
        return None
    obs, r = pd.read_csv(SUD / "observe.csv", parse_dates=["date"]).set_index("date")["vent"], []
    for f in sorted(SUD.glob("*-*.csv")):
        t = pd.read_csv(f, parse_dates=["calcul"]).rename(columns={"calcul": "depart"})
        t["date"] = t["depart"] + pd.to_timedelta(t["echeance"], unit="D")
        r.append(lignes(f.stem, t, obs, lambda d: d.toordinal() // 15))
    return pd.concat(r).assign(terrain="hémisphère Sud 2026")


def actuel():
    obs, r = observer.lire_serie()["vent"], []
    for dossier, noms in ((prevoir.DOSSIER, {"cep": "ifs-ens", "aifs": "aifs-ens", "gefs": "gefs-ens", "geps": "geps-ens"}),
                          (deterministes.DOSSIER, {"ifs": "ifs-det", "aifs": "aifs-det", "gfs": "gfs-det", "gem": "gem-det"})):
        for m, nom in noms.items():
            t = [pd.read_csv(f, parse_dates=["date"])[["date", "vent"]].assign(depart=pd.Timestamp(f.stem)) for f in sorted((dossier / m).glob("*.csv"))]
            if t:
                r.append(lignes(nom, pd.concat(t), obs, lambda d: d.toordinal() // 15))
    return pd.concat(r).assign(terrain="hiver 2026-27")


def comparer(t, modele, tirages=2000):
    p = t[t["modele"].isin([modele, "ifs-ens"])].pivot_table(index=["bloc", "depart", "echeance"], columns="modele", values="crps").dropna()
    if modele == "ifs-ens" or modele not in p or not len(p):
        return None
    b = p.groupby("bloc").sum()
    h = np.random.default_rng(0).integers(0, len(b), (tirages, len(b)))
    x = b[modele].values[h].sum(1) / b["ifs-ens"].values[h].sum(1)
    e = t[t["modele"] == modele].set_index(["bloc", "depart", "echeance"]).loc[p.index, "ecart"]
    return {"calculs": p.index.get_level_values("depart").nunique(), "blocs": len(b), "rapport": b[modele].sum() / b["ifs-ens"].sum(),
            "bas": np.quantile(x, 0.1), "haut": np.quantile(x, 0.9), "biais": e.mean(), "erreur": e.abs().mean()}


def main():
    t = pd.concat([x for x in (hivers(), sud(), actuel()) if x is not None])
    r = []
    for (terrain, modele), g in t.groupby(["terrain", "modele"]):
        for a, b in noter.TRANCHES:
            for cas, x in (("tous", t), ("fortes baisses", t[t["evolution"] <= -15])):
                c = comparer(x[(x["terrain"] == terrain) & x["echeance"].between(a, b)], modele)
                if c and c["calculs"] >= 5:
                    r.append({"terrain": terrain, "cas": cas, "echeance": f"{a}-{b}", "modele": modele, **c})
    r = pd.DataFrame(r).round(2)
    r.to_csv(RACINE / "data" / "bilan.csv", index=False)
    pd.set_option("display.width", 220)
    print(r.sort_values(["cas", "terrain", "echeance", "rapport"]).to_string(index=False))


if __name__ == "__main__":
    main()
