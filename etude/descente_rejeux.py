"""Calotte polaire (65-90°N) à 50, 100, 200, 500, 850 et 1000 hPa dans les rejeux GEFSv12 : départs du mercredi, novembre à février 2000-2019, 5 scénarios, 35 jours.

Écrit data/descente/rejeux_gefs_<part>.csv (depart, membre, echeance, z50…z1000). Usage : descente_rejeux.py PART NOMBRE
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import cep
import descente
import longue
import prevoir

NIVEAUX = (50, 100, 200, 500, 850, 1000)
JOURS = (*range(1, 15), *range(16, 36, 2))


def lire(x):
    jour, m = x
    r = {}
    try:
        for p in ("1-10", "10-35"):
            heures = {24 * j for j in JOURS if (j <= 10) == (p == "1-10")}
            for v in (("hgt_pres_abv700mb", "hgt_pres") if p == "1-10" else ("hgt_pres",)):
                url = longue.REJEU.format(j=jour, m=m, p=p, v=v)
                l = cep.lire(url + ".idx", essais=4).decode().splitlines()
                for i, t in enumerate(l):
                    c = t.split(":")
                    if c[3] != "HGT" or not c[4].endswith(" mb") or not c[5].endswith("hour fcst"):
                        continue
                    n, e = int(c[4].split()[0]), int(c[5].split()[0])
                    if n in NIVEAUX and e in heures and (e // 24, n) not in r:
                        r[e // 24, n] = descente.calotte(prevoir.decoder(cep.lire(url, f"{c[1]}-{int(l[i + 1].split(':')[1]) - 1 if i + 1 < len(l) else ''}", 4)))
    except (OSError, ValueError, IndexError) as e:
        print(f"{jour:%Y-%m-%d} {m} : {type(e).__name__} {e}", file=sys.stderr, flush=True)
    return [(f"{jour:%Y-%m-%d}", m, e, *(r.get((e, n)) for n in NIVEAUX)) for e in sorted({k[0] for k in r})]


if __name__ == "__main__":
    part, nombre = int(sys.argv[1]), int(sys.argv[2])
    departs = [j for j in pd.date_range("2000-11-01", "2019-12-31") if j.month in (11, 12, 1, 2) and j.dayofweek == 2][part::nombre]
    with ProcessPoolExecutor(20) as groupe:
        t = pd.DataFrame([l for r in groupe.map(lire, [(j, m) for j in departs for m in ("c00", "p01", "p02", "p03", "p04")]) for l in r], columns=["depart", "membre", "echeance", *(f"z{n}" for n in NIVEAUX)])
    t.to_csv(descente.DOSSIER / f"rejeux_gefs_{part}.csv", index=False)
    print(len(t), "lignes", t["depart"].nunique(), "départs, manquants", t.isna().mean().round(3).to_dict())
