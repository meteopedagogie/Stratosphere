"""Position de l'anticyclone à 500 hPa et température à 850 hPa dans les rejeux GEFSv12 : mercredis de novembre à février 2000-2019, 5 scénarios, périodes de 5 jours jusqu'à 30 jours.

Écrit data/position/rejeux_<part>.csv. Usage : position_rejeux.py PART NOMBRE
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import cep
import longue
import position as P
import prevoir

CHAMPS = {"z500": ("hgt", "HGT", "500 mb"), "t850": ("tmp", "TMP", "850 mb")}


def lire(x):
    jour, m = x
    c = {}
    try:
        for n, (variable, court, niveau) in CHAMPS.items():
            for p, h in (("1-10", range(24, 241, 24)), ("10-35", range(264, 721, 24))):
                url = longue.REJEU.format(j=jour, m=m, p=p, v=f"{variable}_pres" + ("_abv700mb" if p == "1-10" and n == "z500" else ""))
                l = cep.lire(url + ".idx", essais=4).decode().splitlines()
                for i, t in enumerate(l):
                    k = t.split(":")
                    if k[3] == court and k[4] == niveau and k[5].endswith("hour fcst") and int(k[5].split()[0]) in h:
                        c[n, int(k[5].split()[0]) // 24] = P.reduire(prevoir.decoder(cep.lire(url, f"{k[1]}-{int(l[i + 1].split(':')[1]) - 1 if i + 1 < len(l) else ''}", 4)), n)
        r = []
        for d in range(1, 30, 5):
            jours = range(d, d + 5)
            ref = P.normale(pd.DatetimeIndex([jour + pd.Timedelta(days=j) for j in jours]))
            z, t = (np.mean([c[n, j] - ref[n][i] for i, j in enumerate(jours)], axis=0) for n in ("z500", "t850"))
            r.append((f"{jour:%Y-%m-%d}", m, d, *P.centre(z), *(round(P.region(t, g), 2) for g in P.REGIONS)))
        return r
    except (OSError, ValueError, KeyError) as e:
        print(f"{jour:%Y-%m-%d} {m} : {type(e).__name__} {e}", file=sys.stderr, flush=True)
        return []


if __name__ == "__main__":
    part, nombre = int(sys.argv[1]), int(sys.argv[2])
    departs = [j for j in pd.date_range("2000-11-01", "2019-12-31") if j.month in (11, 12, 1, 2) and j.dayofweek == 2][part::nombre]
    with ProcessPoolExecutor(20) as groupe:
        t = pd.DataFrame([l for r in groupe.map(lire, [(j, m) for j in departs for m in ("c00", "p01", "p02", "p03", "p04")]) for l in r], columns=["depart", "membre", "debut", "latitude", "longitude", "ecart", "t850_france", "t850_allemagne"])
    t.to_csv(P.DOSSIER / f"rejeux_{part}.csv", index=False)
    print(len(t), "lignes", t["depart"].nunique(), "départs")
