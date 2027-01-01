"""Cartes d'altitude à 10, 50, 100 et 500 hPa des rejeux GEFSv12 : mercredis de novembre à février 2000-2019, 5 scénarios, périodes de 5 jours jusqu'à 30 jours.

Usage : cartes_rejeux.py PART NOMBRE -> cartes/rejeux_<part>.npz (departs, z : départ, scénario, période, niveau, latitude 90-30°N par 3°, longitude par 6°), branche « donnees ».
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import cep
import longue
import prevoir

NIVEAUX, MEMBRES = (10, 50, 100, 500), ("c00", "p01", "p02", "p03", "p04")
LAT, LON = np.arange(90, 29, -3), np.arange(0, 360, 6)


def lire(x):
    jour, m = x
    s, n = np.zeros((6, len(NIVEAUX), len(LAT), len(LON))), np.zeros((6, len(NIVEAUX)))
    try:
        for p, v, h in (("1-10", "hgt_pres_abv700mb", range(24, 241, 24)), ("10-35", "hgt_pres", range(264, 721, 24))):
            url = longue.REJEU.format(j=jour, m=m, p=p, v=v)
            l = cep.lire(url + ".idx", essais=4).decode().splitlines()
            for i, t in enumerate(l):
                k = t.split(":")
                if k[3] == "HGT" and k[4] in {f"{q} mb" for q in NIVEAUX} and k[5].endswith("hour fcst") and int(k[5].split()[0]) in h:
                    a, b = (int(k[5].split()[0]) // 24 - 1) // 5, NIVEAUX.index(int(k[4].split()[0]))
                    c = prevoir.decoder(cep.lire(url, f"{k[1]}-{int(l[i + 1].split(':')[1]) - 1 if i + 1 < len(l) else ''}", 4))
                    s[a, b] += c[np.ix_(90 - LAT, LON)]
                    n[a, b] += 1
    except (OSError, ValueError, KeyError) as e:
        print(f"{jour:%Y-%m-%d} {m} : {type(e).__name__} {e}", file=sys.stderr, flush=True)
        n[:] = 0
    z = np.full(s.shape, -1, "int16")
    ok = n == 5
    z[ok] = (s[ok] / 5).round()
    return z


if __name__ == "__main__":
    part, nombre = int(sys.argv[1]), int(sys.argv[2])
    departs = [j for j in pd.date_range("2000-11-01", "2019-12-31") if j.month in (11, 12, 1, 2) and j.dayofweek == 2][part::nombre]
    with ProcessPoolExecutor(20) as g:
        z = np.array(list(g.map(lire, [(j, m) for j in departs for m in MEMBRES]))).reshape(len(departs), len(MEMBRES), 6, len(NIVEAUX), len(LAT), len(LON))
    Path("cartes").mkdir(exist_ok=True)
    np.savez_compressed(f"cartes/rejeux_{part}.npz", departs=[int(f"{j:%Y%m%d}") for j in departs], z=z)
    print("écrit", z.shape, "complets par niveau", (z[..., 0, 0] > 0).mean((0, 1, 2)).round(2))
