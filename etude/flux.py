"""Flux de chaleur à 100 hPa (45-75°N) dans les rejeux GEFSv12 : 20 hivers, départs du mercredi de novembre à février, 5 scénarios, 1 à 14 jours.

Référence : état de départ (3 h) du rejeu quotidien. Écrit data/longue/flux_gefs.csv et data/longue/flux_reference.csv.
Usage : flux.py reference | flux.py rejeux
"""
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import cep
import indices
import longue


def octets(url, heures, court):
    l, r = cep.lire(url + ".idx", essais=4).decode().splitlines(), {}
    for i, x in enumerate(l):
        c = x.split(":")
        if c[3] == court and c[4] == "100 mb" and c[5].endswith("hour fcst") and int(c[5].split()[0]) in heures:
            r[int(c[5].split()[0])] = f"{c[1]}-{int(l[i + 1].split(':')[1]) - 1 if i + 1 < len(l) else ''}"
    return r


def champ(url, tranche):
    import eccodes
    g = eccodes.codes_new_from_message(cep.lire(url, tranche, 4))
    cle = lambda c: eccodes.codes_get(g, c)
    ni, nj = cle("Ni"), cle("Nj")
    lat = np.linspace(cle("latitudeOfFirstGridPointInDegrees"), cle("latitudeOfLastGridPointInDegrees"), nj)
    v = eccodes.codes_get_values(g).reshape(nj, ni)
    eccodes.codes_release(g)
    k = (lat >= 44.9) & (lat <= 75.1) & (np.abs(lat - lat.round()) < 1e-6)
    return v[k], lat[k]


def calcul(x):
    jour, m, heures = x
    r = []
    try:
        for p, limite in (("1-10", lambda h: h <= 240), ("10-35", lambda h: h > 240)):
            h = {k for k in heures if limite(k)}
            if not h:
                continue
            suffixe = "_abv700mb" if p == "1-10" else ""
            u = {c: longue.REJEU.format(j=jour, m=m, p=p, v=f"{v}_pres{suffixe}") for c, v in (("VGRD", "vgrd"), ("TMP", "tmp"))}
            o = {c: octets(u[c], h, c) for c in u}
            for e in sorted(o["VGRD"].keys() & o["TMP"].keys()):
                (v, lat), (t, _) = champ(u["VGRD"], o["VGRD"][e]), champ(u["TMP"], o["TMP"][e])
                total, ondes = indices.flux_chaleur(v, t, lat)
                r.append((f"{jour:%Y-%m-%d}", m, e, round(total, 2), *np.round(ondes[:2], 2)))
    except (OSError, ValueError, KeyError) as e:
        print(f"{jour:%Y-%m-%d} {m} : {type(e).__name__} {e}", file=sys.stderr, flush=True)
    return r


def main(mode):
    saison = [j for j in pd.date_range("2000-11-01", "2019-12-31") if j.month in (11, 12, 1, 2, 3)]
    if mode == "reference":
        taches = [(j, "c00", {3}) for j in saison]
    else:
        taches = [(j, m, set(range(24, 337, 24))) for j in saison if j.month != 3 and j.dayofweek == 2 for m in ("c00", "p01", "p02", "p03", "p04")]
    with ProcessPoolExecutor(20) as groupe:  # le décodage occupe le processeur
        t = pd.DataFrame([l for r in groupe.map(calcul, taches, chunksize=2) for l in r], columns=["depart", "membre", "heures", "flux", "onde1", "onde2"])
    t.to_csv(longue.DOSSIER / f"flux_{'reference' if mode == 'reference' else 'gefs'}.csv", index=False)
    print(mode, len(t), "lignes,", t["depart"].nunique(), "départs,", t["heures"].max() / 24, "jours au plus, flux moyen", round(t["flux"].mean(), 1))


if __name__ == "__main__":
    main(sys.argv[1])
