"""Vent à 10 hPa et 60°N dans les prévisions passées de GEFSv12, aux mêmes dates de départ que l'étude S2S.

Rejeux 2006-2019 (5 scénarios), puis prévisions réelles de novembre 2020 à février 2026 (31 scénarios, même version du modèle).
Écrit data/s2s/gefs_<mois-jour>.csv. Usage : gefs.py PART NOMBRE (partage des dates entre machines).
"""
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import cep
from s2s import DATES, DOSSIER, ECHEANCES

REJEU = "https://noaa-gefs-retrospective.s3.amazonaws.com/GEFSv12/reforecast/{j:%Y}/{j:%Y%m%d}00/{m}/Days:{p}/{v}_{j:%Y%m%d}00_{m}.grib2"
REEL = "https://noaa-gefs-pds.s3.amazonaws.com/gefs.{j:%Y%m%d}/00/atmos/pgrb2ap5/{m}.t00z.pgrb2a.0p50.f{e:03d}"


def vent(grib, latitude=60):
    import eccodes
    g = eccodes.codes_new_from_message(grib)
    ni, nj = eccodes.codes_get(g, "Ni"), eccodes.codes_get(g, "Nj")
    lat = np.linspace(eccodes.codes_get(g, "latitudeOfFirstGridPointInDegrees"), eccodes.codes_get(g, "latitudeOfLastGridPointInDegrees"), nj)
    v = eccodes.codes_get_values(g).reshape(nj, ni)
    eccodes.codes_release(g)
    return round(float(v[int(np.argmin(np.abs(lat - latitude)))].mean()), 2)


def extraire(url, echeances, latitude=60):
    """{échéance en heures: vent moyen} pour un fichier GRIB indexé."""
    lignes, r = cep.lire(url.replace("Days:", "Days%3A") + ".idx", essais=4).decode().splitlines(), {}
    for i, l in enumerate(lignes):
        c = l.split(":")
        if c[3] == "UGRD" and c[4] == "10 mb" and c[5].endswith("hour fcst") and int(c[5].split()[0]) in echeances:
            fin = int(lignes[i + 1].split(":")[1]) - 1 if i + 1 < len(lignes) else ""
            r[int(c[5].split()[0])] = vent(cep.lire(url.replace("Days:", "Days%3A"), f"{c[1]}-{fin}", 4), latitude)
    return r


def scenario(x):
    jour, m = x
    heures = {int(h) for h in ECHEANCES}
    try:
        if jour.year < 2020:
            r = {**extraire(REJEU.format(j=jour, m=m, p="1-10", v="ugrd_pres_abv700mb"), heures), **extraire(REJEU.format(j=jour, m=m, p="10-16", v="ugrd_pres"), heures)}
        else:
            r = {}
            for e in sorted(heures):
                r |= extraire(REEL.format(j=jour, m=m, e=e), {e})
    except (OSError, ValueError) as e:
        print(f"{jour:%Y-%m-%d} {m} : {type(e).__name__} {e}", file=sys.stderr, flush=True)
        return []
    return [(f"{jour:%Y%m%d}", h // 24, int(m[-2:]), v) for h, v in r.items()]


def main(part=0, nombre=1):
    for date in DATES[int(part)::int(nombre)]:
        sortie = DOSSIER / f"gefs_{date[5:]}.csv"
        if sortie.exists():
            continue
        jours = [pd.Timestamp(f"{a}-{date[5:]}") for a in range(2006, 2027)]
        taches = [(j, m) for j in jours if j.year < 2020 for m in ("c00", "p01", "p02", "p03", "p04")]
        taches += [(j, m) for j in jours if pd.Timestamp("2020-10-01") < j < pd.Timestamp("2026-03-01") for m in ("gec00", *(f"gep{n:02d}" for n in range(1, 31)))]
        with ThreadPoolExecutor(24) as groupe:
            t = pd.DataFrame([l for r in groupe.map(scenario, taches) for l in r], columns=["depart", "echeance", "membre", "vent"])
        t.sort_values(["depart", "echeance", "membre"]).to_csv(sortie, index=False)
        print(date[5:], len(t), t.depart.nunique(), "départs", flush=True)


if __name__ == "__main__":
    main(*sys.argv[1:])
