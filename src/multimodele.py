"""Vent à 10 hPa et 60°N jusqu'à 46 jours dans les modèles de la base S2S (clé Copernicus dans CDSAPI_KEY, licence S2S acceptée).

Usage : multimodele.py reel      dernières prévisions de chaque centre -> data/longue/<centre>/<date>.csv (date, membre, vent)
        multimodele.py rejeux    prévisions rejouées parties entre le 20 décembre et le 10 janvier -> data/longue/rejeux/<centre>_<mois-jour>.csv
Les demandes partent une à la fois, comme le demande le serveur ; ce qui est déjà enregistré n'est pas redemandé.
"""
import itertools
import json
import os
import sys
import time
import urllib.error
import urllib.request

import pandas as pd

import longue

API = "https://ecds.ecmwf.int/api"
# centre : nombre de jours de prévisions récentes à réunir (les petits ensembles quotidiens se complètent d'un jour à l'autre)
CENTRES = {"ecmwf": 1, "ukmo": 4, "kma": 4, "cma": 3, "hmcr": 1}
REJEUX = (*CENTRES, "eccc", "cnrm", "jma", "ncep", "iap_cas")
BASE = {"level_type": "pressure", "variable": ["u_component_of_wind"], "level_value": ["10_hpa"]}
ZONE, COLONNES = [61.5, -180, 58.5, 180], ["date", "membre", "vent"]
ANNEES = [str(a) for a in range(2006, 2026)]


def permis(jeu, **choix):
    """Valeurs encore possibles une fois ces choix faits."""
    corps = json.dumps({"inputs": {**BASE, **choix}}).encode()
    r = urllib.request.Request(f"{API}/retrieve/v1/processes/{jeu}/constraints", data=corps, method="POST",
                               headers={"PRIVATE-TOKEN": os.environ["CDSAPI_KEY"].strip(), "Content-Type": "application/json"})
    try:
        return json.load(urllib.request.urlopen(r, timeout=120))
    except urllib.error.HTTPError as e:
        print("contraintes", choix, e.code, e.read()[:200], file=sys.stderr, flush=True)
        return {}


def echeances(p):
    h = {int(x) for x in p.get("leadtime_hour", []) if x.isdigit()}
    return [str(x) for x in range(24, 1105, 24) if x in h]


def demander(jeu, choix, fichier):
    import cdsapi
    for essai in range(18):
        try:
            cdsapi.Client(url=API, key=os.environ["CDSAPI_KEY"].strip(), quiet=True, progress=False, retry_max=5, sleep_max=30).retrieve(
                jeu, {**BASE, **choix, "data_format": "grib", "area": ZONE}, fichier)
            return lire(fichier)
        except Exception as e:  # file pleine : on laisse passer la demande précédente
            if "queued requests" not in str(e) or essai == 17:
                raise
            time.sleep(600)


def lire(fichier):
    import eccodes
    import numpy as np
    r = []
    with open(fichier, "rb") as f:
        while (g := eccodes.codes_grib_new_from_file(f)) is not None:
            cle = lambda c: eccodes.codes_get(g, c)
            ni, nj = cle("Ni"), cle("Nj")
            lat = np.linspace(cle("latitudeOfFirstGridPointInDegrees"), cle("latitudeOfLastGridPointInDegrees"), nj)
            v = eccodes.codes_get_values(g).reshape(nj, ni)[int(np.argmin(np.abs(lat - 60)))]
            depart = cle("hdate") if eccodes.codes_is_defined(g, "hdate") else cle("dataDate")
            r.append((str(depart), int(cle("endStep")) // 24, int(cle("number")), round(float(v.mean()), 2)))
            eccodes.codes_release(g)
    return pd.DataFrame(r, columns=["depart", "echeance", "membre", "vent"])


def reel(dossier=longue.DOSSIER):
    for centre, combien in CENTRES.items():
        try:
            choix = {"origin": centre, "forecast_type": "perturbed_forecast"}
            jours = []
            an = max(permis("s2s-forecasts", **choix)["year"])
            for a in (an, str(int(an) - 1)):  # en début d'année, les derniers jours sont dans l'année d'avant
                for m in sorted(permis("s2s-forecasts", **choix, year=[a]).get("month", []), reverse=True)[:2]:
                    jours += [(a, m, j) for j in permis("s2s-forecasts", **choix, year=[a], month=[m]).get("day", [])]
                if len(jours) >= combien:
                    break
            for a, m, j in sorted(jours, reverse=True)[:combien]:
                sortie = dossier / centre / f"{a}-{m}-{j}.csv"
                if sortie.exists():
                    continue
                p = permis("s2s-forecasts", **choix, year=[a], month=[m], day=[j])
                t = demander("s2s-forecasts", {**choix, "year": [a], "month": [m], "day": [j], "time": p["time"][:1], "leadtime_hour": echeances(p)}, "/tmp/reel.grib")
                t["date"] = (pd.Timestamp(f"{a}-{m}-{j}") + pd.to_timedelta(t["echeance"], unit="D")).dt.strftime("%Y-%m-%d")
                sortie.parent.mkdir(parents=True, exist_ok=True)
                t[COLONNES].to_csv(sortie, index=False)
                print(f"{centre} {a}-{m}-{j} : {t.membre.nunique()} scénarios jusqu'au {t.date.max()}", flush=True)
        except Exception as e:
            print(f"{centre} : {type(e).__name__} {str(e)[:400]}", file=sys.stderr, flush=True)


def versions(centre):
    """[(année, mois, jour) de version, mois-jour de départ] : rejeux refaits à chaque date, ou une fois pour toutes selon le centre."""
    jeu, choix = "s2s-reforecasts", {"origin": centre, "forecast_type": "perturbed_forecast"}
    p = permis(jeu, **choix)
    vises = [f"12-{d}" for d in range(20, 32)] + [f"01-{d:02d}" for d in range(1, 11)]
    if len(p.get("year", [])) * len(p.get("month", [])) * len(p.get("day", [])) <= 12:  # version figée
        for a, m, j in sorted(itertools.product(p["year"], p["month"], p["day"]), reverse=True):
            r = []
            for hm in ("12", "01"):
                q = permis(jeu, **choix, year=a, month=m, day=j, hmonth=[hm])
                r += [((a, m, j), f"{hm}-{d}") for d in q.get("hday", []) if f"{hm}-{d}" in vises]
            if r:
                return r
        return []
    r = {}
    for a in sorted(p["year"], reverse=True)[:3]:
        for m in ("12", "01"):
            for j in permis(jeu, **choix, year=a, month=m).get("day", []):
                r.setdefault(f"{m}-{j}", (a, m, j))
    return [(v, c) for c, v in r.items() if c in vises]


def rejeux(dossier=longue.DOSSIER / "rejeux"):
    dossier.mkdir(parents=True, exist_ok=True)
    for centre in REJEUX:
        try:
            liste = versions(centre)
            print(centre, "départs possibles :", [c for _, c in liste], flush=True)
            for (a, m, j), cle in liste[:6]:
                sortie = dossier / f"{centre}_{cle}.csv"
                if sortie.exists():
                    continue
                choix = {"origin": centre, "forecast_type": "perturbed_forecast", "year": a, "month": m, "day": j, "hmonth": [cle[:2]], "hday": [cle[3:]]}
                p = permis("s2s-reforecasts", **choix)
                annees = [x for x in p.get("hyear", []) if x in ANNEES]
                if not annees:
                    continue
                t = demander("s2s-reforecasts", {**choix, "time": p["time"][0], "hyear": annees, "leadtime_hour": echeances(p)}, "/tmp/rejeux.grib")
                t.to_csv(sortie, index=False)
                print(f"{centre} {cle} : {t.depart.nunique()} années, {t.membre.nunique()} scénarios, {t.echeance.max()} jours", flush=True)
        except Exception as e:
            print(f"{centre} : {type(e).__name__} {str(e)[:400]}", file=sys.stderr, flush=True)


if __name__ == "__main__":
    {"reel": reel, "rejeux": rejeux}[sys.argv[1]]()
