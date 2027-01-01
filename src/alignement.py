"""Les trois maillons sont-ils alignés ? Blocages (500 hPa), énergie (flux à 100 hPa), vortex déjà affaibli (50 hPa, vers 20 km).

Chaque signal compte quand il dépasse 0,5 écart-type. Références et fréquences de rupture : etude/alignement_passe.py (1959-2022), data/alignement/.
Écrit data/alignement/blocages.csv (écart à 500 hPa de l'Oural, de la Scandinavie et des Aléoutiennes, moyenne des analyses NOAA et CEPMMT).
"""
import json
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd

import cep
import descente
import gfs
import position
from observer import DONNEES

DOSSIER = DONNEES / "alignement"
# secteur : (sud, nord, ouest, est, signe) ; les Aléoutiennes comptent quand la dépression y est plus creuse
SECTEURS = {"oural": (54, 69, 45, 80, 1), "scandinavie": (57, 72, 0, 40, 1), "aleoutiennes": (45, 60, 165, 210, -1)}
SEUIL = 0.5


def secteurs(z):
    """Écart moyen de chaque secteur (m), pour des cartes d'écarts à 500 hPa (jour, latitude, longitude)."""
    w, r = np.cos(np.radians(position.LAT)), {}
    for n, (s, d, o, e, signe) in SECTEURS.items():
        i, j = (position.LAT >= s) & (position.LAT <= d), (position.LON >= o) & (position.LON <= e)
        r[n] = signe * np.average(z[:, i][:, :, j].mean(2), axis=1, weights=w[i])
    return r


def observer(jour):
    cartes = []
    for nom, lire, voulu in (("gfs", gfs.analyse, {":HGT:500 mb:": "z"}), ("cep", cep.analyse, {("gh", "500"): "z"})):
        try:
            cartes.append(position.reduire(lire(jour, 0, voulu)["z"], "z500"))
        except (OSError, ValueError, KeyError) as e:
            print(nom, jour.date(), e, file=sys.stderr)
    if not cartes:
        return None
    z = np.mean(cartes, axis=0)[None] - position.normale(pd.DatetimeIndex([jour]))["z500"]
    return {"date": f"{jour:%Y-%m-%d}", **{n: round(float(v[0]), 1) for n, v in secteurs(z).items()}}


def signaux(blocages, flux, calotte50, ref, normale_flux):
    """Table des trois signaux, en écarts-types : moyennes sur 10 jours pour les blocages et l'énergie, valeur du jour pour le vortex."""
    b = sum(blocages[n] / ref["ecart_type"][n] for n in SECTEURS) / len(SECTEURS)
    jours = flux.index.strftime("%m-%d")
    f = pd.Series((flux.values - normale_flux["moyenne"].reindex(jours).values) / normale_flux["ecart_type"].reindex(jours).values, index=flux.index)
    dix = lambda s: s.rolling(10, min_periods=8).mean()
    return pd.DataFrame({"blocages": dix(b) / ref["blocages"], "energie": dix(f) / ref["energie"], "vortex": calotte50})


def resumer(jour):
    """État des trois signaux au jour dit, et fréquence passée d'une rupture dans les 15 jours pour ce nombre de signaux ; None hors saison ou sans données."""
    if jour.month not in (11, 12, 1, 2, 3):
        return None
    ref = json.loads((DOSSIER / "reference.json").read_text())
    lire = lambda f: pd.read_csv(f, parse_dates=["date"]).set_index("date")
    s = signaux(lire(DOSSIER / "blocages.csv"), lire(DONNEES / "indices.csv")["flux"], descente.ecarts(lire(descente.DOSSIER / "observe.csv"))[50], ref,
                pd.read_csv(DOSSIER / "normale_flux.csv").set_index("jour")).dropna()
    if not len(s) or (jour - s.index[-1]).days > 2:
        return None
    d = s.iloc[-1]
    n = int((d > SEUIL).sum())
    return {"date": f"{s.index[-1]:%Y-%m-%d}", "signaux": n, "valeurs": {k: round(float(v), 1) for k, v in d.items()}, "rupture_15_jours": ref["frequences"][str(n)], "habituel": ref["habituel"]}


def main():
    DOSSIER.mkdir(parents=True, exist_ok=True)
    f = DOSSIER / "blocages.csv"
    t = pd.read_csv(f) if f.exists() else pd.DataFrame(columns=["date"])
    a = pd.Timestamp(datetime.now(timezone.utc).date())
    debut = max(pd.Timestamp(f"{a.year - (a.month < 8)}-11-01"), a - pd.Timedelta(days=75))
    r = [x for j in pd.date_range(debut, a) if f"{j:%Y-%m-%d}" not in set(t["date"]) and (x := observer(j))]
    pd.concat([t, pd.DataFrame(r)]).sort_values("date").to_csv(f, index=False)
    print(len(r), "jours ajoutés")
    return 0


if __name__ == "__main__":
    sys.exit(main())
