"""Lecture des analyses du modèle canadien GEM (SMC, données ouvertes gardées 30 jours), ramenées à la grille de 1°."""
import numpy as np

from cep import LATITUDES, LONGITUDES, lire

URL = "https://dd.weather.gc.ca/{j:%Y%m%d}/WXO-DD/model_gdps/15km/{h:02d}/000/{j:%Y%m%d}T{h:02d}Z_MSC_GDPS_{c}_LatLon0.15_PT000H.grib2"
CYCLES = (0, 12)
CHAMPS = {"WindU_IsbL-0010": "u10", "AirTemp_IsbL-0010": "t10", "GeopotentialHeight_IsbL-0010": "z10",
          "WindV_IsbL-0100": "v100", "AirTemp_IsbL-0100": "t100", "GeopotentialHeight_IsbL-0100": "z100"}
Z500 = {"GeopotentialHeight_IsbL-0500": "z500"}


def regrouper(v, lat, lon):
    """Interpolation bilinéaire vers la grille commune (90°N à l'équateur, 0° à 359°E)."""
    if lat[0] > lat[-1]:
        v, lat = v[::-1], lat[::-1]
    ordre = np.argsort(lon % 360)
    lon, v = (lon % 360)[ordre], v[:, ordre]
    lon, i = np.unique(np.round(lon, 6), return_index=True)
    v = v[:, i]
    lon, v = np.append(lon, lon[0] + 360), np.column_stack([v, v[:, 0]])

    def poids(cible, axe):
        k = np.clip(np.searchsorted(axe, cible, side="right") - 1, 0, len(axe) - 2)
        return k, (cible - axe[k]) / (axe[k + 1] - axe[k])

    i, a = poids(LATITUDES, lat)
    k, b = poids(np.where(LONGITUDES < lon[0], LONGITUDES + 360, LONGITUDES), lon)
    a = a[:, None]
    haut, bas = v[i], v[i + 1]
    return (1 - a) * ((1 - b) * haut[:, k] + b * haut[:, k + 1]) + a * ((1 - b) * bas[:, k] + b * bas[:, k + 1])


def decoder(grib):
    import eccodes
    g = eccodes.codes_new_from_message(grib)
    lire_cle = lambda c: eccodes.codes_get(g, c)
    ni, nj = lire_cle("Ni"), lire_cle("Nj")
    if lire_cle("iScansNegatively") or lire_cle("jPointsAreConsecutive"):
        raise ValueError("sens de balayage inattendu")
    v = eccodes.codes_get_values(g).reshape(nj, ni)
    lat = np.linspace(lire_cle("latitudeOfFirstGridPointInDegrees"), lire_cle("latitudeOfLastGridPointInDegrees"), nj)
    lon = lire_cle("longitudeOfFirstGridPointInDegrees") + np.arange(ni) * lire_cle("iDirectionIncrementInDegrees")
    eccodes.codes_release(g)
    return regrouper(v, lat, lon)


def analyse(jour, heure, champs=CHAMPS):
    return {nom: decoder(lire(URL.format(j=jour, h=heure, c=c), essais=4)) for c, nom in champs.items()}
