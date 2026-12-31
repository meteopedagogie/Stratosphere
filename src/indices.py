"""Indices de la stratosphère calculés à partir de champs latitude x longitude (90°N vers l'équateur)."""
import numpy as np

BORD = 30200.0  # m : contour à 10 hPa qui délimite ici le vortex


def moyenne_zonale(champ, latitudes, latitude=60):
    return float(champ[int(np.argmin(np.abs(latitudes - latitude)))].mean())


def moyenne_calotte(champ, latitudes, sud=60, nord=90):
    zone = (latitudes >= sud) & (latitudes <= nord)
    return float(np.average(champ[zone].mean(axis=1), weights=np.cos(np.radians(latitudes[zone]))))


def flux_chaleur(v, t, latitudes, sud=45, nord=75, ondes=3):
    """Flux de chaleur méridien [v*T*] (K m/s), 45-75°N : total, puis part de chaque onde 1 à `ondes`."""
    zone = (latitudes >= sud) & (latitudes <= nord)
    poids, n = np.cos(np.radians(latitudes[zone])), v.shape[1]
    total = ((v - v.mean(1, keepdims=True)) * (t - t.mean(1, keepdims=True))).mean(axis=1)[zone]
    fv, ft = np.fft.rfft(v[zone], axis=1) / n, np.fft.rfft(t[zone], axis=1) / n
    par_onde = 2 * np.real(fv * np.conj(ft))[:, 1:ondes + 1]
    return float(np.average(total, weights=poids)), np.average(par_onde, axis=0, weights=poids)


def geometrie(z, latitudes, longitudes, bord=BORD):
    """(latitude du centre, longitude du centre, étirement) du vortex : moments de l'air plus bas que `bord`.

    Projection équivalente centrée sur le pôle. Étirement : grand axe / petit axe (1 = cercle).
    """
    zone = latitudes >= 20
    lat, lon = np.meshgrid(np.radians(latitudes[zone]), np.radians(longitudes), indexing="ij")
    q = np.clip(bord - z[zone], 0, None) * np.cos(lat)
    if q.sum() == 0:
        return np.nan, np.nan, np.nan
    r = 2 * np.sin((np.pi / 2 - lat) / 2)
    x, y = r * np.cos(lon), r * np.sin(lon)
    xc, yc = np.average(x, weights=q), np.average(y, weights=q)
    cov = np.cov(np.vstack([x.ravel(), y.ravel()]), aweights=q.ravel(), ddof=0)
    petit, grand = np.linalg.eigvalsh(cov)
    centre = 90 - np.degrees(2 * np.arcsin(min(1, np.hypot(xc, yc) / 2)))
    return float(centre), float(np.degrees(np.arctan2(yc, xc)) % 360), float(np.sqrt(grand / petit))


ZONES = {"atlantique": (300, 360), "scandinavie": (0, 40), "oural": (40, 90), "siberie": (90, 150), "pacifique": (150, 220), "amerique": (220, 300)}  # degrés est
COLONNES_ZONES = [f"energie_{n}" for n in ZONES]


def energie_par_zone(v, t, z, latitudes, longitudes, sud=45, nord=75):
    """Part de chaque zone dans le flux de chaleur moyen 45-75°N (K m/s) : la somme des zones redonne le flux total.

    Composante verticale du flux d'activité d'ondes de Plumb (1985), sans son facteur de stabilité : le terme ajouté à
    v*T* s'annule sur un tour complet et retire l'oscillation locale qui ne transporte pas d'énergie.
    """
    zone = (latitudes >= sud) & (latitudes <= nord)
    phi = np.radians(latitudes[zone])
    v, t, z = (c[zone] - c[zone].mean(axis=1, keepdims=True) for c in (v, t, z))
    produit = t * z * 9.80665
    pas = np.radians(longitudes[1] - longitudes[0])
    derivee = (np.roll(produit, -1, axis=1) - np.roll(produit, 1, axis=1)) / (2 * pas)
    w = v * t - derivee / (2 * 7.292e-5 * 6.371e6 * np.sin(2 * phi))[:, None]
    par_longitude = np.average(w, axis=0, weights=np.cos(phi)) / len(longitudes)
    return {f"energie_{n}": float(par_longitude[(longitudes >= o) & (longitudes < e)].sum()) for n, (o, e) in ZONES.items()}


def calculer(c, latitudes, longitudes):
    """Indices d'une analyse : {nom: valeur}."""
    total, ondes = flux_chaleur(c["v100"], c["t100"], latitudes)
    return {"vent": moyenne_zonale(c["u10"], latitudes), "temperature": moyenne_calotte(c["t10"], latitudes) - 273.15,
            "flux": total, "flux_onde1": ondes[0], "flux_onde2": ondes[1],
            **(energie_par_zone(c["v100"], c["t100"], c["z100"], latitudes, longitudes) if "z100" in c else {})}


def moyenne_glissante(serie, jours=40, minimum=35):
    """Moyenne des `jours` derniers jours : l'énergie accumulée pèse plus sur le vortex qu'un pic isolé."""
    return serie.asfreq("D").rolling(jours, min_periods=minimum).mean()
