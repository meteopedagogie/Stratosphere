"""État du vortex en mots, détection des réchauffements majeurs, dates et nombres en français."""
import pandas as pd

MOIS = "janvier février mars avril mai juin juillet août septembre octobre novembre décembre".split()
MOIS_COURTS = "janv. févr. mars avr. mai juin juil. août sept. oct. nov. déc.".split()
SECTEURS = ("Groenland-Atlantique", "nord de l’Europe", "Oural-Sibérie", "Sibérie orientale", "Alaska-Pacifique", "nord du Canada")


def date_fr(j, annee=True):
    texte = f"{'1er' if j.day == 1 else j.day} {MOIS[j.month - 1]}"
    return f"{texte} {j.year}" if annee else texte


def date_courte(j):
    return f"{'1er' if j.day == 1 else j.day} {MOIS_COURTS[j.month - 1]}"


def nombre(v, decimales=0):
    texte = f"{v:.{decimales}f}"
    return (texte[1:] if float(texte) == 0 and texte[0] == "-" else texte).replace(".", ",").replace("-", "−")


def rechauffements_majeurs(vent):
    """Dates où le vent à 10 hPa et 60°N passe à l'est, de novembre à mars.

    Avec plusieurs sources, passer leur maximum (`vent_max`) : l'événement est daté quand toutes sont d'accord.
    Deux passages comptent pour deux événements s'ils sont séparés d'au moins 20 jours consécutifs de
    vent d'ouest (Charlton et Polvani, 2007).
    """
    dates, ouest = [], 20
    for j, v in vent.dropna().items():
        if v >= 0:
            ouest += 1
            continue
        if ouest >= 20 and j.month in (11, 12, 1, 2, 3):
            dates.append(j)
        ouest = 0
    return dates


def variation(vent, jours=10):
    avant = vent.asfreq("D").interpolate(limit=3).shift(jours).iloc[-1]
    return float(vent.iloc[-1] - avant)


def titre(vent):
    v, d = vent.iloc[-1], variation(vent)
    if v < 0:
        return "Vortex polaire rompu : vent d’est"
    if v < 10:
        return "Vortex polaire très affaibli"
    if d <= -10:
        return "Vortex polaire en net ralentissement"
    if d >= 10:
        return "Vortex polaire en nette accélération"
    return "Vortex polaire sans grand changement"


def detail(vent):
    d = variation(vent)
    evolution = "comme il y a 10 jours" if abs(d) < 1 else f"soit {nombre(abs(d))} m/s de {'plus' if d > 0 else 'moins'} qu’il y a 10 jours"
    return f"Vent moyen de {nombre(vent.iloc[-1])} m/s à 10 hPa et 60°N, {evolution}."


def secteur(longitude):
    """Région vers laquelle le centre du vortex est décalé."""
    return SECTEURS[int(((longitude + 60) % 360) // 60)]


def reperes_mois(index):
    return [j for j in pd.date_range(index[0], index[-1]) if j.day == 1]
