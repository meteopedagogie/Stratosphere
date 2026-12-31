"""Lecture des analyses du GFS (NOAA, archive publique), hémisphère Nord, grille de 1°."""
import numpy as np

from cep import lire

BASE = "https://noaa-gfs-bdp-pds.s3.amazonaws.com/gfs.{j:%Y%m%d}/{h:02d}/atmos/gfs.t{h:02d}z.pgrb2.1p00.anl"
CHAMPS = {":UGRD:10 mb:": "u10", ":TMP:10 mb:": "t10", ":HGT:10 mb:": "z10", ":VGRD:100 mb:": "v100", ":TMP:100 mb:": "t100",
          ":HGT:100 mb:": "z100"}
Z500 = {":HGT:500 mb:": "z500"}


def decoder(grib):
    """Champ 91 x 360 : 90°N à l'équateur, 0° à 359°E."""
    import eccodes
    g = eccodes.codes_new_from_message(grib)
    v, lat, lon = eccodes.codes_get_values(g), *(eccodes.codes_get(g, f"{c}OfFirstGridPointInDegrees") for c in ("latitude", "longitude"))
    eccodes.codes_release(g)
    if (lat, lon) != (90, 0):
        raise ValueError(f"grille inattendue : départ {lat}, {lon}")
    return v.reshape(181, 360)[:91]


def tranches(index, champs=CHAMPS):
    """{champ: octets} d'après l'index du fichier."""
    lignes, r = index.splitlines(), {}
    for i, l in enumerate(lignes):
        nom = next((n for motif, n in champs.items() if motif in l), None)
        if nom:
            fin = int(lignes[i + 1].split(":")[1]) - 1 if i + 1 < len(lignes) else ""
            r[nom] = f"{l.split(':')[1]}-{fin}"
    if len(r) < len(champs):
        raise ValueError(f"champs absents : {set(champs.values()) - set(r)}")
    return r


def analyse(jour, heure, champs=CHAMPS):
    url = BASE.format(j=jour, h=heure)
    return {nom: decoder(lire(url, octets)) for nom, octets in tranches(lire(url + ".idx").decode(), champs).items()}
