"""Lecture des analyses du CEPMMT (modèle IFS, données ouvertes), hémisphère Nord, grille de 1°."""
import json
import random
import time
import urllib.request

import numpy as np

CHEMIN = "{j:%Y%m%d}/{h:02d}z/ifs/0p25/oper/{j:%Y%m%d}{h:02d}0000-0h-oper-fc"
# Même fichier sur trois serveurs : l'un d'eux refuse parfois les lectures (erreur 503).
SERVEURS = ("https://storage.googleapis.com/ecmwf-open-data/", "https://ecmwf-forecasts.s3.eu-central-1.amazonaws.com/",
            "https://data.ecmwf.int/forecasts/")
CYCLES = (0, 6, 12, 18)
CHAMPS = {("u", "10"): "u10", ("t", "10"): "t10", ("gh", "10"): "z10", ("v", "100"): "v100", ("t", "100"): "t100", ("gh", "100"): "z100"}
Z500 = {("gh", "500"): "z500"}
LATITUDES, LONGITUDES = np.arange(90, -1, -1.0), np.arange(0, 360, 1.0)


def lire(url, octets=None, essais=7):
    for essai in range(essais):
        try:
            entetes = {"Range": f"bytes={octets}"} if octets else {}
            with urllib.request.urlopen(urllib.request.Request(url, headers=entetes), timeout=60) as r:
                return r.read()
        except OSError as e:
            if essai == essais - 1 or getattr(e, "code", None) in (403, 404):
                raise
            time.sleep(min(2 ** essai, 20) + random.random())


def decoder(grib):
    """Champ 91 x 360 : 90°N à l'équateur, 0° à 359°E."""
    import eccodes
    g = eccodes.codes_new_from_message(grib)
    v = eccodes.codes_get_values(g).reshape(721, 1440)
    premiere = eccodes.codes_get(g, "longitudeOfFirstGridPointInDegrees")
    eccodes.codes_release(g)
    return np.roll(v, int(round((premiere % 360) / 0.25)), axis=1)[:361:4, ::4]


def analyse(jour, heure, champs=CHAMPS):
    """{champ: tableau}, lu sur le premier serveur qui répond ; ValueError si un champ manque partout."""
    for i, serveur in enumerate(SERVEURS):
        try:
            return lire_analyse(serveur + CHEMIN.format(j=jour, h=heure), champs)
        except (OSError, ValueError):
            if i == len(SERVEURS) - 1:
                raise


def lire_analyse(base, champs):
    index = [json.loads(l) for l in lire(base + ".index", essais=3).decode().splitlines()]
    voulus = {champs[c]: m for m in index if (c := (m["param"], m.get("levelist"))) in champs}
    if len(voulus) < len(champs):
        raise ValueError(f"champs absents : {set(champs.values()) - set(voulus)}")
    return {nom: decoder(lire(base + ".grib2", f"{m['_offset']}-{m['_offset'] + m['_length'] - 1}", 3)) for nom, m in voulus.items()}
