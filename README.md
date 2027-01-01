# Stratosphère

Suivi quotidien du vortex polaire et de l'énergie qui le perturbe, par Météo Pédagogie ([@MeteoPedagogie](https://x.com/MeteoPedagogie)).

## Situation actuelle

<!-- situation -->
- **Le 31 décembre 2026** : Vortex polaire en net ralentissement. Vent moyen de 31 m/s à 10 hPa et 60°N, soit 13 m/s de moins qu’il y a 10 jours.
- **Réchauffement majeur cet hiver** : 11 novembre 2026

**[La page complète, avec les explications](https://meteopedagogie.github.io/Stratosphere/)**

**[Les fichiers des graphiques](https://github.com/meteopedagogie/Stratosphere/tree/graphiques)**

### Le vent à 10 hPa : les deux prochaines semaines

<a href="https://github.com/meteopedagogie/Stratosphere/blob/graphiques/prevision.png"><img src="https://raw.githubusercontent.com/meteopedagogie/Stratosphere/graphiques/prevision.png?20270101T2300Z" width="700" alt="Vent du vortex à 10 hPa et 60°N, observé puis prévu. Vortex : affaiblissement net pour 3 modèles sur 4."></a>

### Le flux de chaleur : les deux prochaines semaines

<a href="https://github.com/meteopedagogie/Stratosphere/blob/graphiques/prevision_flux.png"><img src="https://raw.githubusercontent.com/meteopedagogie/Stratosphere/graphiques/prevision_flux.png?20270101T2300Z" width="700" alt="Flux de chaleur à 100 hPa, zone par zone et total, observé puis prévu."></a>

### La température à 30 km d’altitude

<a href="https://github.com/meteopedagogie/Stratosphere/blob/graphiques/temperature.png"><img src="https://raw.githubusercontent.com/meteopedagogie/Stratosphere/graphiques/temperature.png?20270101T2300Z" width="700" alt="Température autour du pôle à 10 hPa : observée depuis le 1er octobre, puis prévue, comparée à la normale."></a>

### Comment la stratosphère va évoluer

<a href="https://github.com/meteopedagogie/Stratosphere/blob/graphiques/trajet.png"><img src="https://raw.githubusercontent.com/meteopedagogie/Stratosphere/graphiques/trajet.png?20270101T2300Z" width="700" alt="Cartes à 30 km d’altitude : anomalies anticyclonique et dépressionnaire aujourd’hui et pour les quatre prochaines semaines, avec le bord du vortex."></a>

### Semaines 3 et 4 : la tendance

<a href="https://github.com/meteopedagogie/Stratosphere/blob/graphiques/semaines.png"><img src="https://raw.githubusercontent.com/meteopedagogie/Stratosphere/graphiques/semaines.png?20270101T2300Z" width="700" alt="Vent moyen prévu pour les semaines 3 et 4, synthèse et modèles."></a>

### Est-ce que ça descend jusqu’au sol ?

<a href="https://github.com/meteopedagogie/Stratosphere/blob/graphiques/descente.png"><img src="https://raw.githubusercontent.com/meteopedagogie/Stratosphere/graphiques/descente.png?20270101T2300Z" width="700" alt="Écart à la normale du tourbillon polaire de 30 km d’altitude jusqu’au sol, observé puis prévu."></a>

### Où l’anomalie anticyclonique va-t-elle descendre ?

<a href="https://github.com/meteopedagogie/Stratosphere/blob/graphiques/colonne.png"><img src="https://raw.githubusercontent.com/meteopedagogie/Stratosphere/graphiques/colonne.png?20270101T2300Z" width="700" alt="Coupe d’ouest en est, de 30 à 5 km d’altitude : régions où l’anomalie anticyclonique est prévue, à trois échéances."></a>

### L’état du vortex depuis octobre

<a href="https://github.com/meteopedagogie/Stratosphere/blob/graphiques/carte.png"><img src="https://raw.githubusercontent.com/meteopedagogie/Stratosphere/graphiques/carte.png?20270101T2300Z" width="700" alt="Carte de l’altitude du niveau 10 hPa sur l’hémisphère Nord, avec le bord et le centre du vortex polaire."></a>

<a href="https://github.com/meteopedagogie/Stratosphere/blob/graphiques/vortex.png"><img src="https://raw.githubusercontent.com/meteopedagogie/Stratosphere/graphiques/vortex.png?20270101T2300Z" width="700" alt="Vent à 10 hPa et 60°N depuis le 1er octobre."></a>

### Le flux de chaleur depuis octobre

<a href="https://github.com/meteopedagogie/Stratosphere/blob/graphiques/flux.png"><img src="https://raw.githubusercontent.com/meteopedagogie/Stratosphere/graphiques/flux.png?20270101T2300Z" width="700" alt="Flux de chaleur à 100 hPa depuis le 1er octobre."></a>

### D’où vient l’énergie

<a href="https://github.com/meteopedagogie/Stratosphere/blob/graphiques/blocages.png"><img src="https://raw.githubusercontent.com/meteopedagogie/Stratosphere/graphiques/blocages.png?20270101T2300Z" width="700" alt="Carte des crêtes et des creux à 500 hPa, avec l’énergie montante de chaque zone. Énergie montante : Sibérie orientale en tête."></a>

<a href="https://github.com/meteopedagogie/Stratosphere/blob/graphiques/zones.png"><img src="https://raw.githubusercontent.com/meteopedagogie/Stratosphere/graphiques/zones.png?20270101T2300Z" width="700" alt="Énergie montante de chaque zone et total, depuis le 1er octobre."></a>
<!-- /situation -->

## Fonctionnement

Chaque jour, GitHub Actions lit les analyses de la veille du CEPMMT (IFS), de la NOAA (GFS) et du Canada (GEM), calcule les indices de chaque source (`data/sources/`), enregistre leur moyenne à parts égales dans `data/indices.csv` et publie https://meteopedagogie.github.io/Stratosphere/.

- `src/cep.py`, `src/gfs.py` et `src/gem.py` : lecture des modèles
- `src/indices.py` : vent, température, flux de chaleur, géométrie du vortex
- `src/observer.py` : mise à jour quotidienne
- `src/blocages.py` : blocages nordiques à 500 hPa (Scandinavie, Oural, Alaska)
- `src/prevoir.py` : prévisions d'ensemble (CEPMMT IFS et AIFS, NOAA GEFS, Canada GEPS), archivées dans `data/previsions/`
- `src/noter.py` : erreur de chaque modèle selon l'échéance (`data/notes.csv`)
- `src/ponderer.py` : poids de chaque modèle d'après ces notes
- `src/etat.py` : description en mots et détection des réchauffements majeurs
- `src/graphiques.py`, `src/signature.py`, `src/generer_page.py` : visuels, page, `docs/synthese.json` et situation ci-dessus
- `src/temperature.py` : température à 10 hPa prévue jusqu'à 35 jours (`data/temperature/`)
- `src/trajet.py` : anomalies anticycloniques et dépressionnaires prévues à 30, 20, 15 et 5 km d'altitude, jusqu'à 35 jours (`data/trajet/`)
- `src/galerie.py` : tous les graphiques sur cette page ; fichiers sur la branche `graphiques`, remplacée chaque jour
- `src/normale.py` : normale 2000-2019 d'après les archives GEFSv12 de la NOAA (une seule fois, sans clé, action « Normale »)
- `TODO.md` : décisions et prochaines étapes

Lancer à la main (Python 3) :

    pip install -r requirements.txt
    python src/observer.py && python src/blocages.py && python src/prevoir.py && python src/generer_page.py
    python -m unittest discover tests

Données : CEPMMT (données ouvertes, CC-BY-4.0) ; NOAA (GFS) ; Service météorologique du Canada (GEM, licence d'utilisation finale d'ECCC). Police : Inter (licence OFL). Traits de côte : Natural Earth.
