# Stratosphère

Suivi quotidien du vortex polaire et de l'énergie qui le perturbe, par Météo Pédagogie ([@MeteoPedagogie](https://x.com/MeteoPedagogie)).

## Situation actuelle

<!-- situation -->
- **Le 31 décembre 2026** : Vortex polaire en net ralentissement. Vent moyen de 31 m/s à 10 hPa et 60°N, soit 13 m/s de moins qu’il y a 10 jours.
- **Réchauffement majeur cet hiver** : 11 novembre 2026

**[Tous les graphiques et le détail](https://meteopedagogie.github.io/Stratosphere/)**

<a href="https://meteopedagogie.github.io/Stratosphere/"><img src="https://meteopedagogie.github.io/Stratosphere/carte.png?20270101T1812Z" width="49%" alt="Carte du vortex polaire"></a>
<a href="https://meteopedagogie.github.io/Stratosphere/"><img src="https://meteopedagogie.github.io/Stratosphere/flux.png?20270101T1812Z" width="49%" alt="Flux de chaleur et vent du vortex"></a>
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
- `src/galerie.py` : tous les graphiques sur cette page ; fichiers sur la branche `graphiques`, remplacée chaque jour
- `src/normale.py` : normale 2000-2019 d'après les archives GEFSv12 de la NOAA (une seule fois, sans clé, action « Normale »)
- `TODO.md` : décisions et prochaines étapes

Lancer à la main (Python 3) :

    pip install -r requirements.txt
    python src/observer.py && python src/blocages.py && python src/prevoir.py && python src/generer_page.py
    python -m unittest discover tests

Données : CEPMMT (données ouvertes, CC-BY-4.0) ; NOAA (GFS) ; Service météorologique du Canada (GEM, licence d'utilisation finale d'ECCC). Police : Inter (licence OFL). Traits de côte : Natural Earth.
