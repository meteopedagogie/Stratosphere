# Suivi de la stratosphère : état et suite

Mémoire du projet entre les sessions. Note de cadrage : https://claude.ai/artifact/9ZRVHdEUiCTbn4pksMKMtz

## Décisions
- Dépôt réservé à la stratosphère, français seul. Un dépôt global réunira plus tard les indices.
- Ordre de construction : état du vortex, puis flux de chaleur à 100 hPa, puis blocages. Ordre de lecture : du bas vers le haut.
- Signature obligatoire sur tous les visuels : « Réalisation : @MeteoPedagogie » et le logo ; citer les sources réelles.
- Le CEPMMT fournit 10 hPa en données ouvertes depuis le 13 mai 2026 (analyses, 50 scénarios de l'ENS et de l'AIFS-ENS). Rien avant.
- Sources : CEPMMT, GFS et GEM (Canada, depuis le 1er décembre 2026, 2 analyses par jour, serveur gardé 30 jours) à parts égales. ICON écarté : données ouvertes limitées à 30 hPa et à un jour d'archives. Pondération par la qualité plus tard, indice par indice, après correction des biais ; ne pas noter contre ERA5 seul (produit par le CEPMMT) : prendre aussi JRA-3Q et MERRA-2 comme arbitres.
- Moyenne quotidienne : analyses de 00, 06, 12 et 18 UTC.
- Réchauffement majeur : vent à 10 hPa et 60°N à l'est, de novembre à mars ; deux événements séparés d'au moins 20 jours de vent d'ouest.
- Date d'un réchauffement majeur : premier jour où toutes les sources sont à l'est (la moyenne seule basculait dès le 10 novembre, à 0,1 m/s près).
- Accord mesuré du 1er septembre au 29 décembre 2026 (120 jours), écart absolu moyen GFS-CEPMMT : vent 0,29 m/s, température 0,23 °C, flux 0,27 K·m/s. GEM-CEPMMT sur 30 jours : vent 0,38, température 0,13, flux 0,94 (GEM plus haut de 0,83 en moyenne : à surveiller).
- Contrôle : 11 novembre 2026, −2,2 m/s (CEPMMT), vent d'est le même jour dans ERA5 selon deux suivis publics.
- Géométrie : centre et étirement publiés sans étiquette « déplacé » ou « scindé » ; seuils à calibrer sur l'historique.
- « Fort » ou « faible » n'est pas employé tant que la normale manque : seule l'évolution sur 10 jours est décrite.

- Énergie par zone : six zones couvrant 360°, 45-75°N, dont la somme est le flux total (`indices.energie_par_zone`, Plumb 1985). Remplace la « part bloquée de l'Oural », jugée peu claire et incomplète par l'auteur. Accord entre sources : 0,1 à 0,6 K·m/s par zone.
- Blocage : critère absolu de Tibaldi et Molteni étendu à chaque latitude (sans normale). Annoncé net à 20 % du secteur, limité à 10 % : seuils choisis à l'œil, à calibrer sur l'historique.
- Normale ERA5 : l'essai du 30 décembre 2026 a échoué parce que le secret `CDSAPI_KEY` était vide. L'action s'arrête désormais aussitôt dans ce cas, et garde chaque année obtenue.

## Paliers
- [x] 1a. État du vortex : vent, température, carte, détection
- [x] 1b. Flux de chaleur à 100 hPa, ondes 1 et 2, moyenne sur 40 jours
- [ ] 1c. Normale ERA5 1991-2020 : code écrit, jamais exécuté ; attend le secret `CDSAPI_KEY`
- [x] 1d. Blocages nordiques à 500 hPa : Scandinavie (0-40°E), Oural (40-90°E), Alaska et nord-est du Pacifique (180-120°O), entre 50 et 75°N. Restent à faire : anomalies par rapport à la normale (à ajouter à `src/normale.py`)
- [x] 2a. Prévision à 14 jours du blocage de l'Oural, du flux et du vent (IFS 50 scénarios, AIFS 50, GEFS 31, GEPS 21), chaque modèle au même poids. IFS et AIFS partent des mêmes observations : ils ne sont pas indépendants, archivée chaque jour
- [x] 2b. Vérification : 30 calculs rejoués (1er octobre au 27 décembre 2026, un tous les 3 jours). Vent à 11-14 jours, CRPS : IFS 1,74 ; AIFS 2,35 ; GEFS 2,88 (biais +2,4 m/s). GEPS 1,56 contre 1,63 pour l'IFS, sur 6 calculs de décembre seulement
- [x] 2b bis. Pondération par indice et échéance (`src/ponderer.py`). 49 calculs notés (tous les 3 jours en octobre-novembre, chaque jour en décembre), 28 pour GEPS. Validation croisée (±14 jours exclus), CRPS du vent à 11-14 jours : 1,83 contre 1,89 à poids égaux. En décembre, avec GEPS, la synthèse bat l'IFS seul (1,58 contre 1,69) ; pas en octobre-novembre sans lui (2,03 contre 1,76)
- [x] 2b ter. Fiabilité longue (`etude/`, `data/bilan.csv`). Vent à 11-14 jours, 2006-2020, 210 calculs : GEPS et IFS se trompent autant (5,0 m/s à 3 scénarios chacun) mais GEPS estime mieux son incertitude (CRPS 0,88 fois celui de l'IFS) ; GEFS 1,18 fois, biais +3 m/s, et +9 m/s lors des fortes baisses. Hémisphère Sud 2026, 66 calculs : AIFS 1,38, GEFS 1,36
- [x] Déterministes IFS, AIFS, GFS : ajoutés jusqu'à 10 jours (CRPS du vent 6-10 jours : 1,00 contre 1,04) ; au-delà, aucun gain. GEM écarté (biais +3 m/s)
- [ ] Relancer `etude/bilan.py` quand les 8 dates supplémentaires et les années 2021-2024 (action « Rejeux S2S ») sont arrivées. Même étude à faire pour le flux de chaleur
- Écartés : ICON (30 hPa), AIGEFS de la NOAA (sommet à 50 hPa), ensemble du Met Office (une semaine d'échéance)
- [ ] 2c. NAM par niveau, température à 10 hPa prévue
- [ ] 3. Impact en Europe : statistiques propres au vortex ; la combinaison avec la MJO ira dans le dépôt global

## Semaines 1 à 5 (31 décembre 2026)
- [x] Excès de confiance : le mélange des modèles le corrige déjà (fourchette 8/10 juste 77 à 80 % du temps, 264 prévisions, 16 hivers) ; écarter encore les scénarios donnerait 94 % : on n'y touche pas (`etude/dispersion.py`)
- [x] Biais de la NOAA retiré : 1,0 m/s à 6-10 jours, 2,2 m/s à 11-14 jours (version 2020-2026)
- [x] GEFS à 2-5 semaines, 335 prévisions, 20 hivers (`etude/noter_longue.py`, `data/longue/bilan.csv`) : gain sur la saison seule 69, 45, 29, 19 % pour les semaines 2, 3, 4, 5 ; biais +2 à +4 m/s ; ruptures : gain 62, 27, 16, 10 % (semaine 5 : non significatif)
- [x] Rejeux et temps réel des autres modèles S2S (`src/multimodele.py`, groupe `s2s`, une demande à la fois ; la clé sert aussi au dépôt MJO) : France, Corée, Royaume-Uni, Japon, Chine, Russie, IFS, NCEP
- [x] Poids par modèle et par semaine, semaines 3 et 4 sur la page (`src/semaines.py`, `etude/melange_long.py`) : gain du mélange sur la saison 76, 44, 15, 0 % (semaines 2 à 5, 42 cas, 14 hivers). Fourchette 8/10 juste 64-67 % du temps avec les petits ensembles rejoués : à élargir un peu
- [x] `semaines.yml` télécharge chaque nuit les modèles S2S utilisés, un par un
- [ ] Français (CNRM) : ne pas utiliser pour l'instant. Dès le premier jour des rejeux du 25 décembre, le vent vaut environ la moitié du vent observé (le coréen, lu avec le même programme, est juste). Confirmé en temps réel (calcul du 24 décembre : 19 m/s contre 38 observés). Demander 10, 50 hPa sans découpage géographique et une autre version pour savoir si c'est l'archive ou la lecture
- Première notation S2S (décembre-janvier, départs différents) : Canada premier en semaine 2 (gain 79 % contre 69 % pour GEFS), à égalité avec GEFS en semaine 3 ; Corée 34 % en semaine 3, 11 % en semaine 4 ; Chine (CMA) 41 et 26 % ; Russie 40 et 13 % ; NCEP : 5 hivers seulement
- [x] Flux de chaleur, GEFS, 335 départs, 20 hivers (`etude/flux.py`, `etude/noter_flux.py`) : gain sur la saison 79 % (1-5 jours), 45 % (6-10), 21 % (11-14) ; presque pas de biais (−0,6 à −0,8), rien à corriger. Au-delà de 10 jours, les pics au-dessus de 25 sont prévus 10 K·m/s trop bas en moyenne (en partie normal : on trie sur l'observé)
- [x] Fourchettes des semaines 3-4 : élargies, elles sont plus souvent justes (67 % à 74 %) mais le score se dégrade hors échantillon en semaine 3 (+0,09) et ne bouge pas de façon sûre en semaine 4. Non adopté, l'avertissement reste sur la page
- [x] Français, écarté définitivement : ses niveaux sont décalés dans la base S2S. L'étiquette 10 hPa contient le 50 hPa (0,3 m/s d'écart, corrélation 1,00, 42 cas), l'étiquette 50 hPa le 100 hPa, et ainsi de suite ; le vrai 10 hPa n'est sous aucune étiquette (`etude/francais.py`, `etude/francais_noaa.py`, rejeux version juin 2025). À rouvrir si la base corrige ses fichiers
- [x] Normale 2000-2019 faite avec les archives libres de la NOAA (`src/normale.py`), à la place d'ERA5 qui restait en attente ; demandes ERA5 retirées
- Refus Copernicus « Maximum number queued requests » dans la nuit du 31 décembre : aucune demande S2S de la clé n'était en attente le lendemain matin, donc saturation du service et non du dépôt MJO

## Descente vers le sol (1er janvier 2027)
- [x] Histoire : ERA5 1959-2022 libre (WeatherBench2), 34 ruptures de novembre à février ; 23 descendent jusqu'au sol (68 %, contre 9 % aux mêmes dates sans rupture). Signal à 100 hPa en deuxième semaine : 4 sur 12 s'il est faible, 19 sur 22 sinon (`etude/descente_passee.py`)
- [x] Europe, jours 15 à 49 : Nord plus froid (−1,2 °C, 74 % des cas contre 32 %), Ouest peu net (59 % contre 43 %), Sud sans effet
- [x] 11 novembre 2026 : fort jusqu'à 15 km (+1,6 écart-type en deuxième semaine), perceptible vers 5 à 9 km, jamais établi au sol
- [x] `src/descente.py` et graphique `descente.png` chaque jour ; quatre ensembles à 15 jours
- [ ] Noter ces prévisions au sol et à 100 hPa quand il y aura assez de cas ; rejeux possibles avec GEFSv12 (HGT)
- [x] NOAA contre ERA5, flux, 3 024 jours d'hiver : −0,65 K·m/s, corrélation 0,99. Température NOAA contre CEPMMT cet hiver : +0,2 °C (122 jours) ; contre ERA5 à 10 hPa : à faire quand la normale Copernicus arrive
- [ ] Normale Copernicus 1991-2020 en tâche de fond (`src/era5.py`, `era5.yml`, toutes les 3 h)
- [x] Intensité au sol, jours 8 à 52 (écarts-types) : trace nette (> 0,5) 56 % des ruptures contre 21 % toutes années ; forte (> 1) 15 % contre 4 % ; moyenne 0,46 au sol contre 0,82 à 100 hPa. Même ordre que la NOAA (Butler et Ciasto, janvier 2024 : environ deux tiers)
- [x] Fiabilité GEFS de la calotte, 335 départs, 20 hivers : gain à 100 hPa 90, 63, 41, 32, 26 % (semaines 1 à 5) ; au sol 78, 34, 10, 5, 5 %. Biais au sol +0,2 et +0,35 écart-type (semaines 1 et 2), retiré
- [x] `src/calotte_s2s.py` : calotte à 50, 100, 500, 1000 hPa dans cinq modèles S2S chaque nuit
- [ ] Rejeux S2S de la calotte (six modèles), puis poids par modèle et semaines 3 à 5 sur la page

## Position de l'anticyclone (1er janvier 2027)
- [x] Cartes ERA5 1959-2022 à 500 hPa, 850 hPa et 2 m sur la branche `donnees` (`etude/cartes_era5.py`), étude `etude/position_passee.py`, suivi `src/position.py`, graphique `position.png`
- [x] Vrai froid en France (20 % les plus froids à 850 hPa) : 1 % si l'anticyclone est centré sur l'Europe (36-57°N, 3°O-30°E), 47 % s'il est entre Groenland et mer de Norvège ou sur l'Atlantique Nord ; appris sur une époque, vérifié sur l'autre
- [x] Après 34 ruptures (jours 8 à 52) : vrai froid France 22 % contre 21 % tous hivers et 18 % sans rupture ; Allemagne-Alpes 24 % contre 21 % et 17 % ; anticyclone sur l'Europe plus rare (12 % contre 18 %), position favorable inchangée (20 %)
- [x] 1er au 10 décembre 2026 : altitude à 500 hPa jusqu'à +212 m sur la France le 7, +2,9 °C à 850 hPa, −4,3 °C à 2 m : froid de basse couche
- [x] Fiabilité (`etude/position_rejeux.py`, `etude/noter_position.py`, 335 prévisions GEFSv12, 20 hivers), gain sur la fréquence habituelle aux jours 1-5, 6-10, 11-15, 16-20, 21-25 : vrai froid France 88, 54, 27, 15, −4 % ; position favorable 81, 35, 2, 7, 5 % ; position sur l'Europe 71, 37, 6, 2, 11 %. Carte limitée aux jours 6 à 10 ; semaines 3 et 4 non retenues pour la position
- [x] État à 500 hPa au moment de la rupture (Aléoutiennes, Oural, Groenland, Europe) : aucun lien solide avec la suite sur 34 cas ; seul signal, un anticyclone déjà présent sur l'Europe, suivi de plus de vrai froid en France (30 % contre 14 %), à confirmer (un test sur seize)
- [ ] Distinguer vortex déplacé et vortex scindé ; lien avec la MJO

## Ce qui décide de la position (1er janvier 2027)
- [x] Vortex scindé (9) ou déplacé (25), d'après les ondes 1 et 2 à 50 hPa : pas de différence nette pour le vrai froid en France (17 % contre 24 %, p = 0,33). Ni le secteur de l'anticyclone à 15 km ni la situation à 500 hPa ne l'annoncent de façon fiable
- [x] MJO (dépôt MJO, 1991-2022) : phases 2-3 suivies de moins de vrai froid en France (11 à 15 % contre 20 %), 6-7 d'un peu plus (25 %) ; aucun gain hors échantillon, non retenu
- [x] Vortex à 100 hPa, 1959-2022 : vrai froid France aux jours 13 à 22, 24 % s'il est affaibli, 16 % s'il est fort ; écart plus petit avant 1991 (+4 à 6 points) qu'après (+8 à 14) ; gain de prévision hors échantillon presque nul. Un penchant, pas une prévision
- [x] Descente, poids par modèle (`etude/noter_calotte.py`) : IFS premier (100 hPa 67, 46, 24 % aux semaines 2, 3, 4 ; sol 42, 23, 12 %), puis Canada et NOAA. Semaines 3 et 4 à 15 km sur la page

## Alignement et régimes (1er janvier 2027)
- [x] Alignement (`etude/alignement_passe.py`, `src/alignement.py`) : rupture dans les 15 jours 3, 9, 19, 41 % avec 0, 1, 2, 3 signaux (habituel 9 %), vrai avant comme depuis 1991 (45 et 36 % avec trois). Jugé hiver par hiver : gain de 15 % à 1-10 jours, presque tout par l'énergie ; rien au-delà de 10 jours. Les blocages seuls n'apportent presque rien
- [x] Régimes du dépôt MJO repris tels quels (`data/position/modele_regimes.npz`, 90 % de jours identiques) ; si le dépôt MJO refait son modèle, recopier le fichier
- [x] Régime et position (`etude/regimes_position.py`) : la position explique mieux le vrai froid en France que le nom du régime (gain hors échantillon 13 % contre 8 %, 15 % ensemble). Anticyclone sur l'Europe : 0 à 1 % de vrai froid dans tous les régimes
- [x] Vortex à 15 km et régimes : deux à trois semaines après, NAO− 31 à 33 % s'il est affaibli, 10 à 14 % s'il est fort ; NAO+ 20 à 24 % contre 38 à 40 %. Après 24 ruptures depuis 1979 : NAO− 30 % contre 21 % d'habitude

- [x] Tous les graphiques visibles sur la page d'accueil du dépôt (`src/galerie.py`), fichiers sur la branche `graphiques`, remplacée chaque jour par un seul enregistrement (même système que le dépôt MJO)

## Trajet de l'anomalie anticyclonique, de 30 à 5 km (1er janvier 2027)
Demande : prévoir où se place l'anomalie dans la stratosphère avec le réchauffement, puis où elle descend. La carte des anticyclones à 500 hPa (`position.png`) ne répondait pas à la question : retirée, le tableau du vrai froid est gardé.
- [x] `src/trajet.py` : cartes à 10, 50, 100 et 500 hPa jusqu'à 35 jours ; IFS, AIFS, GEFS, GEPS puis S2S (IFS), GEFS, GEPS du jeudi ; graphiques `trajet.png` et `colonne.png`
- [x] Normale ERA5 1979-2022 de 10 à 500 hPa, cartes à 10, 30 et 200 hPa sur la branche `donnees` (`etude/cartes_haut.py`)
- [x] Même région au même moment (`etude/colonne_passee.py`, hasard 27 %) : 30 -> 20 km 72 %, 20 -> 15 km 76 %, 15 -> 5 km 56 %, 30 -> 5 km 26 %. Dix jours plus tard : plus de lien entre 15 et 5 km
- [x] Fiabilité de la position (335 prévisions GEFSv12, `data/trajet/bilan.csv`) : erreur médiane aux jours 16-20 de 1 100 km à 30 et 20 km, 1 600 km à 15 km, 3 100 km à 5 km ; hasard 2 700 à 4 100 km
- [x] Découpage du vortex vérifié sur les ruptures passées : déplacé (centre au sud de 66°N) 5 % des périodes d'hiver, scindé 2 %
- [ ] Poids par modèle et par altitude (parts égales pour l'instant) ; animation jour par jour à 10 hPa

## Contrôle du 1er janvier 2027 et suite
- [x] Repère « d'habitude » des semaines 3 et 4 : calculé à ± 10 jours (une seule semaine par hiver donnait une médiane qui sautait de 32 à 17 m/s en une semaine)
- [x] Échec de la nuit du 1er janvier (`semaines.yml`) : file S2S occupée par nos études ; réussi depuis
- Mémoire de la calotte (1/e, 64 hivers) : 21 jours à 10 hPa, 30 à 100 hPa, 20 à 200 hPa, 9 à 500 hPa. Même région : 100 -> 200 hPa 64 %, 200 -> 500 hPa 88 % ; la perte se fait à la tropopause
- [ ] Plus tard, après l'intégration des autres grands indices (décision de l'utilisateur) : part dynamique. 1) inversion du tourbillon potentiel : effet à 5 km de l'anomalie prévue en stratosphère ; 2) propagation des ondes (flux d'Eliassen-Palm, indice de réfraction) ; 3) pondération des scénarios, seulement si elle améliore les hivers passés
- [x] Température à 10 hPa, 60-90°N (`src/temperature.py`, `temperature.png`) : observée, normale, prévue jusqu'à 35 jours ; retirée du graphique du vent
- [ ] Noter cette prévision de température sur les hivers passés (GEFSv12)
