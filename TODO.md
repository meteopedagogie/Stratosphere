# Suivi de la stratosphère : état et suite

Mémoire du projet entre les sessions. Note de cadrage : https://claude.ai/artifact/9ZRVHdEUiCTbn4pksMKMtz

## Décisions
- Dépôt réservé à la stratosphère, français seul. Un dépôt global réunira plus tard les indices.
- Ordre de construction : état du vortex, puis flux de chaleur à 100 hPa, puis blocages. Ordre de lecture : du bas vers le haut.
- Signature obligatoire sur tous les visuels : « Réalisation : @MeteoPedagogie » et le logo ; citer les sources réelles.
- Le CEPMMT fournit 10 hPa en données ouvertes depuis le 13 mai 2026 (analyses, 50 scénarios de l'ENS et de l'AIFS-ENS). Rien avant.
- Sources : CEPMMT et GFS à parts égales. À ajouter si le 10 hPa est fourni : ICON (DWD), GEM (Canada). Pondération par la qualité plus tard, indice par indice, après correction des biais ; ne pas noter contre ERA5 seul (produit par le CEPMMT) : prendre aussi JRA-3Q et MERRA-2 comme arbitres.
- Moyenne quotidienne : analyses de 00, 06, 12 et 18 UTC.
- Réchauffement majeur : vent à 10 hPa et 60°N à l'est, de novembre à mars ; deux événements séparés d'au moins 20 jours de vent d'ouest.
- Date d'un réchauffement majeur : premier jour où toutes les sources sont à l'est (la moyenne seule basculait dès le 10 novembre, à 0,1 m/s près).
- Accord mesuré du 1er septembre au 29 décembre 2026 (120 jours), écart absolu moyen GFS-CEPMMT : vent 0,29 m/s, température 0,23 °C, flux 0,27 K·m/s.
- Contrôle : 11 novembre 2026, −2,2 m/s (CEPMMT), vent d'est le même jour dans ERA5 selon deux suivis publics.
- Géométrie : centre et étirement publiés sans étiquette « déplacé » ou « scindé » ; seuils à calibrer sur l'historique.
- « Fort » ou « faible » n'est pas employé tant que la normale manque : seule l'évolution sur 10 jours est décrite.

## Paliers
- [x] 1a. État du vortex : vent, température, carte, détection
- [x] 1b. Flux de chaleur à 100 hPa, ondes 1 et 2, moyenne sur 40 jours
- [ ] 1c. Normale ERA5 1991-2020 : code écrit, jamais exécuté ; attend le secret `CDSAPI_KEY`
- [ ] 1d. Blocages nordiques à 500 hPa (Oural, Scandinavie, Alaska et nord-est du Pacifique)
- [ ] 2. Prévision de chaque maillon par les ensembles, NAM, vérification
- [ ] 3. Impact en Europe : statistiques propres au vortex ; la combinaison avec la MJO ira dans le dépôt global
