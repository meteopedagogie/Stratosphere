"""Construit docs/index.html, docs/synthese.json, les graphiques et la situation du README."""
import json
import sys
from datetime import datetime, timezone

import numpy as np
import pandas as pd

import blocages
import deterministes
import etat
import graphiques
import indices
import noter
import observer
import ponderer
import position
import alignement
import descente
from galerie import galerie
import prevoir
import trajet
import semaines
import temperature
from etat import date_fr, nombre
from observer import DONNEES, lire_carte, lire_serie, lire_sources

DOCS, README = graphiques.DOCS, graphiques.RACINE / "README.md"
SITE = "https://meteopedagogie.github.io/Stratosphere/"
RETARD_MAX = 2


def lire_normales():
    """{indice: table mois-jour (moyenne, p10, p90)} ; vide tant que la normale n'est pas calculée."""
    f = DONNEES / "normale.csv"
    if not f.exists():
        return {}
    return {nom: t.set_index("jour")[["moyenne", "p10", "p90"]] for nom, t in pd.read_csv(f, dtype={"jour": str}).groupby("indice")}


NOMS = {"cep": "CEPMMT", "gfs": "NOAA", "gem": "Canada"}
MESURES = {"vent": ("Vent à 60°N", "m/s"), "temperature": ("Température du pôle", "°C"), "flux": ("Flux de chaleur", "K·m/s")}


def accord_sources(jour):
    """{indice: {source: valeur du jour, écart habituel}}. Écart habituel : du plus haut au plus bas, en moyenne sur les jours communs."""
    t = {n: x for n, x in lire_sources().items() if jour in x.index}
    if len(t) < 2:
        return None
    r = {}
    for i in MESURES:
        c = pd.DataFrame({n: x[i] for n, x in t.items()}).dropna()
        r[i] = {**{NOMS[n]: float(c.loc[jour, n]) for n in t}, "ecart_habituel": round(float((c.max(axis=1) - c.min(axis=1)).mean()), 2)}
    return r


def section_zones(bloc, jour, serie):
    if not len(bloc) or jour not in bloc.index:
        return ""
    v, d, c = f"{jour:%Y%m%d}", serie.loc[jour], bloc.loc[jour]
    lignes = "\n".join(f"<tr><td>{graphiques.ZONES[n]}</td><td>{'crête' if c[f'crete_{n}'] > 0 else 'creux'} ({nombre(c[f'crete_{n}'])} m)</td><td>{nombre(d[f'energie_{n}'])}</td></tr>"
                       for n in sorted(indices.ZONES, key=lambda n: -d[f"energie_{n}"]))
    return f"""<section>
<h2>D’où vient l’énergie</h2>
<p class="discret">On découpe l’hémisphère en six zones, entre 45 et 75°N, et on mesure l’énergie qui passe vers la stratosphère au-dessus de chacune. La somme des six donne le flux total.</p>
<a href="blocages.png"><img src="blocages.png?{v}" width="1600" height="1660" alt="Carte des crêtes et des creux à 500 hPa, avec l’énergie montante de chaque zone. {graphiques.titre_zones(d)}."></a>
<div class="tableau"><table>
<thead><tr><th>Zone, le {date_fr(jour, False)}</th><th>Circulation à 500 hPa</th><th>Énergie montante (K·m/s)</th></tr></thead>
<tbody>
{lignes}
</tbody>
</table></div>
<p class="discret">Couleurs de la carte. Rouge : crêtes, où dominent les anticyclones. Bleu : creux. Hachures : anticyclones de blocage. L’énergie ne monte pas toujours juste au-dessus de l’anticyclone :
elle se décale souvent vers l’est, et ce sont les crêtes et les creux ensemble qui forment l’onde. Une valeur négative signale de l’énergie renvoyée vers le bas.</p>
<a href="zones.png"><img src="zones.png?{v}" width="1600" height="1360" alt="Énergie montante de chaque zone et total, depuis le 1er octobre."></a>
</section>"""


def resumer_previsions(modeles, reglages, tout, calculs):
    """Chiffres clés du vent prévu : synthèse pondérée, puis chaque modèle avec son erreur passée et son poids."""
    e, longue = noter.erreurs(), noter.TRANCHES[-1]
    e = e[(e["indice"] == "vent") & e["echeance"].between(*longue)]
    q = ponderer.quantiles(ponderer.appliquer(tout, reglages, "vent", calculs))
    poids = reglages.get(("vent", longue), {m: 1 / len(modeles) for m in modeles})
    r = {}
    for m, (calcul, x) in modeles.items():
        notes = e[e["modele"] == m]
        r[prevoir.COURTS[m]] = {"calcul": f"{calcul:%Y-%m-%d}", "scenarios": int(x["membre"].nunique()),
                                "vent_median_fin": round(float(x[x["date"] == q.index[-1]]["vent"].median()), 1),
                                "probabilite_vent_est": round(100 * prevoir.probabilite_est(x)), "poids": round(100 * poids[m]),
                                "erreur_vent_11_14_jours": round(float(notes["ecart"].abs().mean()), 1) if len(notes) else None,
                                "cas_notes": ponderer.cas_independants(notes["calcul"].unique())}
    det = {}
    for m, nom in deterministes.SYNTHESE.items():
        x = tout[tout["modele"] == f"{m}_det"].set_index("date")["vent"]
        if len(x):
            j10 = calculs[f"{m}_det"] + pd.Timedelta(days=10)
            det[nom] = {"jour_10": f"{j10:%Y-%m-%d}", "vent_jour_10": round(float(x[j10]), 1), "vent_fin": round(float(x.iloc[-1]), 1)}
    return {"deterministes": det, "fin": f"{q.index[-1]:%Y-%m-%d}", "vent_synthese_fin": {"p10": round(float(q[0.1].iloc[-1]), 1), "mediane": round(float(q[0.5].iloc[-1]), 1), "p90": round(float(q[0.9].iloc[-1]), 1)},
            "probabilite_vent_est": round(sum(100 * poids[m] * prevoir.probabilite_est(x) for m, (_, x) in modeles.items())), "modeles": r}


def section_deterministes(d):
    if not d:
        return ""
    jour = date_fr(pd.Timestamp(next(iter(d.values()))["jour_10"]), False)
    liste = ", ".join(f"{n} {nombre(x['vent_jour_10'])} m/s" for n, x in d.items())
    return f"<p>Modèles déterministes (un seul scénario, plus détaillé) pour le {jour} : {liste}. Ils entrent dans la synthèse jusqu’à 10 jours ; au-delà, ils n’améliorent plus la prévision.</p>"


def section_prevision(p, jour, titre):
    if not p:
        return ""
    lignes = "\n".join(f"<tr><td>{n}</td><td>{nombre(x['vent_median_fin'])} m/s</td><td>{x['probabilite_vent_est']} %</td>"
                       f"<td>{nombre(x['erreur_vent_11_14_jours'], 1) + ' m/s' if x['cas_notes'] else 'pas encore'} ({x['cas_notes']})</td><td>{x['poids']} %</td></tr>"
                       for n, x in p["modeles"].items())
    fin, v = date_fr(pd.Timestamp(p["fin"]), False), p["vent_synthese_fin"]
    return f"""<section>
<h2>Le vent à 10 hPa : les deux prochaines semaines</h2>
<a href="prevision.png"><img src="prevision.png?{jour:%Y%m%d%H}" width="1600" height="1080" alt="Vent du vortex à 10 hPa et 60°N, observé puis prévu. {titre}."></a>
<p>Synthèse pour le {fin} : un vent de {nombre(v["mediane"])} m/s, entre {nombre(v["p10"])} et {nombre(v["p90"])} dans 8 scénarios sur 10. Probabilité d’un passage en vent d’est d’ici là : {p["probabilite_vent_est"]} %.</p>
<div class="tableau"><table>
<thead><tr><th>Modèle</th><th>Vent médian le {fin}</th><th>Scénarios avec vent d’est</th><th>Erreur passée (cas notés)</th><th>Poids</th></tr></thead>
<tbody>
{lignes}
</tbody>
</table></div>
{section_deterministes(p["deterministes"])}
<p class="discret">Erreur passée : écart moyen entre le vent prévu 11 à 14 jours à l’avance et le vent observé depuis octobre 2026. Les poids s’appuient aussi sur 15 à 17 hivers
de prévisions rejouées (IFS, Canada, NOAA) et sur l’hiver austral 2026 (IFS, AIFS, NOAA). Ils changent selon l’indice et l’échéance. La NOAA voit un vortex un peu trop fort : la synthèse lui retire 1 m/s à 6-10 jours et 2,2 m/s à 11-14 jours.
IFS et AIFS : modèles du CEPMMT (Europe), le second fondé sur l’intelligence artificielle.</p>
</section>
<section>
<h2>Le flux de chaleur : les deux prochaines semaines</h2>
<a href="prevision_flux.png"><img src="prevision_flux.png?{jour:%Y%m%d%H}" width="1600" height="1200" alt="Flux de chaleur à 100 hPa, zone par zone et total, observé puis prévu."></a>
<p class="discret">C’est l’énergie qui monte vers la stratosphère. Quand elle reste forte plusieurs jours, elle freine le vent du vortex, souvent avec quelques jours de retard.</p>
</section>"""


def section_semaines(r, maintenant):
    if not r:
        return ""
    noms = sorted(r[0]["modeles"], key=lambda n: -r[0]["modeles"][n]["poids"])
    lignes = "\n".join(f"<tr><td>{n}</td>" + "".join(f"<td>{x['modeles'][n]['probabilite_vent_est']} %</td><td>{x['modeles'][n]['poids']} %</td>" if n in x["modeles"] else "<td>–</td><td>–</td>" for x in r) + "</tr>" for n in noms)
    phrases = " ".join(f"{semaines.plage(x)} : {x['probabilite_vent_est']} % de risque de vent d’est pendant au moins un jour, contre {x['saison']['probabilite_vent_est']} % d’habitude." for x in r)
    fiable = " et ".join(f"{x['fiabilite']} % en semaine {x['semaine']}" for x in r)
    return f"""<section>
<h2>Semaines 3 et 4 : la tendance</h2>
<a href="semaines.png"><img src="semaines.png?{maintenant:%Y%m%d%H}" width="1600" height="1240" alt="Vent moyen prévu pour les semaines 3 et 4, synthèse et modèles."></a>
<p>{phrases}</p>
<div class="tableau"><table>
<thead><tr><th>Modèle</th>{"".join(f"<th>Vent d’est, semaine {x['semaine']}</th><th>Poids</th>" for x in r)}</tr></thead>
<tbody>
{lignes}
</tbody>
</table></div>
<p class="discret">À cette distance, c’est une tendance, pas une prévision jour par jour. Sur 14 hivers passés, ce mélange de modèles réduit l’erreur, par rapport à la seule connaissance de la saison, de {fiable}. Au-delà, il n’apporte plus rien.
Les scénarios y sont un peu trop serrés : la réalité sort plus souvent de la fourchette que prévu. Certains modèles arrivent avec quelques jours de retard, et leur poids en tient compte.</p>
</section>"""


def titre_descente(o, s):
    """Jusqu'où l'affaiblissement est présent aujourd'hui et la semaine prochaine, dit prudemment."""
    haut, sol = s["semaine_2"]["ecart_100hPa"], s["semaine_2"]["ecart_sol"]
    if haut >= 0.5 and sol >= 0.5:
        return "L’affaiblissement gagnerait le sol"
    if haut >= 0.5:
        return "Affaiblissement en altitude, pas encore au sol"
    return "Pas de descente vers le sol en vue"


def section_descente(r, maintenant):
    if r is None:
        return ""
    _, _, s = r
    b = s["semaine_2"]
    ampleur = ", mais l’écart moyen reste faible" if abs(b["ecart_sol"]) < 0.5 else ""
    suite = "".join(f" {semaines.plage(x)} : {x['probabilite_nettement_affaibli']} % de chances d’un vortex nettement affaibli vers 15 km, contre {x['habituel']} % d’habitude." for x in s.get("semaines_15km", []))
    suite = f"\n<p>Plus loin, seule l’altitude se prévoit encore.{suite}</p>" if suite else ""
    return f"""<section>
<h2>Est-ce que ça descend jusqu’au sol ?</h2>
<a href="descente.png"><img src="descente.png?{maintenant:%Y%m%d%H}" width="1600" height="1200" alt="Écart à la normale du tourbillon polaire de 30 km d’altitude jusqu’au sol, observé puis prévu."></a>
<p>Du {date_fr(pd.Timestamp(b["debut"]), False)} au {date_fr(pd.Timestamp(b["fin"]), False)}, {b["probabilite_sol_affaibli"]} % des scénarios donnent un tourbillon plus faible que la normale au niveau du sol{ampleur}.
Un tourbillon nettement affaibli au sol, c’est une AO négative, qui laisse l’air froid descendre plus au sud.</p>{suite}
<p class="discret">Une perturbation de la stratosphère ne compte pour notre temps que si elle descend. Sur 34 ruptures de novembre à février depuis 1960, 23 ont laissé une trace au sol, soit environ deux sur trois. Mais cette trace est en moyenne deux fois plus faible qu’à 15 km, irrégulière, et vraiment forte dans un cas sur six seulement.
Le meilleur indice est le signal vers 15 km d’altitude une semaine après la rupture : quand il était faible, 4 sur 12 sont descendues ; sinon, 19 sur 22.
Prévoir le sol reste difficile : d’après 20 hivers de prévisions rejouées, le signal à 15 km se prévoit trois à cinq semaines à l’avance, celui du sol guère plus de deux.</p>
</section>"""


def section_alignement(s):
    if s is None:
        return ""
    noms = {"blocages": "Blocages vers 5 km : Oural, Scandinavie, dépression des Aléoutiennes (10 jours)", "energie": "Énergie qui monte vers la stratosphère (10 jours)", "vortex": "Vortex déjà affaibli vers 20 km"}
    lignes = "\n".join(f"<tr><td>{noms[k]}</td><td>{'Oui' if v > alignement.SEUIL else 'Presque' if v >= 0.3 else 'Non'}</td></tr>" for k, v in s["valeurs"].items())
    titre = {0: "Aucun signal d’alerte sur trois", 1: "Un signal d’alerte sur trois", 2: "Deux signaux d’alerte sur trois", 3: "Les trois signaux d’alerte sont allumés"}[s["signaux"]]
    return f"""<section>
<h2>{titre}</h2>
<div class="tableau"><table>
<thead><tr><th>Signal</th><th>Allumé</th></tr></thead>
<tbody>
{lignes}
</tbody>
</table></div>
<p>Dans le passé, une situation comme celle-ci a été suivie d’une rupture dans les 15 jours dans {s["rupture_15_jours"]} % des cas, contre {s["habituel"]} % d’habitude. Situation du {date_fr(pd.Timestamp(s["date"]), False)}.</p>
<p class="discret">Fréquences sur 63 hivers, hors des semaines qui suivent une rupture : 3 % sans signal, 9 % avec un, 19 % avec deux, 41 % avec trois. L’énergie fait l’essentiel du travail, et au-delà de 10 à 15 jours ces signaux n’annoncent presque plus rien.
Les modèles, qui calculent la suite, passent avant cette statistique : voir la prévision du vent.</p>
</section>"""


def titre_temperature(e):
    creux, _, sommet, fin = e
    if sommet - creux < 12:
        return "Température : pas de réchauffement net prévu"
    return f"Réchauffement d’environ {5 * round((sommet - creux) / 5)} °C prévu d’ici le {date_fr(fin, False)}"


def section_temperature(r, normale, maintenant):
    if not r:
        return ""
    t, modeles, (creux, debut, sommet, fin) = r
    j = derniere_commune(modeles)
    valeurs = "".join(f"<td>{nombre(q[j])} °C</td>" for q in modeles.values() if j in q)
    noms = "".join(f"<th>{n}</th>" for n, q in modeles.items() if j in q)
    repere = ""
    if normale is not None:
        n = normale.loc[f"{fin:%m-%d}"]
        rang = "au-dessus de 9 années sur 10" if sommet > n["p90"] else "plus doux que la moyenne" if sommet > n["moyenne"] else "plus froid que la moyenne"
        repere = f" C’est {rang} à cette date (moyenne : {nombre(n['moyenne'])} °C)."
    texte = (f"La température passerait d’environ {nombre(creux)} °C vers le {date_fr(debut, False)} à {nombre(sommet)} °C vers le {date_fr(fin, False)}, soit {nombre(sommet - creux)} °C de plus.{repere}"
             if sommet - creux >= 12 else f"Les modèles ne prévoient pas de hausse nette : {nombre(creux)} °C au plus bas, {nombre(sommet)} °C ensuite.{repere}")
    return f"""<section>
<h2>La température à 30 km d’altitude</h2>
<a href="temperature.png"><img src="temperature.png?{maintenant:%Y%m%d%H}" width="1600" height="1120" alt="Température autour du pôle à 10 hPa : observée depuis le 1er octobre, puis prévue, comparée à la normale."></a>
<p>{texte}</p>
<div class="tableau"><table>
<thead><tr><th>Modèle</th>{noms}</tr></thead>
<tbody><tr><td>Le {date_fr(j, False)}</td>{valeurs}</tr></tbody>
</table></div>
<p class="discret">Moyenne entre 60 et 90°N : au-dessus d’un point précis, la hausse peut être bien plus forte. Un réchauffement ne devient « majeur » que si le vent passe aussi à l’est à 60°N.
Jusqu’au 15e jour : IFS, AIFS, NOAA et Canada à parts égales ; ensuite sans l’AIFS, qui s’arrête là : la courbe peut alors se décaler de quelques degrés. La qualité de cette prévision de température n’a pas encore été mesurée sur les hivers passés.</p>
</section>"""


def derniere_commune(modeles):
    """Dernière date couverte par tous les modèles."""
    return min(q.index.max() for q in modeles.values())


def titre_trajet(r):
    """Ce que fait le vortex entre aujourd'hui et la période où il est le plus bousculé."""
    fort = max(r, key=lambda x: x["deplace"] + x["scinde"])
    if fort["scinde"] >= 40:
        return "Le vortex polaire pourrait se scinder en deux"
    if fort["deplace"] < 25:
        return "Le vortex polaire resterait près du pôle"
    lat, lon, _ = trajet.indices.geometrie(fort["z"][0], trajet.LAT, trajet.LON)
    vers = trajet.lieu(min(lat, 80), lon)
    return f"L’anticyclone chasse le vortex vers {vers}" if trajet.centres(fort["ecart"][0])[0][0] >= 75 else f"Le vortex se déplacerait vers {vers}"


def region(ecart_reduit):
    """Région (bande 60-78°N) où l'anomalie anticyclonique est la plus forte ; rien si elle est faible."""
    k = int(np.argmax(ecart_reduit))
    return trajet.lieu(69, -180 + 6 * k) if ecart_reduit[k] >= 0.3 else None


def coupe(x):
    """Écart moyen entre 60 et 78°N, en écarts-types, de 180°O à 174°E."""
    c = np.load(trajet.DOSSIER / "normale.npz")
    la = (trajet.LAT >= 60) & (trajet.LAT <= 78)
    return np.roll(np.array([(e / c[f"s{n}"])[la].mean(0) for n, e in zip(trajet.NIVEAUX, x["ecart"])]), 30, axis=1)


def titre_colonne(r):
    """Région où l'anomalie anticyclonique est la plus forte vers 15 km en semaines 2 à 4, et jusqu'où elle descend."""
    l = [region(coupe(x)[2]) for x in r[1:6]]
    bas = [n for n in l if n]
    if len(bas) < 3:
        return "Pas d’anomalie anticyclonique nette vers 15 km"
    lieu = max(set(bas), key=bas.count)
    return f"L’anomalie descendrait surtout sur {lieu}" if bas.count(lieu) >= 3 else "L’anomalie descend, sans région dominante"


def plage_jours(x):
    a, b = x["debut"], x["fin"]
    court = lambda t: t.replace("janvier", "janv.").replace("février", "févr.").replace("novembre", "nov.").replace("décembre", "déc.")
    return f"{a.day} au {court(date_fr(b, False))}" if a.month == b.month else f"{court(date_fr(a, False))} au {court(date_fr(b, False))}"


def section_trajet(r, maintenant):
    if not r:
        return ""
    lignes = "\n".join(f"<tr><td>{plage_jours(x)}</td><td>{x['deplace']} %</td><td>{x['scinde']} %</td></tr>" for x in r[1:6])
    return f"""<section>
<h2>Comment la stratosphère va évoluer</h2>
<a href="trajet.png"><img src="trajet.png?{maintenant:%Y%m%d%H}" width="1600" height="1500" alt="Cartes à 30 km d’altitude : anomalies anticyclonique et dépressionnaire aujourd’hui et pour les quatre prochaines semaines, avec le bord du vortex."></a>
<div class="tableau"><table>
<thead><tr><th>Part des scénarios</th><th>Vortex déplacé</th><th>Vortex scindé</th></tr></thead>
<tbody>
{lignes}
<tr><td>D’habitude en hiver</td><td>5 %</td><td>2 %</td></tr>
</tbody>
</table></div>
<p class="discret">Rouge : l’air est plus haut que la normale, c’est l’anomalie anticyclonique. Bleu : plus bas, c’est l’anomalie dépressionnaire. Chaque carte est la moyenne de 5 jours et de tous les scénarios ; plus l’échéance est lointaine, plus cette moyenne efface les détails et affaiblit les couleurs.
Déplacé : centre du vortex au sud de 66°N. Scindé : un deuxième morceau d’au moins 30 % du premier.
Jusqu’au 15e jour : CEPMMT (IFS et AIFS), NOAA et Canada. Ensuite : CEPMMT, NOAA et Canada, avec un calcul plus ancien de un à sept jours.</p>
</section>"""


def section_colonne(r, maintenant):
    if not r:
        return ""
    choix = [r[i] for i in (1, 3, 5) if i < len(r)]
    nom = lambda i, k: ((trajet.lieu(*trajet.centres(choix[i]["ecart"][0])[0][:2]) if k == 0 else region(c[i][k])) or "peu marquée").replace("le détroit", "détroit").removeprefix("le ").removeprefix("la ").removeprefix("l’")
    c = [coupe(x) for x in choix]
    lignes = "\n".join(f"<tr><td>{alt}</td>" + "".join(f"<td>{nom(i, k)}</td>" for i in range(len(c))) + f"<td>{fiable}</td></tr>" for k, (alt, fiable) in enumerate((("30 km", "3 à 4 semaines"), ("20 km", "3 à 4 semaines"), ("15 km", "2 à 3 semaines"), ("5 km", "10 jours"))))
    return f"""<section>
<h2>Où l’anomalie anticyclonique va-t-elle descendre ?</h2>
<a href="colonne.png"><img src="colonne.png?{maintenant:%Y%m%d%H}" width="1600" height="1580" alt="Coupe d’ouest en est, de 30 à 5 km d’altitude : régions où l’anomalie anticyclonique est prévue, à trois échéances."></a>
<div class="tableau"><table>
<thead><tr><th>Où elle est la plus forte</th>{"".join(f"<th>{plage_jours(x)}</th>" for x in choix)}<th>Position utile jusqu’à</th></tr></thead>
<tbody>
{lignes}
</tbody>
</table></div>
<p>La stratosphère se prévoit mieux que le temps vers 5 km. C’est pour cela qu’on la suit : elle indique plus tôt la région où l’anomalie a une chance de descendre.</p>
<p>Mais la descente n’est pas automatique. Sur 64 hivers, une anomalie marquée à 30 km se retrouve au même moment dans la même région à 20 km 72 fois sur 100, et de 20 à 15 km 76 fois sur 100. De 15 à 5 km, ce n’est plus que 56 fois sur 100.
Un hasard complet donnerait environ 27 fois sur 100. Directement de 30 à 5 km, le lien tombe à 26 fois sur 100, soit presque le hasard. L’étage de 15 km sert donc de relais, et le passage le plus difficile est juste en dessous, à la base de la stratosphère.
Et la position vers 15 km renseigne sur celle vers 5 km pendant environ 5 jours, pas au-delà.</p>
<p class="discret">La dernière étape, sous le pointillé, est donc la plus incertaine : au-delà de 10 jours, la ligne « 5 km » est une tendance, pas une prévision.
« Position utile » : tant que l’erreur reste nettement plus faible que celle d’une position tirée d’un autre hiver, d’après 335 prévisions rejouées de la NOAA sur 20 hivers.</p>
</section>"""


def section_position(r, maintenant):
    if r is None:
        return ""
    plage = lambda s: f"{date_fr(pd.Timestamp(s['debut']), False)} au {date_fr(pd.Timestamp(s['fin']), False)}"
    lignes = "\n".join(f"<tr><td>{plage(r[p][1])}</td><td>{r[p][1]['vrai_froid_france']} %</td><td>{r[p][1]['froid_basse_couche_france']} %</td><td>{r[p][1]['vrai_froid_allemagne_alpes']} %</td></tr>" for p in ("6-10", "11-15"))
    g = [r[p][1].get("regimes") for p in ("6-10", "11-15")]
    regimes = ""
    if all(g):
        froid = {"NAO+": 5, "NAO−": 29, "Blocage scandinave": 16, "Dorsale atlantique": 38, "Peu marqué": 27}  # etude/regimes_position.py
        regimes = f"""<h3>Les régimes de temps, et pourquoi leur nom ne suffit pas</h3>
<div class="tableau"><table>
<thead><tr><th>Régime</th><th>{plage(r["6-10"][1])}</th><th>{plage(r["11-15"][1])}</th><th>Vrai froid en France, d’habitude</th></tr></thead>
<tbody>
{"".join(f"<tr><td>{n}</td><td>{g[0][n]} %</td><td>{g[1][n]} %</td><td>{froid[n]} %</td></tr>" for n in froid)}
</tbody>
</table></div>
<p>Un même régime peut donner un temps opposé. Un blocage scandinave centré au nord de 63°N apporte un vrai froid en France 27 fois sur 100. Centré entre 54 et 60°N, c’est 5 fois sur 100, mais 36 fois sur 100 du froid de basse couche.
Et quel que soit le régime, un anticyclone centré sur l’Europe n’a presque jamais apporté de vrai froid.</p>
"""
    return f"""<section>
<h2>Et en France : vrai froid ou froid de basse couche ?</h2>
<div class="tableau"><table>
<thead><tr><th>Scénarios</th><th>Vrai froid en France</th><th>Froid de basse couche en France</th><th>Vrai froid, Allemagne et Alpes</th></tr></thead>
<tbody>
{lignes}
</tbody>
</table></div>
{regimes}<p class="discret">Le vrai froid est mesuré vers 1 500 m (850 hPa) ; il concerne d’habitude 20 % des périodes d’hiver. Le froid de basse couche, lui, reste piégé près du sol sous de l’air doux.
Ce risque est calculé scénario par scénario, selon la position de l’anticyclone vers 5 km. D’après 20 hivers de prévisions rejouées, cette position n’est presque plus prévisible au-delà de 10 jours. Le risque de vrai froid, lui, garde un peu de valeur jusqu’à 15 jours.
Sur 64 hivers, un anticyclone centré entre la France et l’Europe centrale n’a presque jamais apporté de vrai froid en France. Placé entre le Groenland et la mer de Norvège, il en a apporté environ une fois sur deux.
Une rupture du vortex ne garantit donc rien : dans les semaines qui suivent, le vrai froid n’est pas nettement plus fréquent en France (22 %, contre 21 % aux mêmes dates sur l’ensemble des hivers). C’est un vortex affaibli vers 15 km, avec ou sans rupture, qui fait un peu pencher la balance : 24 % de vrai froid deux à trois semaines plus tard, contre 16 % quand il est fort.</p>
</section>"""


def section_accord(accord):
    if not accord:
        return ""
    noms = [n for n in accord["vent"] if n != "ecart_habituel"]
    lignes = "\n".join(f"<tr><td>{MESURES[i][0]} ({MESURES[i][1]})</td>" + "".join(f"<td>{nombre(a[n], 1)}</td>" for n in noms)
                       + f"<td>{nombre(a['ecart_habituel'], 1)}</td></tr>" for i, a in accord.items())
    return f"""<section>
<h2>Accord entre les sources</h2>
<div class="tableau"><table>
<thead><tr><th>Indice du jour</th>{"".join(f"<th>{n}</th>" for n in noms)}<th>Écart habituel</th></tr></thead>
<tbody>
{lignes}
</tbody>
</table></div>
<p class="discret">Les graphiques montrent la moyenne à parts égales. Écart habituel : entre la source la plus haute et la plus basse, en moyenne sur les jours où toutes sont disponibles.
Le modèle canadien est inclus depuis le 1er décembre 2026.</p>
</section>"""


def synthese(serie, normales, maintenant):
    d, vent = serie.iloc[-1], serie["vent"]
    flux40 = indices.moyenne_glissante(serie["flux"]).iloc[-1]
    s = {
        "indice": "Stratosphère", "auteur": "Météo Pédagogie (@MeteoPedagogie)", "page": SITE, "genere_le": f"{maintenant:%Y-%m-%dT%H:%MZ}",
        "observation": {
            "date": f"{serie.index[-1]:%Y-%m-%d}", "titre": etat.titre(vent), "vent_10hPa_60N": float(d.vent),
            "variation_vent_10_jours": round(etat.variation(vent), 1), "temperature_10hPa_60_90N": float(d.temperature),
            "centre_vortex": {"latitude": float(d.centre_lat), "longitude": float(d.centre_lon)}, "etirement": float(d.etirement),
            "flux_chaleur_100hPa": {"jour": float(d.flux), "onde1": float(d.flux_onde1), "onde2": float(d.flux_onde2), "moyenne_40_jours": round(float(flux40), 1)}},
        "rechauffements_majeurs": [f"{j:%Y-%m-%d}" for j in etat.rechauffements_majeurs(serie["vent_max"])],
        "prevision": None, "accord_sources": accord_sources(serie.index[-1]), "sources": [observer.NOMS[n] for n in serie["noms"].iloc[-1].split("+")] + (["GEFSv12 (NOAA), normale 2000-2019"] if normales else [])}
    if normales:
        jour = serie.index[-1].strftime("%m-%d")
        s["normale_du_jour"] = {n: {k: round(float(v), 1) for k, v in t.loc[jour].items()} for n, t in normales.items()}
    return s


def construire(serie, s, normales, maintenant, bloc, titre_prevision):
    jour, d = serie.index[-1], serie.iloc[-1]
    retard, v = (pd.Timestamp(maintenant.date()) - jour).days, f"{jour:%Y%m%d}"
    alerte = f'<p class="alerte">Dernière donnée disponible il y a {retard} jours : la source n’a pas été mise à jour.</p>' if retard > RETARD_MAX else ""
    evenements = [pd.Timestamp(e) for e in s["rechauffements_majeurs"]]
    rappel = (f"<p>Réchauffement majeur cet hiver : {', '.join(date_fr(e) for e in evenements)}.</p>") if evenements else ""
    flux = s["observation"]["flux_chaleur_100hPa"]
    normale = ("Bande grise : 8 années sur 10 entre 2000 et 2019 ; trait gris : moyenne." if normales else
               "La comparaison à la normale sera ajoutée prochainement.")
    style = (graphiques.RACINE / "src" / "style.html").read_text(encoding="utf-8")
    return f"""<!DOCTYPE html>
<html lang="fr">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Suivi de la stratosphère | Météo Pédagogie</title>
{style}</head>
<body>
<main>
<header><img src="logo.png" width="48" height="48" alt="Logo Météo Pédagogie"><div><h1>Suivi de la stratosphère et du vortex polaire</h1><p>Réalisation : <a href="https://x.com/MeteoPedagogie">@MeteoPedagogie</a></p></div></header>
{alerte}
<section>
<p class="titre">{etat.titre(serie["vent"])}</p>
<p>{etat.detail(serie["vent"])}</p>
{rappel}
<p class="discret">Observation du {date_fr(jour)}.</p>
</section>
{section_prevision(s["prevision"], maintenant, titre_prevision)}
{section_temperature(s.pop("_temperature", None), normales.get("temperature"), maintenant)}
{section_trajet(s.get("_trajet"), maintenant)}
{section_alignement(s.get("alignement"))}
{section_semaines(s["semaines_3_4"], maintenant)}
{section_descente(s.pop("_descente"), maintenant)}
{section_colonne(s.pop("_trajet", None), maintenant)}
{section_position(s.pop("_position"), maintenant)}
<section>
<h2>L’état du vortex depuis octobre</h2>
<a href="carte.png"><img src="carte.png?{v}" width="1600" height="1660" alt="Carte de l’altitude du niveau 10 hPa sur l’hémisphère Nord, avec le bord et le centre du vortex polaire."></a>
<p class="discret">Un vortex solide est rond et proche du pôle. Son centre est aujourd’hui à {nombre(90 - d.centre_lat)}° du pôle, côté {etat.secteur(d.centre_lon)},
et le vortex est {nombre(d.etirement, 1)} fois plus long que large.</p>
<a href="vortex.png"><img src="vortex.png?{v}" width="1600" height="1000" alt="Vent à 10 hPa et 60°N depuis le 1er octobre."></a>
<p class="discret">On parle de réchauffement majeur quand ce vent passe à l’est entre novembre et mars. {normale}</p>
</section>
<section>
<h2>Le flux de chaleur depuis octobre</h2>
<a href="flux.png"><img src="flux.png?{v}" width="1600" height="1000" alt="Flux de chaleur à 100 hPa depuis le 1er octobre."></a>
<p class="discret">Les grandes ondes de la troposphère apportent de l’énergie à la stratosphère et freinent le vortex. C’est surtout l’accumulation qui compte :
{nombre(flux["moyenne_40_jours"])} K·m/s en moyenne sur 40 jours, {nombre(flux["jour"])} le {date_fr(jour, False)}.
Ce jour-là, l’onde 1, qui tend à déplacer le vortex, compte pour {nombre(flux["onde1"])}, et l’onde 2, qui tend à le scinder, pour {nombre(flux["onde2"])} ;
les ondes plus petites ajoutent ou retirent le reste.</p>
</section>
{section_zones(bloc[:jour], jour, serie)}
{section_accord(s["accord_sources"])}
<footer>
<p>Indices calculés par Météo Pédagogie à partir des analyses du <a href="https://www.ecmwf.int/">CEPMMT</a> (Europe, IFS, licence CC-BY-4.0),
de la <a href="https://www.noaa.gov/">NOAA</a> (États-Unis, GFS) et du <a href="https://meteo.gc.ca/">Service météorologique du Canada</a> (GEM), à parts égales. Prévisions : ensembles du CEPMMT (IFS et AIFS), de la NOAA (GEFS) et du Canada (GEPS). Fiabilité : prévisions rejouées de la base S2S et de la NOAA (GEFSv12). Flux de chaleur moyen entre 45 et 75°N. Énergie par zone : composante verticale du flux d’activité d’ondes de Plumb (1985), sans son facteur de stabilité. Blocage : inversion du gradient d’altitude à 500 hPa (critère de Tibaldi et Molteni, étendu à chaque latitude). Bord du vortex : altitude de 30,2 km à 10 hPa.
Définition du réchauffement majeur : Charlton et Polvani (2007), daté du premier jour où toutes les sources donnent un vent d’est.{" Normale : années 2000 à 2019, archives GEFSv12 de la NOAA." if normales else ""} Descente vers le sol : altitude moyenne de la calotte polaire (65-90°N), normale ERA5 1991-2020 ramenée au climat actuel ; contient des informations modifiées du service Copernicus Climate Change. Ruptures passées : SSW Compendium de la NOAA ; critère de descente de Karpechko et al. (2017).</p>
<p>Page générée le {date_fr(maintenant)} à {maintenant:%H:%M} UTC. Réalisation : @MeteoPedagogie.</p>
</footer>
</main>
</body>
</html>
"""


def ecrire_readme(serie, s):
    debut, fin, v = "<!-- situation -->", "<!-- /situation -->", s["genere_le"].replace("-", "").replace(":", "")
    evenements = ", ".join(date_fr(pd.Timestamp(e)) for e in s["rechauffements_majeurs"]) or "aucun"
    images = galerie((DOCS / "index.html").read_text(encoding="utf-8"), DOCS, v)
    texte = (f"- **Le {date_fr(serie.index[-1])}** : {etat.titre(serie['vent'])}. {etat.detail(serie['vent'])}\n"
             f"- **Réchauffement majeur cet hiver** : {evenements}\n\n**[La page complète, avec les explications]({SITE})**\n\n{images}")
    avant, reste = README.read_text(encoding="utf-8").split(debut)
    README.write_text(f"{avant}{debut}\n{texte}\n{fin}{reste.split(fin)[1]}", encoding="utf-8")


def main():
    serie, normales, maintenant = lire_serie(), lire_normales(), datetime.now(timezone.utc)
    jour = serie.index[-1]
    z = lire_carte(jour)
    graphiques.creer(serie, z, jour, normales)
    s, bloc = synthese(serie, normales, maintenant), blocages.lire_serie()
    if len(bloc) and jour in bloc.index and (z500 := blocages.lire_carte(jour)) is not None:
        graphiques.creer_blocages(serie, bloc[:jour], z500, jour)
        s["energie_par_zone"] = {"unite": "K·m/s à 100 hPa, 45-75°N ; la somme des zones est le flux total",
                                 "derniers_jours": [{"date": f"{d:%Y-%m-%d}", **{n: float(l[f"energie_{n}"]) for n in indices.ZONES}} for d, l in serie.tail(10).iterrows()]}
    else:
        bloc = bloc[:0]
    modeles, t = prevoir.reunir()
    titre_prevision = ""
    if modeles and len(bloc):
        titre_prevision = prevoir.titre(serie["vent"].iloc[-1], t)
        calculs = {m: c for m, (c, _) in modeles.items()}
        det = {m: x for m in deterministes.SYNTHESE if (x := deterministes.lire(m, max(calculs.values()))) is not None}
        calculs |= {f"{m}_det": max(calculs.values()) for m in det}
        tout = pd.concat([t, *det.values()], ignore_index=True)
        reglages = ponderer.reglages_du_jour(list(calculs))
        graphiques.creer_prevision(serie, modeles, t, reglages, tout, calculs)
        s["prevision"] = resumer_previsions(modeles, reglages, tout, calculs)
    try:
        s["semaines_3_4"] = semaines.resumer(max((c for c, _ in modeles.values()), default=jour))
        if s["semaines_3_4"]:
            graphiques.creer_semaines(s["semaines_3_4"], jour)
    except (OSError, ValueError, KeyError) as e:  # cette partie ne doit jamais bloquer le reste de la page
        print(f"semaines 3 et 4 : {type(e).__name__} {e}", file=sys.stderr)
        s["semaines_3_4"] = []
    try:
        s["alignement"] = alignement.resumer(pd.Timestamp(maintenant.date()))
    except (OSError, ValueError, KeyError) as e:
        print(f"alignement : {type(e).__name__} {e}", file=sys.stderr)
        s["alignement"] = None
    try:
        s["_descente"] = r = descente.resumer(jour)
        if r:
            graphiques.creer_descente(r[0], r[1], titre_descente(r[0], r[2]), [pd.Timestamp(e) for e in s["rechauffements_majeurs"]])
            r[2]["semaines_15km"] = descente.semaines_15km(pd.Timestamp(maintenant.date()))
            s["descente"] = {"unite": "écarts-types, calotte 65-90°N ; positif : tourbillon affaibli", "aujourd_hui": {f"{n}hPa": round(float(v), 1) for n, v in r[0].iloc[-1].items()}, **r[2]}
    except (OSError, ValueError, KeyError) as e:
        print(f"descente : {type(e).__name__} {e}", file=sys.stderr)
        s["_descente"] = None
    try:
        s["_position"] = r = position.resumer(pd.Timestamp(maintenant.date()))
        if r:
            s["position_anticyclone"] = {"unite": "% des scénarios, modèles à parts égales ; vrai froid : 20 % les plus froids à 850 hPa", **{f"jours_{p}": x[1] for p, x in r.items()}}
    except (OSError, ValueError, KeyError) as e:
        print(f"position : {type(e).__name__} {e}", file=sys.stderr)
        s["_position"] = None
    try:
        if (r := temperature.resumer(pd.Timestamp(maintenant.date()), jour)):
            t, medianes = r
            e = temperature.evolution(t, float(serie["temperature"].iloc[-1]))
            graphiques.creer_temperature(serie, normales.get("temperature"), t, titre_temperature(e), e[2:] if e[2] - e[0] >= 12 else None)
            s["_temperature"] = (t, medianes, e)
            s["temperature_10hPa"] = {"unite": "°C, moyenne 60-90°N, modèles à parts égales", "creux": {"date": f"{e[1]:%Y-%m-%d}", "valeur": round(e[0], 1)}, "sommet": {"date": f"{e[3]:%Y-%m-%d}", "valeur": round(e[2], 1)},
                                      "jours": [{"date": f"{d:%Y-%m-%d}", **{k: round(float(l[k]), 1) for k in ("p10", "mediane", "p90")}} for d, l in t.iterrows()]}
    except (OSError, ValueError, KeyError) as e:
        print(f"température : {type(e).__name__} {e}", file=sys.stderr)
    try:
        s["_trajet"] = r = trajet.resumer(pd.Timestamp(maintenant.date()))
        if len(r) >= 3:
            reduit, source = trajet.reduire(z), "Sources : CEPMMT, NOAA, Canada\nNormale : ERA5 1979-2022 (Copernicus)"
            graphiques.creer_trajet([(f"{date_fr(jour, False)} (observé)", reduit, reduit - trajet.normales(jour - pd.Timedelta(days=2))[0])] + [(plage_jours(x), x["z"][0], x["ecart"][0]) for x in r[1:6]], trajet.LAT, titre_trajet(r), source)
            graphiques.creer_colonne([(plage_jours(r[i]), coupe(r[i])) for i in (1, 3, 5) if i < len(r)], trajet.NIVEAUX, titre_colonne(r), source)
            s["trajet_anomalies"] = {"unite": "m d'écart à la normale ; % des scénarios, modèles à parts égales", "periodes": [
                {"debut": f"{x['debut']:%Y-%m-%d}", "fin": f"{x['fin']:%Y-%m-%d}", "modeles": x["modeles"], "vortex_deplace": x["deplace"], "vortex_scinde": x["scinde"],
                 **{f"{n}hPa": {c: dict(zip(("latitude", "longitude", "ecart"), map(round, v))) for c, v in zip(("anticyclone", "depression"), trajet.centres(e))} for n, e in zip(trajet.NIVEAUX, x["ecart"])}} for x in r]}
        else:
            s["_trajet"] = None
    except (OSError, ValueError, KeyError) as e:
        print(f"trajet : {type(e).__name__} {e}", file=sys.stderr)
        s["_trajet"] = None
    (DOCS / "index.html").write_text(construire(serie, s, normales, maintenant, bloc, titre_prevision), encoding="utf-8")
    (DOCS / "synthese.json").write_text(json.dumps(s, ensure_ascii=False, indent=1), encoding="utf-8")
    ecrire_readme(serie, s)
    print("Page écrite,", "avec" if normales else "sans", "normale")


if __name__ == "__main__":
    sys.exit(main())
