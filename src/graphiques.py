"""Visuels du suivi de la stratosphère, enregistrés dans docs/."""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib import font_manager, patheffects

import blocages
import cep
import etat
import indices
import ponderer
import prevoir
from observer import NOMS
from signature import signer

RACINE = Path(__file__).resolve().parent.parent
DOCS = RACINE / "docs"
ENCRE, DISCRET, TRAIT = "#14202b", "#5b6873", "#c9d2d9"
VENT, CHAUD, VENT_BLOC = "#0b6b8a", "#c2410c", "#6b4e9b"
TIRETS = {"cep": (0, (4, 1.6))}
TEINTES = {"cep": "#2563c9", "aifs": "#9a4bb8", "gefs": "#c2410c", "geps": "#3d7a34"}
ZONES = {"atlantique": "Atlantique Nord", "scandinavie": "Europe du Nord", "oural": "Oural", "siberie": "Sibérie orientale", "pacifique": "Pacifique Nord", "amerique": "Amérique du Nord"}
CHALEUR = matplotlib.colors.LinearSegmentedColormap.from_list("e", ["#5b8fc4", "#ffffff", "#f6b88f", "#c2410c", "#6d1f05"])
SIGNATURE = "Réalisation : @MeteoPedagogie"
for police in (RACINE / "polices").glob("*.otf"):
    font_manager.fontManager.addfont(police)
STYLE = {"font.family": "Inter", "font.size": 12, "text.color": ENCRE, "axes.edgecolor": TRAIT, "axes.labelcolor": DISCRET,
         "xtick.color": DISCRET, "ytick.color": DISCRET, "savefig.dpi": 200, "axes.unicode_minus": True}
HALO = [patheffects.withStroke(linewidth=3, foreground="white")]


def sources(serie, normale=None):
    noms = [NOMS[n] for n in serie["noms"].iloc[-1].split("+")]
    return f"Source{'s' if len(noms) > 1 else ''} : {', '.join(noms)}" + ("" if normale is None else "\nNormale : ERA5 (Copernicus)")


def entete(fig, titre, sous_titre, source):
    h = fig.get_figheight()
    fig.text(0.04, 1 - 0.33 / h, titre, fontsize=20, weight="bold", va="center")
    fig.text(0.04, 1 - 0.68 / h, sous_titre, fontsize=12, color=DISCRET, va="center")
    fig.text(0.04, 0.27 / h, source, fontsize=9, color=DISCRET, va="center", linespacing=1.35)
    signer(fig, 0.97, 0.27 / h, SIGNATURE, ha="right", va="center", fontsize=12, fontweight="bold", color=ENCRE, echelle=2.2)


def projeter(lon, lat):
    """Projection équivalente centrée sur le pôle Nord, méridien 0° vers le bas."""
    r, a = 2 * np.sin(np.radians(90 - np.asarray(lat, float)) / 2), np.radians(np.asarray(lon, float) - 90)
    return r * np.cos(a), r * np.sin(a)


def carte(serie, z, jour, sud=25):
    fig = plt.figure(figsize=(8, 8.3))
    ax = fig.add_axes([0.03, 0.085, 0.85, 0.81])
    limite = 2 * np.sin(np.radians(90 - sud) / 2)
    cercle = plt.Circle((0, 0), limite, transform=ax.transData, facecolor="none", edgecolor=TRAIT, lw=1.2, zorder=6)
    ax.add_patch(cercle)
    zone = cep.LATITUDES >= sud - 4
    lon, lat = np.meshgrid(np.append(cep.LONGITUDES, 360), cep.LATITUDES[zone])
    x, y = projeter(lon, lat)
    km = np.column_stack([z, z[:, 0]])[zone] / 1000
    teintes = matplotlib.colors.LinearSegmentedColormap.from_list("z", ["#3b2a78", "#2f6fae", "#a9cfe3", "#f7f4ee", "#f3c59b", "#cf6a3a"])
    c = ax.contourf(x, y, km, np.arange(28.2, 31.81, 0.2), cmap=teintes, extend="both")
    bord = ax.contour(x, y, km, [indices.BORD / 1000], colors=ENCRE, linewidths=2.2)
    traits = [c, bord]
    for polygone in json.loads((RACINE / "carto" / "terres.json").read_text(encoding="utf-8")):
        q = np.array(polygone, dtype=float)
        q[q[:, 1] < sud - 3] = np.nan
        traits += ax.plot(*projeter(q[:, 0], q[:, 1]), color="#3f4b55", lw=0.7, zorder=3)
    for t in traits:
        t.set_clip_path(cercle)
    d = serie.loc[jour]
    if np.isfinite(d.centre_lat):
        px, py = projeter(d.centre_lon, d.centre_lat)
        ax.plot(0, 0, "+", color=ENCRE, ms=11, mew=1.8, zorder=7)
        ax.plot(px, py, "o", color="white", mec=ENCRE, mew=2, ms=11, zorder=8)
        ax.annotate("Pôle", (0, 0), xytext=(-10, 0), textcoords="offset points", ha="right", va="center", fontsize=11, zorder=9).set_path_effects(HALO)
        ax.annotate("Centre du vortex", (px, py), xytext=(14, 0), textcoords="offset points", va="center", fontsize=12, weight="bold",
                    zorder=9).set_path_effects(HALO)
    ax.set(xlim=(-limite * 1.005, limite * 1.005), ylim=(-limite * 1.005, limite * 1.005), aspect="equal")
    ax.axis("off")
    b = fig.colorbar(c, cax=fig.add_axes([0.905, 0.27, 0.018, 0.44]), ticks=[29, 30, 31])
    b.outline.set_visible(False)
    b.ax.tick_params(length=0, labelsize=11)
    b.ax.set_title("km", fontsize=11, color=DISCRET, loc="left")
    entete(fig, etat.titre(serie["vent"]), f"Altitude du niveau 10 hPa, le {etat.date_fr(jour)}. Trait noir : bord du vortex", sources(serie))
    return fig


def axe_temps(ax, index, dates=True):
    ax.set_xlim(index[0], index[-1] + pd.Timedelta(days=1))
    mois = etat.reperes_mois(index)
    ax.set_xticks(mois, [etat.date_courte(j) for j in mois] if dates else [""] * len(mois))
    ax.grid(axis="x", color=TRAIT, lw=0.6, alpha=0.7)
    ax.set_axisbelow(True)
    ax.tick_params(length=0, pad=6, labelsize=11)
    ax.spines[["top", "right", "left"]].set_visible(False)


def courbe(ax, s, couleur, normale=None, unite=""):
    if normale is not None:
        n = normale.reindex(s.index.strftime("%m-%d"))
        ax.fill_between(s.index, n["p10"], n["p90"], color="#e6ebef", lw=0, zorder=1)
        ax.plot(s.index, n["moyenne"], color="#8b98a3", lw=1.4, zorder=2)
    ax.plot(s.index, s, color=couleur, lw=2.6, zorder=4)
    d = s.dropna()
    ax.plot(d.index[-1], d.iloc[-1], "o", color=couleur, ms=7, zorder=5, clip_on=False)
    ax.annotate(f"{etat.nombre(d.iloc[-1])}{unite}", (d.index[-1], d.iloc[-1]), xytext=(8, 0), textcoords="offset points", va="center",
                fontsize=13, weight="bold", color=couleur, annotation_clip=False)


def panneau_vent(ax, s, normale):
    vent = s["vent"]
    courbe(ax, vent, VENT, normale, " m/s")
    ax.axhline(0, color=ENCRE, lw=1.1, zorder=3)
    ax.set_ylim(min(-10, vent.min() - 6), max(60, vent.max() + 6))
    for j in etat.rechauffements_majeurs(s["vent_max"]):
        if j in vent.index:
            ax.annotate(f"Réchauffement majeur\n{etat.date_fr(j, False)}", (j, vent[j]), xytext=(0, 62), textcoords="offset points", ha="center",
                        fontsize=11, weight="bold", color=CHAUD, zorder=6, arrowprops={"arrowstyle": "-", "color": CHAUD, "lw": 1.3, "shrinkB": 3})
    ax.text(0.005, 1.03, "Vent à 10 hPa et 60°N (sous 0 : vent d’est)", transform=ax.transAxes, fontsize=12, weight="bold", color=VENT)


def etat_vortex(serie, normales):
    """Vent et température du vortex depuis le 1er octobre."""
    s = saison(serie)
    fig = plt.figure(figsize=(8, 6.6))
    haut, bas = fig.add_axes([0.075, 0.5, 0.8, 0.31]), fig.add_axes([0.075, 0.145, 0.8, 0.25])
    panneau_vent(haut, s, normales.get("vent"))
    courbe(bas, s["temperature"], CHAUD, normales.get("temperature"), " °C")
    bas.text(0.005, 1.04, "Température du pôle à 10 hPa (60-90°N)", transform=bas.transAxes, fontsize=12, weight="bold", color=CHAUD)
    bas.margins(y=0.15)
    axe_temps(haut, s.index, False)
    axe_temps(bas, s.index)
    entete(fig, etat.titre(serie["vent"]), f"Du 1er octobre au {etat.date_fr(s.index[-1])}", sources(serie, normales.get("vent")))
    return fig


def flux_et_vent(serie, normales):
    """Énergie reçue d'en bas, puis réponse du vortex, sur le même axe de temps."""
    s, moyen = saison(serie), indices.moyenne_glissante(serie["flux"])
    moyen = moyen.reindex(s.index)
    fig = plt.figure(figsize=(8, 6.6))
    haut, bas = fig.add_axes([0.075, 0.5, 0.8, 0.31]), fig.add_axes([0.075, 0.145, 0.8, 0.25])
    haut.fill_between(s.index, s["flux"], color="#f0b27a", alpha=0.45, lw=0, zorder=2)
    courbe(haut, moyen, CHAUD, normales.get("flux40"))
    haut.set_ylim(0, max(35, s["flux"].max() + 3))
    haut.text(0.005, 1.03, "Énergie montante : flux de chaleur à 100 hPa (K·m/s)", transform=haut.transAxes, fontsize=12, weight="bold", color=CHAUD)
    j = s.index[4]
    haut.text(j, haut.get_ylim()[1] * 0.93, "Trait : moyenne sur 40 jours. Fond : valeur du jour", fontsize=10, color=DISCRET, va="center").set_path_effects(HALO)
    panneau_vent(bas, s, normales.get("vent"))
    axe_temps(haut, s.index, False)
    axe_temps(bas, s.index)
    entete(fig, "L’énergie monte, le vortex répond", f"Du 1er octobre au {etat.date_fr(s.index[-1])}", sources(serie, normales.get("vent")))
    return fig


def saison(serie):
    """Depuis le 1er octobre, un point par jour ; un jour manquant isolé est interpolé."""
    fin = serie.index[-1]
    s = serie.drop(columns="noms").asfreq("D").interpolate(limit=3).join(serie["noms"])
    return s[f"{fin.year if fin.month >= 7 else fin.year - 1}-10-01":]


def carte_blocages(serie, bloc, z, jour, sud=25):
    """Crêtes et creux à 500 hPa, zones bloquées et contour des trois secteurs."""
    fig = plt.figure(figsize=(8, 8.3))
    ax = fig.add_axes([0.03, 0.085, 0.85, 0.81])
    limite = 2 * np.sin(np.radians(90 - sud) / 2)
    cercle = plt.Circle((0, 0), limite, facecolor="none", edgecolor=TRAIT, lw=1.2, zorder=6)
    ax.add_patch(cercle)
    zone = (cep.LATITUDES >= sud - 4) & (cep.LATITUDES <= 89)
    lon, lat = np.meshgrid(np.append(cep.LONGITUDES, 360), cep.LATITUDES[zone])
    x, y = projeter(lon, lat)
    boucler = lambda c: np.column_stack([c, c[:, 0]])[zone]
    teintes = matplotlib.colors.LinearSegmentedColormap.from_list("o", ["#1e4f8a", "#6fa3d0", "#ffffff", "#f0a07a", "#a83210"])
    niveaux = [-420, -340, -260, -180, -100, -40, 40, 100, 180, 260, 340, 420]
    traits = [ax.contourf(x, y, boucler(blocages.ondes(z)), niveaux, cmap=teintes, extend="both", norm=matplotlib.colors.TwoSlopeNorm(0, -420, 420))]
    c = traits[0]
    bloque = boucler(blocages.points_bloques(z, cep.LATITUDES).astype(float))
    if bloque.any():
        with plt.rc_context({"hatch.linewidth": 1.1, "hatch.color": ENCRE}):
            traits.append(ax.contourf(x, y, bloque, [0.5, 1.5], colors="none", hatches=["////"], zorder=4))
        traits.append(ax.contour(x, y, bloque, [0.5], colors=ENCRE, linewidths=1.8, zorder=4))
    for polygone in json.loads((RACINE / "carto" / "terres.json").read_text(encoding="utf-8")):
        q = np.array(polygone, dtype=float)
        q[q[:, 1] < sud - 3] = np.nan
        traits += ax.plot(*projeter(q[:, 0], q[:, 1]), color="#3f4b55", lw=0.7, zorder=3)
    for t in traits:
        t.set_clip_path(cercle)
    d = serie.loc[jour]
    for nom, (ouest, est) in indices.ZONES.items():
        a = np.linspace(ouest, est, 40)
        for lat in (45, 75):
            ax.plot(*projeter(a, np.full(40, lat)), color=ENCRE, lw=1.2, zorder=5)
        ax.plot(*projeter([ouest, ouest], [45, 75]), color=ENCRE, lw=1.2, zorder=5)
        ax.text(*projeter((ouest + est) / 2, 38), f"{ZONES[nom]}\n{etat.nombre(d[f'energie_{nom}'])}", ha="center", va="center", fontsize=12.5,
                weight="bold", color=CHAUD, zorder=9, linespacing=1.15).set_path_effects(HALO)
    ax.set(xlim=(-limite * 1.005, limite * 1.005), ylim=(-limite * 1.005, limite * 1.005), aspect="equal")
    ax.axis("off")
    b = fig.colorbar(c, cax=fig.add_axes([0.905, 0.27, 0.018, 0.44]), ticks=[-340, -180, 0, 180, 340])
    b.ax.set_yticklabels(["Creux", "−180 m", "0", "180 m", "Crête"])
    b.outline.set_visible(False)
    b.ax.tick_params(length=0, labelsize=10)
    entete(fig, titre_zones(d), f"Le {etat.date_fr(jour, False)}. Chiffres : énergie montante par zone, en K·m/s (total {etat.nombre(d['flux'])})", sources(bloc))
    return fig


def titre_zones(d):
    e = d[indices.COLONNES_ZONES].astype(float).sort_values(ascending=False)
    noms = [ZONES[n.removeprefix("energie_")] for n in e.index[:2]]
    return f"L’énergie monte surtout ici : {noms[0]}" if e.iloc[1] < 0.6 * e.iloc[0] else f"L’énergie monte par : {noms[0]}, {noms[1]}"


def bandes_zones(ax, x):
    """Une ligne par zone, un carré par jour ; couleur : énergie montante."""
    c = ax.pcolormesh(pd.date_range(x.index[0], periods=len(x) + 1) - pd.Timedelta(hours=12), np.arange(len(ZONES) + 1), x[indices.COLONNES_ZONES].T.values,
                      cmap=CHALEUR, norm=matplotlib.colors.TwoSlopeNorm(0, -6, 18), zorder=2)
    for k in range(1, len(ZONES)):
        ax.axhline(k, color="white", lw=2, zorder=3)
    ax.set_yticks(np.arange(len(ZONES)) + 0.5, ZONES.values())
    ax.set_ylim(len(ZONES), 0)
    return c


def zones_saison(serie, bloc):
    """D'où monte l'énergie depuis le 1er octobre, puis le total."""
    s = saison(serie)
    fig = plt.figure(figsize=(8, 6.8))
    haut, bas = fig.add_axes([0.2, 0.46, 0.68, 0.35]), fig.add_axes([0.2, 0.14, 0.68, 0.22])
    c = bandes_zones(haut, s)
    haut.text(0, 1.04, "D’où monte l’énergie (K·m/s)", transform=haut.transAxes, fontsize=12, weight="bold", color=CHAUD)
    b = fig.colorbar(c, cax=fig.add_axes([0.9, 0.5, 0.016, 0.27]), ticks=[-5, 0, 5, 10, 15])
    b.outline.set_visible(False)
    b.ax.tick_params(length=0, labelsize=10)
    bas.fill_between(s.index, s["flux"], color="#e08a4e", alpha=0.75, lw=0, zorder=2)
    bas.set_ylim(0, max(35, s["flux"].max() + 3))
    bas.text(0, 1.05, "Total de toutes les zones", transform=bas.transAxes, fontsize=12, weight="bold", color=CHAUD)
    axe_temps(haut, s.index, False)
    axe_temps(bas, s.index)
    for e in etat.rechauffements_majeurs(s["vent_max"]):
        for ax in (haut, bas):
            ax.axvline(e, color=ENCRE, lw=1.6, zorder=4)
        bas.text(e, bas.get_ylim()[1] * 0.9, " Réchauffement majeur", color=ENCRE, fontsize=10.5, weight="bold", va="center").set_path_effects(HALO)
    entete(fig, "D’où vient l’énergie qui perturbe le vortex", f"Du 1er octobre au {etat.date_fr(s.index[-1])}", sources(serie))
    return fig


def creer_blocages(serie, bloc, z, jour):
    enregistrer({"blocages": lambda: carte_blocages(serie, bloc, z, jour), "zones": lambda: zones_saison(serie, bloc)})


def prevision(serie, bloc, modeles, t, reglages):
    """Les trois maillons, observés puis prévus : blocage de l'Oural, énergie montante, vent du vortex."""
    debut = serie.index[-1] - pd.Timedelta(days=30)
    fig = plt.figure(figsize=(8, 8.6))
    panneaux = (("flux", serie["flux"], CHAUD, "Total de l’énergie montante (K·m/s)", (0, 50)),
                ("vent", serie["vent"], VENT, "Vent à 10 hPa et 60°N, en m/s (sous 0 : vent d’est)", (-10, 60)))
    calculs = {m: c for m, (c, _) in modeles.items()}
    cadres = ((0.475, 0.125), (0.115, 0.285))
    for i, (nom, obs, couleur, titre, limites) in enumerate(panneaux):
        ax = fig.add_axes([0.195, cadres[i][0], 0.645, cadres[i][1]])
        obs, q = obs[debut:].asfreq("D").interpolate(limit=3), ponderer.quantiles(ponderer.appliquer(t, reglages, nom, calculs))
        q = q[q.index > obs.index[-1]]
        raccord = pd.DataFrame([[obs.iloc[-1]] * 3], index=[obs.index[-1]], columns=q.columns)
        q = pd.concat([raccord, q])
        ax.axvspan(obs.index[-1], q.index[-1], color="#f3f6f8", lw=0, zorder=0)
        ax.fill_between(q.index, q[0.1], q[0.9], color=couleur, alpha=0.22, lw=0, zorder=2)
        ax.plot(obs.index, obs, color=couleur, lw=2.6, zorder=4)
        ax.plot(q.index, q[0.5], color=couleur, lw=3, ls=TIRETS["cep"], zorder=5)
        etiquettes = [(q[0.5].iloc[-1], ("Synthèse " if nom == "vent" else "") + etat.nombre(q[0.5].iloc[-1]), couleur)]
        if nom == "vent":  # le détail par modèle est réservé au vent
            for m, mediane in prevoir.medianes(t, nom).items():
                mediane = pd.concat([obs.iloc[-1:], mediane[(mediane.index > obs.index[-1]) & (mediane.index <= q.index[-1])]])
                ax.plot(mediane.index, mediane, color=TEINTES[m], lw=1.5, zorder=4)
                etiquettes.append((float(mediane.iloc[-1]), f"{prevoir.COURTS[m]} {etat.nombre(mediane.iloc[-1])}", TEINTES[m]))
        ecart = 0.095 * (max(limites[1], q[0.9].max() + 3, obs.max() + 3) - min(limites[0], q[0.1].min() - 3))
        etiquettes.sort()
        hauteurs = [e[0] for e in etiquettes]
        for _ in range(60):  # écarter les étiquettes trop proches
            for k in range(len(hauteurs) - 1):
                manque = ecart - (hauteurs[k + 1] - hauteurs[k])
                if manque > 0:
                    hauteurs[k] -= manque / 2
                    hauteurs[k + 1] += manque / 2
        for (_, texte, teinte), h in zip(etiquettes, hauteurs):
            ax.text(q.index[-1] + pd.Timedelta(hours=10), h, texte, va="center", fontsize=12, weight="bold", color=teinte, clip_on=False)
        ax.set_ylim(min(limites[0], q[0.1].min() - 3), max(limites[1], q[0.9].max() + 3, obs.max() + 3))
        if nom == "vent":
            ax.axhline(0, color=ENCRE, lw=1.1, zorder=3)
        ax.text(0, 1.05, titre, transform=ax.transAxes, fontsize=12, weight="bold", color=couleur)
        axe_temps(ax, obs.index.append(q.index[1:]), i == 1)
        reperes = pd.date_range(obs.index[0], q.index[-1])
        reperes = [j for j in reperes if j.day in (1, 11, 21)]
        ax.set_xticks(reperes, [etat.date_courte(j) if i == 1 else "" for j in reperes])
    ax = fig.add_axes([0.195, 0.665, 0.645, 0.2])
    z = pd.DataFrame({c: ponderer.moyenne(ponderer.appliquer(t, reglages, c, calculs)) for c in indices.COLONNES_ZONES})
    z = pd.concat([serie[debut:][indices.COLONNES_ZONES], z[z.index > serie.index[-1]]]).asfreq("D").interpolate(limit=3)
    c = bandes_zones(ax, z)
    ax.axvline(serie.index[-1] + pd.Timedelta(hours=12), color=ENCRE, lw=1.6, zorder=4)
    axe_temps(ax, z.index, False)
    ax.set_xticks(reperes, [""] * len(reperes))
    ax.text(0, 1.06, "D’où monte l’énergie (K·m/s)", transform=ax.transAxes, fontsize=12, weight="bold", color=CHAUD)
    ax.text(1, 1.06, "prévu à droite du trait", transform=ax.transAxes, fontsize=11, color=DISCRET, ha="right")
    b = fig.colorbar(c, cax=fig.add_axes([0.86, 0.685, 0.014, 0.16]), ticks=[-5, 0, 5, 10, 15])
    b.outline.set_visible(False)
    b.ax.tick_params(length=0, labelsize=10)
    noms = ", ".join(f"{prevoir.COURTS[m]} {r[1]['membre'].nunique()}" for m, r in modeles.items())
    calcul = max(d for d, _ in modeles.values())
    entete(fig, prevoir.titre(serie["vent"].iloc[-1], t), f"Calcul du {etat.date_fr(calcul)}. Tirets : synthèse pondérée. Bande : 8 scénarios sur 10", f"Scénarios : {noms}")
    return fig


def creer_prevision(serie, bloc, modeles, t, reglages):
    enregistrer({"prevision": lambda: prevision(serie, bloc, modeles, t, reglages)})


def enregistrer(figures):
    with plt.rc_context(STYLE):
        for nom, dessiner in figures.items():
            fig = dessiner()
            fig.savefig(DOCS / f"{nom}.png", facecolor="white")
            plt.close(fig)


def creer(serie, z, jour, normales):
    enregistrer({"carte": lambda: carte(serie, z, jour), "vortex": lambda: etat_vortex(serie, normales),
                 "flux": lambda: flux_et_vent(serie, normales)})
