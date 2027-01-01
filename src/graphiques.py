"""Visuels du suivi de la stratosphère, enregistrés dans docs/."""
import json
from pathlib import Path

import matplotlib
import matplotlib.dates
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
from semaines import plage
from signature import signer

RACINE = Path(__file__).resolve().parent.parent
DOCS = RACINE / "docs"
ENCRE, DISCRET, TRAIT = "#14202b", "#5b6873", "#c9d2d9"
VENT, CHAUD, VENT_BLOC = "#0b6b8a", "#c2410c", "#6b4e9b"
TIRETS = {"cep": (0, (4, 1.6))}
TEINTES = {"cep": "#2563c9", "aifs": "#9a4bb8", "gefs": "#c2410c", "geps": "#3d7a34"}
ZONES = {"atlantique": "Atlantique Nord", "scandinavie": "Europe du Nord", "oural": "Oural", "siberie": "Sibérie orientale", "pacifique": "Pacifique Nord", "amerique": "Amérique du Nord"}
TEINTES_ZONES = {"atlantique": "#5aa7c7", "scandinavie": "#9bb8a0", "oural": "#8c6bb1", "siberie": "#b3331d", "pacifique": "#ef8a3c", "amerique": "#e3b94a"}
CHALEUR = matplotlib.colors.LinearSegmentedColormap.from_list("e", [(0, "#2f6fae"), (0.5, "#ffffff"), (0.68, "#f3a273"), (0.84, "#c2410c"), (1, "#6d1f05")])
SIGNATURE = "Réalisation : @MeteoPedagogie"
for police in (RACINE / "polices").glob("*.otf"):
    font_manager.fontManager.addfont(police)
STYLE = {"font.family": "Inter", "font.size": 12, "text.color": ENCRE, "axes.edgecolor": TRAIT, "axes.labelcolor": DISCRET,
         "xtick.color": DISCRET, "ytick.color": DISCRET, "savefig.dpi": 200, "axes.unicode_minus": True}
HALO = [patheffects.withStroke(linewidth=3, foreground="white")]


def sources(serie, normale=None):
    noms = [NOMS[n] for n in serie["noms"].iloc[-1].split("+")]
    return f"Source{'s' if len(noms) > 1 else ''} : {', '.join(noms)}" + ("" if normale is None else "\nNormale 2000-2019 : archives NOAA (GEFSv12)")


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
                        fontsize=11, weight="bold", color=CHAUD, zorder=6, arrowprops={"arrowstyle": "-", "color": CHAUD, "lw": 1.3, "shrinkB": 3}).set_path_effects(HALO)
    ax.text(0.005, 1.03, "Vent à 10 hPa et 60°N (sous 0 : vent d’est)", transform=ax.transAxes, fontsize=12, weight="bold", color=VENT)


def etat_vortex(serie, normales):
    """Vent du vortex depuis le 1er octobre."""
    s = saison(serie)
    fig = plt.figure(figsize=(8, 5))
    ax = fig.add_axes([0.075, 0.2, 0.8, 0.535])
    panneau_vent(ax, s, normales.get("vent"))
    axe_temps(ax, s.index)
    entete(fig, etat.titre(serie["vent"]), f"Du 1er octobre au {etat.date_fr(s.index[-1])}", sources(serie, normales.get("vent")))
    return fig


def creer_temperature(serie, normale, t, titre, sommet):
    """Température à 10 hPa depuis le 1er octobre, puis prévue. sommet : (valeur, date) à annoter, ou None."""
    def figure():
        o = saison(serie)["temperature"]
        fig = plt.figure(figsize=(8, 5.6))
        ax = fig.add_axes([0.085, 0.25, 0.875, 0.52])
        index = o.index.append(t.index)
        if normale is not None:
            n = normale.reindex(index.strftime("%m-%d"))
            ax.fill_between(index, n["p10"], n["p90"], color="#e6ebef", lw=0, zorder=1)
            ax.plot(index, n["moyenne"], color="#8b98a3", lw=1.4, zorder=2)
        ax.plot(o.index, o, color=CHAUD, lw=2.6, zorder=5)
        lien = pd.DataFrame({"p10": o.iloc[-1], "mediane": o.iloc[-1], "p90": o.iloc[-1]}, index=[o.index[-1]])
        p = pd.concat([lien, t[["p10", "mediane", "p90"]]])
        ax.fill_between(p.index, p["p10"], p["p90"], color=CHAUD, alpha=0.2, lw=0, zorder=3)
        ax.plot(p.index, p["mediane"], color=CHAUD, lw=2.4, ls=(0, (3, 1.3)), zorder=4)
        ax.axvline(o.index[-1], color=ENCRE, lw=1.2, zorder=4)
        ax.margins(y=0.1)
        axe_temps(ax, index)
        haut, auj = ax.get_xaxis_transform(), matplotlib.dates.date2num(o.index[-1])
        ax.annotate("Prévu", (auj, 1), xycoords=haut, xytext=(6, 6), textcoords="offset points", fontsize=12, weight="bold")
        ax.annotate("Observé", (auj, 1), xycoords=haut, xytext=(-6, 6), textcoords="offset points", fontsize=12, color=DISCRET, ha="right")
        ax.annotate(f"{etat.nombre(o.iloc[-1])} °C", (o.index[-1], o.iloc[-1]), xytext=(-8, 12), textcoords="offset points", ha="right", fontsize=13, weight="bold", color=CHAUD, zorder=7).set_path_effects(HALO)
        if sommet:
            ax.plot(sommet[1], sommet[0], "o", color=CHAUD, ms=8, zorder=7)
            ax.annotate(f"{etat.nombre(sommet[0])} °C", (sommet[1], sommet[0]), xytext=(13, 9), textcoords="offset points", ha="left", va="center", fontsize=13, weight="bold", color=CHAUD, zorder=8).set_path_effects(HALO)
        ax.yaxis.set_major_formatter(lambda v, _: etat.nombre(v))
        fig.text(0.085, 0.137, "Teinte orange : 8 scénarios sur 10", fontsize=11, color=CHAUD, va="center")
        fig.text(0.96, 0.137, "Gris : 8 années sur 10, et moyenne", fontsize=11, color=DISCRET, ha="right", va="center")
        entete(fig, titre, "Température autour du pôle à 30 km d’altitude (10 hPa, 60-90°N), en °C", "Sources : CEPMMT, NOAA, Canada\nNormale 2000-2019 : archives NOAA (GEFSv12)")
        return fig
    enregistrer({"temperature": figure})


def flux_saison(serie, normales):
    """Énergie reçue d'en bas depuis le 1er octobre."""
    s, moyen = saison(serie), indices.moyenne_glissante(serie["flux"])
    fig = plt.figure(figsize=(8, 5))
    ax = fig.add_axes([0.075, 0.2, 0.8, 0.535])
    ax.fill_between(s.index, s["flux"], color="#f0b27a", alpha=0.45, lw=0, zorder=2)
    courbe(ax, moyen.reindex(s.index), CHAUD, normales.get("flux40"))
    ax.set_ylim(0, max(35, s["flux"].max() + 3))
    ax.text(0.005, 1.03, "Flux de chaleur à 100 hPa (K·m/s)", transform=ax.transAxes, fontsize=12, weight="bold", color=CHAUD)
    ax.text(s.index[4], ax.get_ylim()[1] * 0.94, "Trait : moyenne sur 40 jours. Fond : valeur du jour", fontsize=10.5, color=DISCRET, va="center").set_path_effects(HALO)
    axe_temps(ax, s.index)
    entete(fig, "L’énergie qui monte vers le vortex", f"Du 1er octobre au {etat.date_fr(s.index[-1])}", sources(serie, normales.get("flux40")))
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
                weight="bold", color=ENCRE, zorder=9, linespacing=1.15).set_path_effects(HALO)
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
    return f"Énergie montante : {ZONES[e.index[0].removeprefix('energie_')]} en tête"


def empiler_zones(ax, x, total=None, etiquettes=True):
    """Quantités absolues empilées : la hauteur de chaque couleur est l'énergie d'une zone, le trait noir est le total.

    Les valeurs négatives (énergie renvoyée vers le bas) s'empilent sous zéro ; le trait noir en tient compte.
    """
    v = x[indices.COLONNES_ZONES]
    ordre = ["siberie", "pacifique", "amerique", "atlantique", "oural", "scandinavie"]
    haut, bas = np.zeros(len(v)), np.zeros(len(v))
    for nom in ordre:
        serie = v[f"energie_{nom}"].values
        for part, base in ((np.clip(serie, 0, None), haut), (np.clip(serie, None, 0), bas)):
            ax.fill_between(v.index, base, base + part, color=TEINTES_ZONES[nom], lw=0, zorder=2)
            base += part
    ax.plot(v.index, v.sum(axis=1) if total is None else total, color=ENCRE, lw=2.2, zorder=4)
    ax.axhline(0, color=ENCRE, lw=0.9, zorder=3)
    if etiquettes:
        for tic, nom in zip(ax.figure.axes[0].get_yticklabels(), ZONES):
            tic.set_color(TEINTES_ZONES[nom])


def legende_zones(fig, x, y, colonnes=3):
    """Pastille de couleur et nom de chaque zone, sur deux lignes."""
    for k, nom in enumerate(["siberie", "pacifique", "amerique", "atlantique", "oural", "scandinavie"]):
        cx, cy = x + 0.235 * (k % colonnes), y - 0.224 / fig.get_figheight() * (k // colonnes)
        fig.text(cx, cy, "■", color=TEINTES_ZONES[nom], fontsize=14, va="center")
        fig.text(cx + 0.024, cy, ZONES[nom], color=ENCRE, fontsize=11, va="center")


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
    fig = plt.figure(figsize=(8, 7.6))
    haut, bas = fig.add_axes([0.2, 0.53, 0.68, 0.3]), fig.add_axes([0.2, 0.125, 0.68, 0.31])
    c = bandes_zones(haut, s)
    haut.text(0, 1.04, "Zone par zone (K·m/s). Rouge : vers le haut. Bleu : vers le bas", transform=haut.transAxes, fontsize=12, weight="bold", color=CHAUD)
    b = fig.colorbar(c, cax=fig.add_axes([0.9, 0.56, 0.016, 0.24]), ticks=[-5, 0, 5, 10, 15])
    b.outline.set_visible(False)
    b.ax.tick_params(length=0, labelsize=10)
    empiler_zones(bas, s)
    bas.set_ylim(min(-8, s[indices.COLONNES_ZONES].clip(upper=0).sum(axis=1).min() - 1), max(36, s[indices.COLONNES_ZONES].clip(lower=0).sum(axis=1).max() + 2))
    bas.text(0, 1.05, "Les mêmes valeurs empilées. Trait noir : total", transform=bas.transAxes, fontsize=12, weight="bold", color=ENCRE)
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


def reperes_prevision(ax, index, dernier):
    """Dates tous les dix jours, et limite entre observé et prévu."""
    axe_temps(ax, index)
    r = [j for j in index if j.day in (1, 11, 21)]
    ax.set_xticks(r, [etat.date_courte(j) for j in r])
    ax.axvline(dernier + pd.Timedelta(hours=12), color=ENCRE, lw=1.4, ls=(0, (2, 2)), zorder=6)
    ax.text(dernier + pd.Timedelta(hours=20), 0.95, "Prévu", transform=ax.get_xaxis_transform(), fontsize=11, weight="bold", color=ENCRE, va="center", zorder=7).set_path_effects(HALO)


def source_prevision(modeles, calculs):
    noms = ", ".join(f"{prevoir.COURTS[m]} {r[1]['membre'].nunique()}" for m, r in modeles.items())
    return f"Ensembles : {noms}" + (f"\nDéterministes : {len(calculs) - len(modeles)}, jusqu’à 10 jours" if len(calculs) > len(modeles) else "")


def prevision_flux(serie, modeles, reglages, tout, calculs):
    """Énergie montante de chaque zone et total : observés puis prévus."""
    debut, dernier = serie.index[-1] - pd.Timedelta(days=30), serie.index[-1]
    fig = plt.figure(figsize=(8, 6))
    ax = fig.add_axes([0.075, 0.175, 0.84, 0.48])
    z = pd.DataFrame({c: ponderer.moyenne(ponderer.appliquer(tout, reglages, c, calculs)) for c in indices.COLONNES_ZONES})
    z = pd.concat([serie[debut:][indices.COLONNES_ZONES], z[z.index > dernier]]).asfreq("D").interpolate(limit=3)
    q = ponderer.quantiles(ponderer.appliquer(tout, reglages, "flux", calculs))
    q = q[q.index > dernier]
    empiler_zones(ax, z, etiquettes=False)
    ax.vlines(q.index, q[0.1], q[0.9], color=ENCRE, lw=1.1, alpha=0.55, zorder=5)
    total = z.sum(axis=1)
    ax.text(q.index[-1] + pd.Timedelta(hours=10), total.iloc[-1], etat.nombre(total.iloc[-1]), va="center", fontsize=13, weight="bold", color=ENCRE, clip_on=False)
    ax.set_ylim(min(-8, z.clip(upper=0).sum(axis=1).min() - 1), max(45, q[0.9].max() + 2, z.clip(lower=0).sum(axis=1).max() + 2))
    fig.text(0.075, 0.795, "Flux de chaleur à 100 hPa (K·m/s). Trait noir : total", fontsize=12, weight="bold", color=ENCRE)
    legende_zones(fig, 0.075, 0.757)
    reperes_prevision(ax, z.index, dernier)
    suite = total[total.index > dernier]
    entete(fig, f"Énergie montante : maximum prévu vers le {etat.date_fr(suite.idxmax(), False)}", f"Calcul du {etat.date_fr(max(d for d, _ in modeles.values()))}. Barres : 8 scénarios sur 10", source_prevision(modeles, calculs))
    return fig


def prevision(serie, modeles, t, reglages, tout, calculs):
    """Vent du vortex : observé puis prévu, synthèse et modèles."""
    debut, dernier = serie.index[-1] - pd.Timedelta(days=30), serie.index[-1]
    fig = plt.figure(figsize=(8, 5.4))
    av = fig.add_axes([0.075, 0.195, 0.765, 0.555])
    vent, couleur = serie["vent"][debut:].asfreq("D").interpolate(limit=3), VENT
    q = ponderer.quantiles(ponderer.appliquer(tout, reglages, "vent", calculs))
    q = pd.concat([pd.DataFrame([[vent.iloc[-1]] * 3], index=[dernier], columns=q.columns), q[q.index > dernier]])
    av.fill_between(q.index, q[0.1], q[0.9], color=couleur, alpha=0.22, lw=0, zorder=2)
    av.plot(vent.index, vent, color=couleur, lw=2.6, zorder=4)
    av.plot(q.index, q[0.5], color=couleur, lw=3, ls=TIRETS["cep"], zorder=5)
    etiquettes = [(q[0.5].iloc[-1], f"Synthèse {etat.nombre(q[0.5].iloc[-1])}", couleur)]
    for m, mediane in prevoir.medianes(t, "vent").items():
        mediane = pd.concat([vent.iloc[-1:], mediane[(mediane.index > dernier) & (mediane.index <= q.index[-1])]])
        av.plot(mediane.index, mediane, color=TEINTES[m], lw=1.5, zorder=4)
        etiquettes.append((float(mediane.iloc[-1]), f"{prevoir.COURTS[m]} {etat.nombre(mediane.iloc[-1])}", TEINTES[m]))
    av.set_ylim(min(-10, q[0.1].min() - 3), max(60, q[0.9].max() + 3, vent.max() + 3))
    etiquettes.sort()
    hauteurs, ecart = [e[0] for e in etiquettes], 0.095 * np.ptp(av.get_ylim())
    for _ in range(60):  # écarter les étiquettes trop proches
        for k in range(len(hauteurs) - 1):
            manque = ecart - (hauteurs[k + 1] - hauteurs[k])
            if manque > 0:
                hauteurs[k] -= manque / 2
                hauteurs[k + 1] += manque / 2
    for (_, texte, teinte), h in zip(etiquettes, hauteurs):
        av.text(q.index[-1] + pd.Timedelta(hours=10), h, texte, va="center", fontsize=12, weight="bold", color=teinte, clip_on=False)
    av.axhline(0, color=ENCRE, lw=1.1, zorder=3)
    av.text(0, 1.04, "Vent à 10 hPa et 60°N, en m/s (sous 0 : vent d’est)", transform=av.transAxes, fontsize=12, weight="bold", color=couleur)
    reperes_prevision(av, pd.date_range(debut, q.index[-1]), dernier)
    entete(fig, prevoir.titre(serie["vent"].iloc[-1], t), f"Calcul du {etat.date_fr(max(d for d, _ in modeles.values()))}. Tirets : synthèse. Bande : 8 scénarios sur 10", source_prevision(modeles, calculs))
    return fig


def creer_prevision(serie, modeles, t, reglages, tout, calculs):
    enregistrer({"prevision": lambda: prevision(serie, modeles, t, reglages, tout, calculs), "prevision_flux": lambda: prevision_flux(serie, modeles, reglages, tout, calculs)})


def semaines(r, jour):
    """Semaines 3 et 4 : vent moyen de la semaine selon la synthèse et chaque modèle, sur la fourchette habituelle de la saison."""
    fig = plt.figure(figsize=(8, 6.2))
    noms = [n for n, _ in sorted(r[0]["modeles"].items(), key=lambda x: -x[1]["poids"])]
    bas = min(v["vent"]["p10"] for s in r for v in s["modeles"].values())
    haut = max(s["saison"]["p90"] for s in r)
    for k, s in enumerate(r):
        ax = fig.add_axes([0.17 + 0.415 * k, 0.17, 0.385, 0.585])
        ax.axvspan(s["saison"]["p10"], s["saison"]["p90"], color=TRAIT, alpha=0.45, lw=0)
        ax.axvline(0, color=ENCRE, lw=1.1)
        for y, (n, v) in enumerate([("Synthèse", s), *((n, s["modeles"].get(n)) for n in noms)]):
            if v is None:
                continue
            q, c = v["vent"], VENT if y == 0 else DISCRET
            ax.plot([q["p10"], q["p90"]], [y + 0.12] * 2, color=c, lw=9 if y == 0 else 3.5, alpha=0.45, solid_capstyle="butt")
            ax.plot(q["mediane"], y + 0.12, "o", color=c, ms=11 if y == 0 else 7)
            ax.text(q["mediane"], y - 0.2, etat.nombre(q["mediane"]), ha="center", va="bottom", fontsize=13 if y == 0 else 10.5, weight="bold", color=c)
            if k == 0:
                ax.text(-0.04, y + 0.12, n, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=12, weight="bold" if y == 0 else "normal", color=c)
        ax.set(xlim=(bas - 3, haut + 3), ylim=(len(noms) + 0.6, -0.75), yticks=[])
        ax.spines[["left", "right", "top"]].set_visible(False)
        ax.tick_params(length=0)
        ax.text(0, 1.03, plage(s), transform=ax.transAxes, fontsize=12.5, weight="bold")
    fig.text(0.17, 0.095, "Vent moyen de la semaine à 10 hPa et 60°N, en m/s (sous 0 : vent d’est)", fontsize=11, color=DISCRET)
    mediane = r[0]["vent"]["mediane"] - r[0]["saison"]["mediane"]
    titre = "Un vortex plus faible que d’habitude" if mediane < -5 else "Un vortex plus fort que d’habitude" if mediane > 5 else "Un vortex proche de la saison"
    entete(fig, f"Semaines 3 et 4 : {titre[0].lower()}{titre[1:]}", "Barres : 8 scénarios sur 10. Fond gris : 8 hivers sur 10 (2000-2020)", "Sources : base S2S (CEPMMT), NOAA (GEFS), Canada (GEPS)")
    return fig


def creer_semaines(r, jour):
    enregistrer({"semaines": lambda: semaines(r, jour)})


def descente(o, p, ruptures):
    """Écart à la normale de la calotte polaire, du haut de la stratosphère au sol : observé, puis prévu."""
    fig = plt.figure(figsize=(8, 6))
    ax = fig.add_axes([0.13, 0.25, 0.83, 0.555])
    o = o["2026-11-01" if o.index[0] < pd.Timestamp("2026-11-01") < o.index[-1] else o.index[0]:]
    niveaux = [n for n in p.columns if n in o]
    t = pd.concat([o[niveaux], p[niveaux]])
    teintes = matplotlib.colors.LinearSegmentedColormap.from_list("d", ["#1e4f8a", "#8fb8dc", "#ffffff", "#f0a07a", "#a83210"])
    y = np.log10(niveaux)
    c = ax.contourf(t.index, y, t.T.values, [-3, -2, -1.5, -1, -0.5, 0.5, 1, 1.5, 2, 3], cmap=teintes, norm=matplotlib.colors.TwoSlopeNorm(0, -3, 3), extend="both")
    jour = o.index[-1]
    ax.axvspan(jour, t.index[-1], facecolor="white", alpha=0.28, lw=0)
    ax.axvline(jour, color=ENCRE, lw=1.6)
    ax.axhline(np.log10(300), color=ENCRE, lw=0.9, ls=(0, (2, 3)))
    ax.set_ylim(3, 1)
    ax.set_yticks([1, 2, np.log10(300), 3], ["30 km", "15 km", "9 km", "Sol"])
    ax.text(0.012, 2.44, "Stratosphère", transform=ax.get_yaxis_transform(), fontsize=11, weight="bold", va="bottom").set_path_effects(HALO)
    ax.text(0.012, 2.51, "Troposphère", transform=ax.get_yaxis_transform(), fontsize=11, weight="bold", va="top").set_path_effects(HALO)
    ax.annotate("Prévu", (jour, 1), xytext=(6, 5), textcoords="offset points", fontsize=12, weight="bold", annotation_clip=False)
    ax.annotate("Observé", (jour, 1), xytext=(-6, 5), textcoords="offset points", fontsize=12, color=DISCRET, ha="right", annotation_clip=False)
    for e in ruptures:
        if t.index[0] < e < t.index[-1]:
            ax.annotate(f"Rupture, {etat.date_fr(e, False)}", (e, 1), xytext=(0, 9), textcoords="offset points", fontsize=12, weight="bold", color=CHAUD, ha="center", annotation_clip=False)
            ax.plot(e, 1, "v", color=CHAUD, ms=8, clip_on=False, zorder=6)
    dates = [d for d in t.index if d.day in (1, 15)]
    ax.set_xticks(dates, [etat.date_fr(d, False).replace("novembre", "nov.").replace("décembre", "déc.").replace("janvier", "janv.").replace("février", "févr.") for d in dates])
    ax.spines[:].set_visible(False)
    ax.tick_params(length=0)
    ax.tick_params(axis="x", pad=9)
    b = fig.colorbar(c, cax=fig.add_axes([0.29, 0.155, 0.44, 0.018]), orientation="horizontal", ticks=[])
    b.outline.set_visible(False)
    fig.text(0.275, 0.164, "Tourbillon renforcé", fontsize=11, ha="right", va="center", color="#1e4f8a", weight="bold")
    fig.text(0.745, 0.164, "Tourbillon affaibli", fontsize=11, va="center", color="#a83210", weight="bold")
    return fig


def creer_descente(o, p, titre, ruptures):
    def figure():
        fig = descente(o, p, ruptures)
        entete(fig, titre, f"Tourbillon polaire à chaque altitude, comparé à la normale, jusqu’au {etat.date_fr(p.index[-1], False)}", "Sources : NOAA, CEPMMT, Canada\nNormale : ERA5 (Copernicus), NOAA")
        return fig
    enregistrer({"descente": figure})


ECARTS = matplotlib.colors.LinearSegmentedColormap.from_list("h", ["#173f73", "#2f6fae", "#9cc3de", "#ffffff", "#f3b48d", "#c9501c", "#7a2207"])


def affiner(c, k=3):
    """Carte à 6° de longitude ramenée à 6/k° (Fourier), avec la colonne 360° pour refermer le tour."""
    n = c.shape[1]
    f = np.fft.irfft(np.fft.rfft(c, axis=1), n * k, axis=1) * k
    return np.append(np.arange(n * k) * 6 / k, 360), np.column_stack([f, f[:, 0]])


def cartes_trajet(vignettes, lat):
    """Anticyclone et dépression de la stratosphère à 30 km d'altitude : aujourd'hui, puis période par période. vignettes : [(titre, altitude, écart)]."""
    fig, limite = plt.figure(figsize=(8, 7.5)), 2 * np.sin(np.radians(90 - 32) / 2)
    terres = [np.array(t, dtype=float) for t in json.loads((RACINE / "carto" / "terres.json").read_text(encoding="utf-8"))]
    for t in terres:
        t[t[:, 1] < 27] = np.nan
    for n, (titre, z, e) in enumerate(vignettes):
        ax = fig.add_axes([0.02 + 0.325 * (n % 3), 0.508 - 0.383 * (n // 3), 0.31, 0.31 * 8 / 7.5])
        cercle = plt.Circle((0, 0), limite, transform=ax.transData, facecolor="none", edgecolor=TRAIT, lw=1.1, zorder=6)
        ax.add_patch(cercle)
        zone = lat >= 27
        lon, fin = affiner(e[zone])
        x, y = projeter(*np.meshgrid(lon, lat[zone]))
        c = ax.contourf(x, y, fin, np.arange(-1700, 1701, 200), cmap=ECARTS, extend="both")
        traits = [c, ax.contour(x, y, affiner(z[zone])[1], [indices.BORD], colors=ENCRE, linewidths=2)]
        for t in terres:
            traits += ax.plot(*projeter(t[:, 0], t[:, 1]), color="#55616b", lw=0.5, zorder=3)
        for t in traits:
            t.set_clip_path(cercle)
        q = np.where((lat >= 45)[:, None], e, np.nan)
        for f, lettre, couleur in ((np.nanargmax, "A", "#7a2207"), (np.nanargmin, "D", "#173f73")):
            i, j = np.unravel_index(f(q), q.shape)
            if abs(q[i, j]) >= 250:
                ax.text(*projeter(6 * j, lat[i]), lettre, fontsize=19, weight="bold", color=couleur, ha="center", va="center", zorder=8).set_path_effects(HALO)
        ax.set(xlim=(-limite * 1.01, limite * 1.01), ylim=(-limite * 1.01, limite * 1.01), aspect="equal")
        ax.axis("off")
        ax.set_title(titre, fontsize=12.5, weight="bold", pad=5, color=ENCRE if n else DISCRET)
    fig.text(0.5, 0.09, "A  anomalie anticyclonique", fontsize=11, weight="bold", color="#7a2207", ha="center", va="center")
    fig.text(0.04, 0.09, "D  anomalie dépressionnaire", fontsize=11, weight="bold", color="#173f73", va="center")
    fig.text(0.96, 0.09, "Trait noir : bord du vortex", fontsize=11, ha="right", va="center")
    return fig


def creer_trajet(vignettes, lat, titre, source):
    def figure():
        fig = cartes_trajet(vignettes, lat)
        entete(fig, titre, "Stratosphère à 30 km d’altitude (10 hPa), écart à la normale", source)
        return fig
    enregistrer({"trajet": figure})


def colonne(coupes, niveaux):
    """Coupe ouest-est, de 30 à 5 km d'altitude, autour de 60 à 78°N. coupes : [(titre, écart réduit [niveau, longitude])], longitudes de -180 à 180."""
    fig, y = plt.figure(figsize=(8, 7.9)), np.log10(niveaux)
    teintes = ECARTS
    for n, (titre, s) in enumerate(coupes):
        ax = fig.add_axes([0.085, 0.655 - 0.235 * n, 0.875, 0.18])
        fin = np.linspace(y[0], y[-1], 40)
        lon = np.arange(-180, 181, 6)
        c = ax.contourf(lon, fin, np.array([np.interp(fin, y, k) for k in np.column_stack([s, s[:, 0]]).T]).T, [-2.5, -2, -1.5, -1, -0.6, -0.3, 0.3, 0.6, 1, 1.5, 2, 2.5], cmap=teintes, norm=matplotlib.colors.TwoSlopeNorm(0, -2.2, 2.2), extend="both")
        ax.axhline(np.log10(300), color=ENCRE, lw=0.9, ls=(0, (2, 3)))
        ax.set(ylim=(y[-1], y[0]), xlim=(-180, 180))
        ax.set_yticks(y, ["30 km", "20 km", "15 km", "5 km"])
        ax.set_xticks([])
        ax.tick_params(length=0, labelsize=10.5)
        ax.spines[:].set_visible(False)
        ax.set_title(titre, fontsize=12.5, weight="bold", loc="left", pad=5)
        for x in (-60, -20, 40):
            ax.axvline(x, color="white", lw=1, alpha=0.8)
        if n == len(coupes) - 1:
            for x, nom in ((-154, "Alaska"), (-97, "Canada"), (-40, "Groenland"), (10, "Europe"), (65, "Oural"), (120, "Sibérie")):
                ax.text(x, -0.07, nom, transform=ax.get_xaxis_transform(), fontsize=11.5, ha="center", va="top", weight="bold" if nom == "Europe" else "normal")
    fig.text(0.085, 0.098, "Anomalie anticyclonique", fontsize=11, weight="bold", color="#a83c10", va="center")
    fig.text(0.37, 0.098, "Anomalie dépressionnaire", fontsize=11, weight="bold", color="#173f73", va="center")
    fig.text(0.96, 0.098, "Pointillé : base de la stratosphère", fontsize=11, ha="right", va="center", color=DISCRET)
    return fig


def creer_colonne(coupes, niveaux, titre, source):
    def figure():
        fig = colonne(coupes, niveaux)
        entete(fig, titre, "Coupe d’ouest en est à la latitude de la Scandinavie (60 à 78°N), écart à la normale", source)
        return fig
    enregistrer({"colonne": figure})


def enregistrer(figures):
    with plt.rc_context(STYLE):
        for nom, dessiner in figures.items():
            fig = dessiner()
            fig.savefig(DOCS / f"{nom}.png", facecolor="white")
            plt.close(fig)


def creer(serie, z, jour, normales):
    enregistrer({"carte": lambda: carte(serie, z, jour), "vortex": lambda: etat_vortex(serie, normales),
                 "flux": lambda: flux_saison(serie, normales)})
