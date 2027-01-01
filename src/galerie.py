"""Galerie de tous les graphiques pour la page d'accueil du dépôt, dans l'ordre de la page web.

Les fichiers sont sur la branche « graphiques », remplacée chaque jour par .github/workflows/quotidien.yml : le dépôt garde tous les graphiques du jour sans grossir.
"""
import html
import re
from pathlib import Path

DEPOT = "meteopedagogie/Stratosphere"
DOSSIER = f"https://github.com/{DEPOT}/tree/graphiques"


def galerie(page, docs, version):
    """Markdown : un titre par section de la page, puis ses graphiques (ceux dont le fichier existe)."""
    r, titre, vus = [f"**[Les fichiers des graphiques]({DOSSIER})**"], None, set()
    for m in re.finditer(r'<h[12][^>]*>(.*?)</h[12]>|<img src="([\w-]+\.png)[^"]*"[^>]*?alt="([^"]*)"', page, re.S):
        if m[1] is not None:
            titre = html.unescape(re.sub(r"<[^>]+>", "", m[1])).strip()
        elif m[2] != "logo.png" and m[2] not in vus and (Path(docs) / m[2]).exists():
            vus.add(m[2])
            if titre:
                r.append(f"### {titre}")
                titre = None
            r.append(f'<a href="https://github.com/{DEPOT}/blob/graphiques/{m[2]}"><img src="https://raw.githubusercontent.com/{DEPOT}/graphiques/{m[2]}?{version}" width="700" alt="{m[3]}"></a>')
    return "\n\n".join(r)
