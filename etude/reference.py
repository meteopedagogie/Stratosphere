"""Vent observé des hivers 2006-2021, lu dans l'état de départ des rejeux de l'IFS, initialisés avec ERA5.

Un départ tous les jours impairs : échéance 0 pour ce jour, échéance de 24 h pour le lendemain. Écrit data/s2s/reference.csv.
"""
import sys

import pandas as pd

import s2s

SORTIE = s2s.DOSSIER / "reference.csv"


def jours_utiles():
    """Jours impairs (année du modèle 2026, ou 2025 pour la fin d'année) qui couvrent toutes les échéances notées."""
    besoin = {pd.Timestamp(d) + pd.Timedelta(days=e) for d in s2s.DATES for e in range(15)}
    besoin = {(j.month, j.day) for j in besoin}
    return sorted({(m, d if d % 2 else d - 1) for m, d in besoin if (m, d) != (2, 29)}, key=lambda x: (x[0] < 7, x))


def main():
    s2s.ANNEES = [str(a) for a in range(2006, 2022)]
    t = pd.read_csv(SORTIE) if SORTIE.exists() else pd.DataFrame(columns=["date", "vent", "jour"])
    for m, d in jours_utiles():
        cle = f"{m:02d}-{d:02d}"
        if cle in set(t["jour"]):
            continue
        try:
            s2s.demander("ecmwf", f"2026-{cle}", "control_forecast", ["0", "24"], "/tmp/ref.grib")
            x = s2s.lire("/tmp/ref.grib")
        except Exception as e:
            print(cle, type(e).__name__, str(e)[:300], file=sys.stderr, flush=True)
            continue
        x["date"] = pd.to_datetime(x["depart"]) + pd.to_timedelta(x["echeance"], unit="D")
        t = pd.concat([t, x[["date", "vent"]].assign(jour=cle)])
        t.to_csv(SORTIE, index=False)
        print(cle, len(x), flush=True)


if __name__ == "__main__":
    main()
