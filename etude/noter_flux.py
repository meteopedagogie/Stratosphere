"""Fiabilité du flux de chaleur (100 hPa, 45-75°N) de GEFS à 1-14 jours sur 20 hivers, comparée à la saison seule (mêmes dates à 3 jours près, autres hivers)."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path[:0] = [str(Path(__file__).resolve().parent), str(Path(__file__).resolve().parent.parent / "src")]
import noter
from noter_longue import LONGUE, hiver

ref = pd.read_csv(LONGUE / "flux_reference.csv", parse_dates=["depart"]).set_index("depart")["flux"]
g = pd.read_csv(LONGUE / "flux_gefs.csv", parse_dates=["depart"])
p = g.pivot_table(index=["depart", "heures"], columns="membre", values="flux").dropna()
membres, p = list(p.columns), p.reset_index()
p["date"] = p["depart"] + pd.to_timedelta(p["heures"], unit="h")
p["o"] = ref.reindex(p["date"]).values
p = p.dropna()
hivers = sorted({hiver(d) for d in ref.index})
saison = {d: np.concatenate([ref.reindex([d + pd.DateOffset(years=h - hiver(d)) + pd.Timedelta(days=q) for q in (-3, 0, 3)]).dropna().values for h in hivers if h != hiver(d)]) for d in p["date"].unique()}
p["crps"] = [noter.crps(a, o) for a, o in zip(p[membres].values, p["o"])]
p["repere"] = [noter.crps(saison[d], o) for d, o in zip(p["date"], p["o"])]
for a, b in noter.TRANCHES:
    x = p[(p["heures"] // 24).between(a, b)]
    m = x[membres].mean(axis=1)
    print(f"{a}-{b} jours : {len(x)} cas, biais {(m - x['o']).mean():+.1f}, erreur {(m - x['o']).abs().mean():.1f}, corrélation {np.corrcoef(m, x['o'])[0, 1]:.2f}, gain {1 - x['crps'].sum() / x['repere'].sum():.0%}")
