"""Ce que deviennent les ruptures passées : 34 réchauffements majeurs de novembre à février, 1960-2021 (dates ERA5, NOAA SSW Compendium), d'après data/descente/era5_jour.csv.

Descente jusqu'au sol selon le critère de Karpechko et al. (2017), du 8e au 52e jour : calotte en moyenne plus haute que la normale à 150 et 850 hPa,
plus de 70 % des jours à 150 hPa et plus de 50 % à 850 hPa. Comparé aux mêmes dates des hivers sans rupture à moins de 60 jours.
"""
from pathlib import Path

import numpy as np
import pandas as pd

D = Path(__file__).resolve().parent.parent / "data" / "descente"
DATES = pd.to_datetime("""1960-01-17 1963-01-27 1965-12-16 1966-02-22 1968-01-07 1968-11-28 1969-03-13 1970-01-02 1971-01-18 1971-03-20 1973-01-31 1977-01-09 1979-02-22 1980-02-29
1981-03-04 1981-12-04 1984-02-24 1985-01-01 1987-01-23 1987-12-08 1988-03-14 1989-02-21 1998-12-15 1999-02-26 2000-03-20 2001-02-11 2001-12-30 2002-02-17 2003-01-18 2004-01-05
2006-01-21 2007-02-24 2008-02-22 2009-01-24 2010-02-09 2010-03-24 2013-01-06 2018-02-12 2019-01-01 2021-01-05""".split())


def ecarts(s, reduit=True):
    """Écart à la saison, tendance linéaire retirée (en écarts-types si `reduit`)."""
    a, t = 2 * np.pi * s.index.dayofyear.values / 365.25, s.index.year + s.index.dayofyear / 366 - 1991
    saison = [np.ones(len(s))] + [f(k * a) for k in (1, 2, 3) for f in (np.cos, np.sin)]
    X, Y = np.array([t, *saison]).T, np.array(saison).T
    r = s.values - X @ np.linalg.lstsq(X, s.values, rcond=None)[0]
    return pd.Series(r / np.sqrt((Y @ np.linalg.lstsq(Y, r ** 2, rcond=None)[0]).clip(1e-6)) if reduit else r, index=s.index)


def main():
    e = pd.read_csv(D / "era5_jour.csv", parse_dates=["date"]).set_index("date")
    a = pd.DataFrame({n: ecarts(e[n]) for n in ("z100", "z150", "z850", "z1000")} | {n: ecarts(e[n], False) for n in ("europe_nord", "europe_ouest", "europe_sud")})
    hiver = [d for d in DATES if d.month != 3]
    temoins = [d for m in sorted({f"{x:%m-%d}" for x in hiver} - {"02-29"}) for y in range(1960, 2022) if (d := pd.Timestamp(f"{y}-{m}")) and abs(DATES - d).min().days > 60 and d.year + (d.month > 6) < 2022]
    f = lambda d, c, i, j: a[c][d + pd.Timedelta(days=i):d + pd.Timedelta(days=j)]
    descend = lambda d: f(d, "z150", 8, 52).mean() > 0 and f(d, "z850", 8, 52).mean() > 0 and (f(d, "z150", 8, 52) > 0).mean() > .7 and (f(d, "z850", 8, 52) > 0).mean() > .5
    print(f"Descente jusqu'au sol : {sum(map(descend, hiver))} ruptures sur {len(hiver)} ; sans rupture : {np.mean([descend(d) for d in temoins]):.0%}")
    bas = pd.Series([f(d, "z100", 7, 13).mean() for d in hiver])
    for nom, k in (("faible", bas <= bas.quantile(1 / 3)), ("moyen ou fort", bas > bas.quantile(1 / 3))):
        g = [d for d, x in zip(hiver, k) if x]
        print(f"Signal {nom} à 100 hPa en deuxième semaine : {sum(map(descend, g))} sur {len(g)} descendent")
    for c in ("z1000", "europe_nord", "europe_ouest", "europe_sud"):
        x, y = np.array([f(d, c, 15, 49).mean() for d in hiver]), np.array([f(d, c, 15, 49).mean() for d in temoins])
        print(f"{c}, jours 15 à 49 : {x.mean():+.2f} après rupture ({(x < 0).mean():.0%} sous la normale), {y.mean():+.2f} sans ({(y < 0).mean():.0%})")


if __name__ == "__main__":
    main()
