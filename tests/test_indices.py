import sys
import unittest
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "src"))
import blocages
import etat
import gem
import gfs
import indices
import normale
import noter
import observer
import alignement
import ponderer
import position
import temperature
import trajet
import semaines
import prevoir

LAT, LON = np.arange(90, -1, -1.0), np.arange(0, 360, 1.0)
G, L = np.meshgrid(np.radians(LAT), np.radians(LON), indexing="ij")


class TestIndices(unittest.TestCase):
    def test_vent(self):
        self.assertAlmostEqual(indices.moyenne_zonale(np.cos(G) * 40, LAT), 20)

    def test_calotte_constante(self):
        self.assertAlmostEqual(indices.moyenne_calotte(np.full(G.shape, 205.0), LAT), 205)

    def test_flux_separe_les_ondes(self):
        v = 10 * np.cos(L) + 4 * np.cos(2 * L + 1)
        t = 6 * np.cos(L) + 5 * np.cos(2 * L + 1)
        total, ondes = indices.flux_chaleur(v, t, LAT)
        self.assertAlmostEqual(ondes[0], 30)
        self.assertAlmostEqual(ondes[1], 10)
        self.assertAlmostEqual(total, 40)

    def test_energie_par_zone(self):
        rng = np.random.default_rng(0)
        v, t, z = (np.real(np.fft.ifft(np.fft.fft(rng.normal(size=G.shape)) * (np.abs(np.fft.fftfreq(360, 1 / 360)) < 6))) for _ in range(3))
        e = indices.energie_par_zone(10 * v, 5 * t, 200 * z, LAT, LON)
        self.assertAlmostEqual(sum(e.values()), indices.flux_chaleur(10 * v, 5 * t, LAT)[0])
        # onde 1 inclinée vers l'ouest avec l'altitude : sans oscillation locale, chaque degré contribue autant
        phase = 2 * L
        f, a = 2 * 7.292e-5 * np.sin(G), 6.371e6
        zo = 300 * np.cos(phase)
        vo = 9.80665 / np.maximum(f * a * np.cos(G), 1.0) * -2 * 300 * np.sin(phase)
        to = 5 * np.cos(phase + 1)
        e = indices.energie_par_zone(vo, to, zo, LAT, LON)
        par_degre = [x / (est - ouest) for x, (ouest, est) in zip(e.values(), indices.ZONES.values())]
        self.assertLess(np.ptp(par_degre), 0.02 * abs(np.mean(par_degre)))

    def test_vortex_centre_puis_decale(self):
        z = 28000 + 8000 * (1 - np.sin(G)) * 4
        lat, _, ratio = indices.geometrie(z, LAT, LON)
        self.assertGreater(lat, 89.9)
        self.assertAlmostEqual(ratio, 1, places=2)
        pole = np.radians(70), np.radians(60)
        cosd = np.sin(G) * np.sin(pole[0]) + np.cos(G) * np.cos(pole[0]) * np.cos(L - pole[1])
        lat, lon, _ = indices.geometrie(28000 + 32000 * (1 - cosd), LAT, LON)
        self.assertAlmostEqual(lat, 70, delta=1.5)
        self.assertAlmostEqual(lon, 60, delta=1)

    def test_rechauffement_majeur(self):
        j = pd.date_range("2026-10-01", "2027-02-28")
        vent = pd.Series(20.0, j)
        vent["2026-11-11":"2026-11-12"] = -2
        vent["2026-11-20"] = -1  # moins de 20 jours après : même événement
        vent["2027-01-25":"2027-01-30"] = -5
        self.assertEqual([f"{d:%m-%d}" for d in etat.rechauffements_majeurs(vent)], ["11-11", "01-25"])

    def test_normale(self):
        j = pd.date_range("1990-01-01", "2021-12-31")
        h = pd.DataFrame({"vent": 30.0, "temperature": -60.0, "flux": 10.0}, index=j)
        n = normale.resumer(h)
        self.assertEqual(len(n), 3 * 366)
        self.assertFalse(n.isna().any().any())

    def test_moyenne_des_sources(self):
        j = pd.date_range("2026-12-01", periods=2, name="date")
        def table(vent, lon, n):
            return pd.DataFrame({"vent": vent, "centre_lat": 80.0, "centre_lon": lon}, index=j[:n])
        m = observer.combiner({"cep": table(30.0, 350.0, 2), "gfs": table(32.0, 10.0, 1)})
        self.assertEqual(list(m["vent"]), [31, 30])
        self.assertEqual(list(m["vent_max"]), [32, 30])
        self.assertEqual(list(m["sources"]), [2, 1])
        self.assertEqual(list(m["noms"]), ["cep+gfs", "cep"])
        self.assertAlmostEqual(np.cos(np.radians(m["centre_lon"].iloc[0])), 1, places=5)

    def test_index_gfs(self):
        lignes = [f"{i}:{100 * i}:d=2026123000{motif}anl:" for i, motif in enumerate([*gfs.CHAMPS, ":RH:1000 mb:"])]
        self.assertEqual(gfs.tranches("\n".join(lignes))["t10"], "100-199")
        with self.assertRaises(ValueError):
            gfs.tranches(lignes[0])

    def test_blocages(self):
        ouest = 5700 - 14 * (LAT[:, None] - 0) * np.ones(len(LON))  # courant d'ouest partout
        self.assertFalse(blocages.points_bloques(ouest, LAT).any())
        dome = ouest + 500 * np.exp(-((LAT[:, None] - 60) / 7) ** 2 - ((LON - 65) / 15) ** 2)
        p = blocages.part_bloquee(blocages.points_bloques(dome, LAT), LAT, LON)
        self.assertGreater(p["oural"], 10)
        self.assertEqual(p["pacifique"], 0)

    def test_grille_gem(self):
        champ = lambda la, lo: 3 * la + 10 * np.cos(np.radians(lo))
        for lat in (np.linspace(-90, 90, 1201), np.linspace(90, -90, 1201)):
            lon = -180 + 0.15 * np.arange(2400)
            r = gem.regrouper(champ(lat[:, None], lon[None, :]), lat, lon)
            self.assertLess(np.abs(r - champ(LAT[:, None], LON[None, :])).max(), 0.001)

    def test_poids(self):
        self.addCleanup(setattr, ponderer, "BILAN", ponderer.BILAN)
        ponderer.BILAN = Path("absent.csv")
        jours = pd.date_range("2026-10-01", periods=30, freq="3D")
        def notes(m, crps, n):
            return pd.DataFrame({"modele": m, "calcul": jours[:n], "echeance": 12, "indice": "vent", "ecart": 0.0, "crps": crps})
        r = ponderer.regler(pd.concat([notes("cep", 1.0, 30), notes("gefs", 2.0, 30), notes("geps", 2.0, 3)]), ["cep", "gefs", "geps"])[("vent", (11, 14))]
        self.assertAlmostEqual(sum(r.values()), 1)
        self.assertLess(r["gefs"], r["geps"])  # même score, mais jugé sur plus de cas
        self.assertLessEqual(max(r.values()), 0.45 + 1e-9)
        t = pd.concat([pd.DataFrame({"date": pd.Timestamp("2027-01-14"), "membre": [str(i) for i in range(n)], "vent": v, "modele": m})
                       for m, n, v in (("cep", 50, 20.0), ("gefs", 10, -5.0))])
        x = ponderer.appliquer(t, {}, "vent", dict.fromkeys(("cep", "gefs"), pd.Timestamp("2027-01-02")))
        self.assertAlmostEqual(x[x["modele"] == "gefs"]["poids"].sum(), 0.5)
        self.assertAlmostEqual(ponderer.quantiles(x)[0.1].iloc[0], -5 - 2.2)  # biais de la NOAA retiré à 11-14 jours

    def test_semaines(self):
        w = semaines.poids({"ecmwf": 0, "cma": 0, "gefs": 0}, [15, 21], {"ecmwf": 100, "cma": 3, "gefs": 31})
        self.assertAlmostEqual(sum(w.values()), 1)
        self.assertLess(w["cma"], w["ecmwf"])  # trois scénarios seulement
        for r in semaines.resumer(pd.Timestamp("2026-12-31")):
            self.assertLessEqual(r["vent"]["p10"], r["vent"]["mediane"])
            self.assertTrue(0 <= r["probabilite_vent_est"] <= 100)
            self.assertAlmostEqual(sum(m["poids"] for m in r["modeles"].values()), 100, delta=4)

    def test_centre_anticyclone(self):
        z = np.zeros((len(position.LAT), len(position.LON)))
        z[list(position.LAT).index(60), list(position.LON).index(15)] = 200
        self.assertEqual(position.centre(z), (60, 15, 200.0))
        y, x = np.meshgrid(position.LAT, (position.LON + 180) % 360 - 180, indexing="ij")
        self.assertTrue(np.isnan(position.centre(300 * np.exp(-((y - 60) / 9) ** 2 - ((x - 72) / 20) ** 2))[0]))  # centre hors du domaine

    def test_signaux(self):
        j = pd.date_range("2026-12-01", periods=20)
        b = pd.DataFrame({n: 100. for n in alignement.SECTEURS}, index=j)
        nf = pd.DataFrame({"moyenne": 10., "ecart_type": 5.}, index=j.strftime("%m-%d"))
        ref = {"ecart_type": dict.fromkeys(alignement.SECTEURS, 100.), "blocages": .5, "energie": .5}
        s = alignement.signaux(b, pd.Series(10., index=j), pd.Series(1., index=j), ref, nf).iloc[-1]
        self.assertAlmostEqual(s["blocages"], 2)
        self.assertAlmostEqual(s["energie"], 0)
        self.assertEqual(int((s > alignement.SEUIL).sum()), 2)

    def test_regimes(self):
        m = np.load(position.DOSSIER / "modele_regimes.npz")
        self.assertEqual(len(m["centres"]), len(position.REGIMES))
        z = np.full((1, len(position.LAT), len(position.LON)), 5400.)
        self.assertIn(position.regimes(z, pd.DatetimeIndex(["2027-01-15"]))[0], (*position.REGIMES, "Peu marqué"))

    def test_crps(self):
        self.assertAlmostEqual(noter.crps([3.0, 3.0, 3.0], 5.0), 2)
        x = np.random.default_rng(1).normal(size=4000)
        self.assertAlmostEqual(noter.crps(x, 0.0), 0.2337, delta=0.02)  # valeur théorique pour une loi normale


class Temperature(unittest.TestCase):
    def test_evolution(self):
        t = pd.DataFrame({"mediane": [-66, -70, -50, -36, -45]}, index=pd.date_range("2027-01-02", periods=5))
        creux, debut, sommet, fin = temperature.evolution(t, -65.)
        self.assertEqual((creux, debut.day, sommet, fin.day), (-70, 3, -36, 5))

class Trajet(unittest.TestCase):
    def carte(self, *centres):
        y, x = np.meshgrid(trajet.LAT, trajet.LON, indexing="ij")
        return 31000 - sum(1500 * np.exp(-((y - a) / 8) ** 2 - ((((x - b + 180) % 360) - 180) / 30) ** 2) for a, b in centres)

    def test_morceaux(self):
        self.assertEqual(len(trajet.morceaux(self.carte((66, 0)))), 1)  # à cheval sur le méridien 0°
        self.assertEqual(len(trajet.morceaux(self.carte((60, 90), (60, 270)))), 2)
        polaire = np.full((len(trajet.LAT), len(trajet.LON)), 31000.)
        polaire[:5] = 29000
        self.assertEqual(len(trajet.morceaux(polaire)), 1)

    def test_periodes(self):
        jour, n = pd.Timestamp("2027-01-01"), trajet.NIVEAUX
        champs = {(jour + pd.Timedelta(days=j), f"{m:02d}", q): np.full((2, 2), j) for j in range(1, 10) for m in range(20) for q in n}
        debuts, z = trajet.assembler(champs, jour)
        self.assertEqual([d.day for d in debuts], [2, 7])  # la deuxième période n'a que 4 jours
        self.assertEqual((z[0].shape, float(z[0].mean()), float(z[1].mean())), ((20, 4, 2, 2), 3, 7.5))


if __name__ == "__main__":
    unittest.main()
