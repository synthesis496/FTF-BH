import unittest
import tempfile
import csv
import contextlib
import io
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.integrate import quad

import galaxy_rotation_test as galaxy
from sparc_loader import load_sparc_directory, load_sparc_file


class GalaxyRotationTest(unittest.TestCase):
    def test_geometric_factors(self):
        self.assertAlmostEqual(galaxy.ETA_GEOM, 0.5283193775, places=9)
        self.assertAlmostEqual(np.sqrt(galaxy.ETA_GEOM), 0.7268558162, places=9)

    def test_smooth_soliton_formula_and_asymptote(self):
        parameters = galaxy.GALAXIES[0]
        r = 2 * parameters["core_kpc"]
        expected_profile = 1 - np.arctan(2) / 2
        scale = galaxy.ETA_GEOM * galaxy.G * parameters["mass"] / parameters["disk_kpc"]
        self.assertAlmostEqual(
            galaxy.soliton_velocity_squared(
                r, parameters["mass"], parameters["disk_kpc"], parameters["core_kpc"]
            ),
            scale * expected_profile,
        )
        _, baryon, fvs_at_r, _ = galaxy.rotation_curves(np.array([r]), parameters)
        self.assertAlmostEqual(fvs_at_r[0] ** 2, baryon[0] ** 2 + scale * expected_profile)
        radii = parameters["disk_kpc"] * np.array([1e4, 1e6, 1e8])
        _, newton, fvs, _ = galaxy.rotation_curves(radii, parameters)
        plateau = np.sqrt(scale)
        self.assertLess(abs(fvs[-1] / plateau - 1), 1e-6)
        self.assertLess(abs(fvs[-1] / plateau - 1), abs(fvs[0] / plateau - 1))
        self.assertLess(newton[-1] / plateau, 1e-3)

    def test_log_periodic_ripple(self):
        parameters = galaxy.GALAXIES[0]
        core = parameters["core_kpc"]
        radii = core * np.array([2.0, 2.0 * galaxy.PHI])
        smooth = galaxy.soliton_velocity_squared(
            radii, parameters["mass"], parameters["disk_kpc"], core
        )
        modulated = galaxy.soliton_velocity_squared(
            radii, parameters["mass"], parameters["disk_kpc"], core, ripple=0.03
        )
        np.testing.assert_allclose(modulated / smooth, [modulated[0] / smooth[0]] * 2)
        self.assertFalse(np.allclose(modulated, smooth))

    def test_core_and_invalid_parameters(self):
        value = galaxy.soliton_velocity_squared(1e-8, 1e10, 1.0, 1.0)
        self.assertGreater(value, 0)
        self.assertAlmostEqual(
            value / (galaxy.ETA_GEOM * galaxy.G * 1e10 * 1e-16 / 3), 1.0
        )
        for radius, ripple in ((0, 0), (1, 1), (float("nan"), 0)):
            with self.subTest(radius=radius, ripple=ripple), self.assertRaises(ValueError):
                galaxy.soliton_velocity_squared(radius, 1e10, 1.0, 1.0, ripple)

    def test_mass_normalization(self):
        self.assertAlmostEqual(galaxy.nfw_enclosed_mass(85.0, 8e11, 85.0, 4), 8e11)
        self.assertAlmostEqual(galaxy.enclosed_disk_mass(1000, 4e10, 2), 4e10)
        with self.assertRaises(ValueError):
            galaxy.circular_velocity(0, 1)

    def test_exact_exponential_disk(self):
        # Freeman disk peak at approximately 2.15 scale lengths.
        mass, scale = 4e10, 2.0
        radii = scale * np.array([0, 1, 2.15, 4, 1e5])
        velocities = galaxy.exponential_disk_velocity(radii, mass, scale)
        self.assertEqual(velocities[0], 0)
        self.assertAlmostEqual(velocities[2] / np.sqrt(galaxy.G * mass / scale),
                               0.6221, places=4)
        self.assertGreater(velocities[2], velocities[1])
        self.assertGreater(velocities[2], velocities[3])
        self.assertAlmostEqual(velocities[-1] ** 2 / (galaxy.G * mass / radii[-1]),
                               1, places=7)
        spherical = galaxy.rotation_curves(np.array([2.15 * scale]), galaxy.GALAXIES[0],
                                           baryon_model="spherical")[1]
        self.assertNotAlmostEqual(spherical[0], velocities[2])
        with self.assertRaises(ValueError):
            galaxy.exponential_disk_velocity(-1, mass, scale)

    def test_cutoff_integral_and_limits(self):
        for core, cutoff in ((2, 8), (2, 2), (2, 2.000001)):
            for r in (1e-4, 1, 10, 100):
                with self.subTest(core=core, cutoff=cutoff, radius=r):
                    integral = quad(lambda s: s**2 * cutoff**2 /
                                    ((s**2 + core**2) * (s**2 + cutoff**2)),
                                    0, r)[0] / r
                    actual = galaxy.cut_soliton_velocity_squared(r, 1, core, cutoff)
                    np.testing.assert_allclose(actual, integral, rtol=2e-8)
        self.assertLess(galaxy.cut_soliton_velocity_squared(1e6, 1, 2, 8),
                        galaxy.cut_soliton_velocity_squared(1e4, 1, 2, 8))

    def test_sparc_parser_and_signed_components(self):
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "NGC0001_rotmod.dat"
            path.write_text("# Distance = 10 Mpc\n# Rad Vobs errV Vgas Vdisk Vbul\n"
                            "1.0 100 5 -10 40 20 123 456\n"
                            "2.0 110 6 15 50 0 100 0 # comment\n")
            curve = load_sparc_file(path)
            self.assertEqual(curve.name, "NGC0001")
            np.testing.assert_allclose(curve.radius, [1, 2])
            np.testing.assert_allclose(curve.error, [5, 6])
            np.testing.assert_allclose(galaxy.sparc_baryon_squared(curve),
                                       [-100 + 0.5 * 1600 + 0.7 * 400,
                                        225 + 0.5 * 2500])
            self.assertEqual(len(load_sparc_directory(temporary)), 1)
            self.assertEqual(load_sparc_directory(Path(temporary) / "missing"), [])
            path.write_text("1 100 0 0 10 0\n")
            with self.assertRaisesRegex(ValueError, "errors"):
                load_sparc_file(path)
            path.write_text("1 100 5 0 10\n")
            with self.assertRaisesRegex(ValueError, "six columns"):
                load_sparc_file(path)

    def test_global_fit_and_information_criteria(self):
        curve, baryon_squared = galaxy.synthetic_curves("disk")[0]
        spherical_curve, spherical_baryon_squared = galaxy.synthetic_curves("spherical")[0]
        np.testing.assert_array_equal(curve.observed, spherical_curve.observed)
        self.assertFalse(np.allclose(baryon_squared, spherical_baryon_squared))
        params, chi2, prediction = galaxy.fit_curve(curve, baryon_squared, "nfw")
        np.testing.assert_allclose(prediction, curve.observed, rtol=1e-5)
        self.assertLess(chi2, 1e-8)
        row = galaxy.metric_row(curve.name, "synthetic", "nfw", len(curve.radius),
                                len(params), chi2, params)
        self.assertAlmostEqual(row["chi2_red"], chi2 / (len(curve.radius) - 2))
        self.assertAlmostEqual(row["aic"], chi2 + 4)
        self.assertAlmostEqual(row["bic"], chi2 + 2 * np.log(len(curve.radius)))

    def test_sparc_end_to_end_and_spherical_rejection(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            data = root / "data" / "sparc"
            data.mkdir(parents=True)
            (root / "track_c_galaxies").mkdir()
            radii = np.linspace(0.5, 10, 12)
            gas = np.full_like(radii, 10)
            disk = np.linspace(20, 50, len(radii))
            baryon_squared = gas**2 + 0.5 * disk**2
            observed = np.sqrt(baryon_squared + galaxy.halo_velocity_squared(
                radii, "nfw", [160, 4]))
            path = data / "Example_rotmod.dat"
            path.write_text("# Rad Vobs errV Vgas Vdisk Vbul\n" + "".join(
                f"{r} {v} 5 {g} {d} 0\n"
                for r, v, g, d in zip(radii, observed, gas, disk)))
            with patch.object(galaxy, "ROOT", root):
                galaxy.main(["--data-dir", str(data)])
                with (root / "results" / "track_c_galaxy_summary.csv").open() as stream:
                    rows = list(csv.DictReader(stream))
                self.assertEqual(len(rows), 6)
                self.assertEqual({row["model"] for row in rows}, set(galaxy.MODELS))
                self.assertTrue(all(row["source"] == "sparc" for row in rows))
                self.assertTrue(all(row["baryon_model"] == "sparc_templates" for row in rows))
                self.assertEqual(sum(row["galaxy"] == "ALL" for row in rows), 3)
                with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                    galaxy.main(["--data-dir", str(data), "--baryon-model", "spherical"])

    def test_missing_data_directory_falls_back_offline(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "track_c_galaxies").mkdir()
            with patch.object(galaxy, "ROOT", root):
                galaxy.main(["--data-dir", str(root / "absent")])
            with (root / "results" / "track_c_galaxy_summary.csv").open() as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual({row["source"] for row in rows}, {"synthetic"})
            self.assertEqual({row["galaxy"] for row in rows},
                             {"Synthetic z=6", "Synthetic z=11", "ALL"})


if __name__ == "__main__":
    unittest.main()
