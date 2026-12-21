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
    def expected_v6_soliton_squared(self, peak):
        safe_peak = max(peak, galaxy.MIN_BARYON_SPEED2)
        baryonic_index = np.log(galaxy.C_KM_S / np.sqrt(safe_peak)) / np.log(galaxy.PHI)
        x = (galaxy.VACUUM_MODE_INDEX + baryonic_index) / 2
        n = np.floor(x)
        delta = x - n
        weight = (delta**galaxy.PHI / (
            delta**galaxy.PHI + (1 - delta)**galaxy.PHI / galaxy.PHI))
        mode_n2 = (galaxy.C_KM_S * galaxy.PHI**-n)**2
        mode_n1_2 = (galaxy.C_KM_S * galaxy.PHI**-(n + 1))**2
        mode2 = mode_n2 * (1 - weight) + mode_n1_2 * weight
        return mode2 * peak / (peak + galaxy.ETA_GEOM * mode2) if peak else 0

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

    def test_spiral_profile_and_ripple(self):
        amplitude, core = 120., 2.
        x = np.array([1e-8, 1e-6, 0.1, 1., 4., 10.])
        radius = core * np.expm1(x * np.log(galaxy.PHI))
        theta = np.log1p(radius / core) / np.log(galaxy.PHI)
        halo = galaxy.halo_velocity_squared(radius, "fvs_spiral", [amplitude, core])
        np.testing.assert_allclose(halo[:2] / amplitude**2, theta[:2]**2 / 6, rtol=1e-12)
        np.testing.assert_allclose(halo[2:] / amplitude**2, 1 - np.sin(theta[2:]) / theta[2:],
                                   rtol=1e-12)
        epsilon = 0.2
        ripple = galaxy.halo_velocity_squared(radius, "fvs_spiral", [amplitude, core], epsilon)
        np.testing.assert_allclose(ripple, halo * (
            1 + epsilon * np.sin(2 * np.pi * np.log(radius / core) / np.log(galaxy.PHI))))
        with self.assertRaises(ValueError):
            galaxy.halo_velocity_squared(radius, "fvs_spiral", [amplitude, core], 0.5)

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

    def test_cutoff_vectorized_parameters(self):
        radius = np.array([0.0001, 1., 10., 100.])
        core = np.array([2., 2., 2., 2.])
        cutoff = np.array([8., 2., 2.000001, 8.])
        actual = galaxy.cut_soliton_velocity_squared(radius, 1., core, cutoff)
        expected = [galaxy.cut_soliton_velocity_squared(r, 1., c, t)
                    for r, c, t in zip(radius, core, cutoff)]
        np.testing.assert_allclose(actual, expected)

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
                self.assertEqual(len(rows), 8)
                self.assertEqual({row["model"] for row in rows}, set(galaxy.MODELS) | {"fvs_spiral"})
                self.assertTrue(all(row["source"] == "sparc" for row in rows))
                self.assertTrue(all(row["baryon_model"] == "sparc_templates" for row in rows))
                self.assertEqual(sum(row["galaxy"] == "ALL" for row in rows), 4)
                spiral = [row for row in rows if row["model"] == "fvs_spiral"]
                self.assertTrue(all(int(row["n_fitted"]) == 2 for row in spiral))
                self.assertTrue(all(row["cutoff_kpc"] == "" for row in spiral))
                galaxy.main(["--data-dir", str(data), "--fit-mode", "zero-param"])
                with (root / "results" / "track_c_galaxy_summary_zero_param.csv").open() as stream:
                    rows = list(csv.DictReader(stream))
                zero = next(row for row in rows if row["model"] == "fvs_zero_param"
                            and row["galaxy"] == "Example")
                self.assertEqual(zero["source"], "sparc")
                self.assertEqual(int(zero["n_fitted"]), 0)
                self.assertEqual(zero["amplitude_km_s"], "")
                self.assertEqual(zero["scale_kpc"], "")
                peak_index = np.argmax(np.abs(baryon_squared))
                peak = np.abs(baryon_squared[peak_index])
                soliton = self.expected_v6_soliton_squared(peak)
                theta = np.log1p(radii / radii[peak_index]) / np.log(galaxy.PHI)
                spiral = np.where(np.abs(theta) < 1e-3, theta**2 / 6,
                                  1 - np.sin(theta) / theta)
                local_halo_squared = (galaxy.ETA_GEOM * np.abs(baryon_squared)
                                      + soliton * spiral)
                expected = np.sqrt(baryon_squared + local_halo_squared)
                self.assertAlmostEqual(
                    float(zero["chi2"]),
                    np.sum(((expected - observed) / 5)**2),
                )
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

    def test_zero_param_prediction_and_combined_metrics(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "track_c_galaxies").mkdir()
            with patch.object(galaxy, "ROOT", root):
                galaxy.main(["--data-dir", str(root / "absent"), "--fit-mode", "zero-param"])
            path = root / "results" / "track_c_galaxy_summary_zero_param.csv"
            with path.open(newline="") as stream:
                rows = list(csv.DictReader(stream))
            self.assertTrue((root / "track_c_galaxies" /
                             "galaxy_rotation_comparison_zero_param.png").is_file())
            self.assertEqual({row["model"] for row in rows},
                             {"fvs_zero_param", "fvs_uncut", "fvs_cut", "nfw"})
            zero = [row for row in rows if row["model"] == "fvs_zero_param"]
            self.assertEqual(len(zero), 3)
            for curve, baryon in galaxy.synthetic_curves("disk"):
                row = next(row for row in zero if row["galaxy"] == curve.name)
                peak_index = np.argmax(np.abs(baryon))
                peak = np.abs(baryon[peak_index])
                soliton = self.expected_v6_soliton_squared(peak)
                theta = np.log1p(curve.radius / curve.radius[peak_index]) / np.log(galaxy.PHI)
                spiral = np.where(np.abs(theta) < 1e-3, theta**2 / 6,
                                  1 - np.sin(theta) / theta)
                halo_squared = (galaxy.ETA_GEOM * np.abs(baryon)
                                + soliton * spiral)
                expected = np.sqrt(baryon + halo_squared)
                chi2 = np.sum(((expected - curve.observed) / curve.error)**2)
                self.assertEqual(row["amplitude_km_s"], "")
                self.assertEqual(row["scale_kpc"], "")
                self.assertAlmostEqual(float(row["chi2"]), chi2)
            for row in zero:
                self.assertEqual(int(row["n_fitted"]), 0)
                chi2 = float(row["chi2"])
                self.assertTrue(np.isfinite(chi2))
                self.assertAlmostEqual(float(row["aic"]), chi2)
                self.assertAlmostEqual(float(row["bic"]), chi2)
                self.assertAlmostEqual(float(row["chi2_red"]), chi2 / int(row["n_points"]))
            combined = next(row for row in zero if row["galaxy"] == "ALL")
            self.assertAlmostEqual(float(combined["chi2"]),
                                   sum(float(row["chi2"]) for row in zero if row is not combined))
            for row in rows:
                if row["model"] == "nfw":
                    self.assertEqual(int(row["n_fitted"]), 4 if row["galaxy"] == "ALL" else 2)

    def test_quantized_plateau_weight_boundaries_midpoint_and_monotonicity(self):
        delta = np.linspace(0, 1, 1001)
        weight = galaxy.quantized_plateau_weight(delta)
        self.assertEqual(float(galaxy.quantized_plateau_weight(0)), 0.0)
        self.assertEqual(float(galaxy.quantized_plateau_weight(1)), 1.0)
        self.assertTrue(np.all(np.isfinite(weight)))
        self.assertTrue(np.all(np.diff(weight) > 0))
        midpoint = 1 / (1 + galaxy.PHI**(1 / galaxy.PHI))
        self.assertAlmostEqual(float(galaxy.quantized_plateau_weight(midpoint)), 0.5)
        with self.assertRaisesRegex(ValueError, "detuning"):
            galaxy.quantized_plateau_weight(1.01)

    def test_quantized_plateau_scale_is_finite_for_small_baryons(self):
        for peak in (0, 1e-300, galaxy.MIN_BARYON_SPEED2 / 2):
            mode_squared, soliton_squared = galaxy.quantized_plateau_scale(peak)
            self.assertTrue(np.isfinite(mode_squared))
            self.assertTrue(np.isfinite(soliton_squared))
            self.assertGreaterEqual(mode_squared, 0)
            self.assertGreaterEqual(soliton_squared, 0)

    def test_vacuum_mode_and_baryonic_mode_use_logarithmic_midpoint(self):
        vacuum_speed = galaxy.C_KM_S * galaxy.PHI**-galaxy.VACUUM_MODE_INDEX
        mode_squared, _ = galaxy.quantized_plateau_scale(vacuum_speed**2)
        self.assertAlmostEqual(mode_squared, vacuum_speed**2, places=10)

    def test_zero_param_signed_baryons_and_invalid_prediction(self):
        from sparc_loader import RotationCurve

        r = np.array([1., 2., 3., 4.])
        curve = RotationCurve("example", r, np.full(4, 20.), np.ones(4),
                              np.array([-1., 2., 1., 0.]),
                              np.array([2., 4., 8., 2.]), np.zeros(4))
        baryon = galaxy.sparc_baryon_squared(curve)
        params, _, _ = galaxy.zero_param_prediction(curve, baryon)
        self.assertEqual(params, [])
        self.assertAlmostEqual(galaxy.ETA_GEOM, 212 / (248 * galaxy.PHI))
        peak_index = np.argmax(np.abs(baryon))
        peak = np.abs(baryon[peak_index])
        soliton = self.expected_v6_soliton_squared(peak)
        theta = np.log1p(r / r[peak_index]) / np.log(galaxy.PHI)
        profile = 1 - np.sinc(theta / np.pi)
        halo_squared = galaxy.ETA_GEOM * np.abs(baryon) + soliton * profile
        np.testing.assert_allclose(
            galaxy.zero_param_prediction(curve, baryon)[2]**2,
            baryon + halo_squared,
        )
        negative = np.array([-1e6, 4., 2., 1.])
        prediction = galaxy.zero_param_prediction(curve, negative)[2]
        self.assertEqual(prediction[0], 0.)
        self.assertTrue(np.all(np.isfinite(prediction)))
        with np.errstate(over="ignore"), self.assertRaisesRegex(
                ValueError, "velocity squared is not finite"):
            galaxy.zero_param_prediction(curve, np.full(4, 1.7e308))

    def test_zero_param_ugc01281_positivity_correction(self):
        from sparc_loader import RotationCurve

        radius = np.array([0.08, 0.23, 4.99])
        curve = RotationCurve("UGC01281", radius, np.ones(3), np.ones(3),
                              np.zeros(3), np.zeros(3), np.zeros(3))
        baryon = np.array([-33.0975, -27.92125, 584.77805])
        peak_index = np.argmax(np.abs(baryon))
        peak = np.abs(baryon[peak_index])
        soliton = self.expected_v6_soliton_squared(peak)
        theta = np.log1p(radius / radius[peak_index]) / np.log(galaxy.PHI)
        raw_halo = galaxy.ETA_GEOM * np.abs(baryon) + soliton * (1 - np.sinc(theta / np.pi))
        self.assertTrue(np.all(baryon[:2] + raw_halo[:2] < 0))
        prediction = galaxy.zero_param_prediction(curve, baryon)[2]
        np.testing.assert_array_equal(prediction[:2], [0., 0.])
        self.assertAlmostEqual(prediction[2]**2,
                               (1 + galaxy.ETA_GEOM) * baryon[2] + soliton
                               * (1 - np.sin(theta[2]) / theta[2]))

    def test_zero_param_spiral_asymptote_and_radius_fallback(self):
        from sparc_loader import RotationCurve

        radius = np.array([0., 1., 10., 1e9])
        curve = RotationCurve("example", radius, np.ones(4), np.ones(4),
                              np.zeros(4), np.zeros(4), np.zeros(4))
        baryon = np.array([100., 1., 0., 0.])
        _, _, prediction = galaxy.zero_param_prediction(curve, baryon)
        halo = prediction**2 - baryon
        soliton = self.expected_v6_soliton_squared(100)
        theta = np.log1p(radius / 1) / np.log(galaxy.PHI)
        profile = 1 - np.sinc(theta / np.pi)
        self.assertAlmostEqual(halo[1], galaxy.ETA_GEOM + soliton * profile[1])
        self.assertAlmostEqual(halo[2], soliton * profile[2])
        self.assertAlmostEqual(halo[3], soliton * profile[3])
        zero_radius = RotationCurve("zero", np.zeros(2), np.ones(2), np.ones(2),
                                    np.zeros(2), np.zeros(2), np.zeros(2))
        np.testing.assert_allclose(galaxy.zero_param_prediction(zero_radius, [1., 0.])[2]**2,
                                   [1 + galaxy.ETA_GEOM, 0])
        near_center = RotationCurve("near-center", np.array([1e-4, 1., 1e9]),
                                    np.ones(3), np.ones(3), np.zeros(3),
                                    np.zeros(3), np.zeros(3))
        template = np.array([1., 100., 0.])
        _, _, prediction = galaxy.zero_param_prediction(near_center, template)
        theta = np.log1p(near_center.radius[0]) / np.log(galaxy.PHI)
        expected = galaxy.ETA_GEOM + soliton * theta**2 / 6
        self.assertAlmostEqual(prediction[0]**2 - template[0], expected, places=8)

    def test_zero_param_signed_galaxy_has_complete_metrics(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            data = root / "data"
            data.mkdir()
            (root / "track_c_galaxies").mkdir()
            (data / "Bad_rotmod.dat").write_text(
                "".join(f"{r} 20 1 -100 0 0\n" for r in range(1, 6)))
            (data / "Good_rotmod.dat").write_text(
                "".join(f"{r} 20 1 10 0 0\n" for r in range(1, 6)))
            with patch.object(galaxy, "ROOT", root):
                galaxy.main(["--data-dir", str(data), "--fit-mode", "zero-param"])
            with (root / "results" / "track_c_galaxy_summary_zero_param.csv").open() as stream:
                rows = list(csv.DictReader(stream))
            zero = {row["galaxy"]: row for row in rows if row["model"] == "fvs_zero_param"}
            self.assertEqual(set(zero), {"Bad", "Good", "ALL"})
            for name in ("Bad", "Good", "ALL"):
                self.assertTrue(all(zero[name][key] != "" for key in ("chi2", "chi2_red", "aic", "bic")))

    def test_global_shared_density_and_ripple_comparison(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "track_c_galaxies").mkdir()
            with patch.object(galaxy, "ROOT", root):
                galaxy.main(["--data-dir", str(root / "absent"),
                             "--fit-mode", "global", "--fit-ripple"])
            path = root / "results" / "track_c_galaxy_summary_global_ripple.csv"
            with path.open(newline="") as stream:
                rows = list(csv.DictReader(stream))
            models = {row["model"] for row in rows}
            self.assertEqual(models, {"fvs_uncut", "fvs_cut", "nfw",
                                      "fvs_uncut_ripple", "fvs_cut_ripple"})
            for model in ("fvs_uncut", "fvs_cut", "fvs_uncut_ripple", "fvs_cut_ripple"):
                group = [row for row in rows if row["model"] == model]
                all_row = next(row for row in group if row["galaxy"] == "ALL")
                individuals = [row for row in group if row["galaxy"] != "ALL"]
                expected_k = 3 + ("cut" in model and "uncut" not in model) + model.endswith("_ripple")
                self.assertEqual(int(all_row["n_fitted"]), expected_k)
                self.assertAlmostEqual(float(all_row["chi2"]),
                                       sum(float(row["chi2"]) for row in individuals))
                self.assertAlmostEqual(float(all_row["aic"]),
                                       float(all_row["chi2"]) + 2 * expected_k)
                density = float(all_row["shared_surface_density_msun_kpc2"])
                for row in individuals:
                    self.assertEqual(row["aic"], "")
                    self.assertEqual(row["n_fitted"], "")
                    amplitude = float(row["amplitude_km_s"])
                    core = float(row["scale_kpc"])
                    self.assertAlmostEqual(amplitude**2 / (4 * np.pi * galaxy.G * core) / density,
                                           1.0, places=10)
                    if model.endswith("_ripple"):
                        self.assertLess(abs(float(row["ripple_amplitude"])), 0.5)
                        self.assertEqual(row["ripple_amplitude"], all_row["ripple_amplitude"])
                if model.startswith("fvs_cut"):
                    ratio = float(all_row["shared_cutoff_core_ratio"])
                    for row in individuals:
                        self.assertAlmostEqual(float(row["cutoff_kpc"]) /
                                               float(row["scale_kpc"]), ratio)

    def test_all_modes_reuses_identical_fits(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "track_c_galaxies").mkdir()
            with (patch.object(galaxy, "ROOT", root),
                  patch.object(galaxy, "fit_curve", wraps=galaxy.fit_curve) as per_curve,
                  patch.object(galaxy, "fit_shared", wraps=galaxy.fit_shared) as shared):
                galaxy.main(["--data-dir", str(root / "absent"), "--all-modes"])
            self.assertEqual(per_curve.call_count, 14)
            self.assertEqual(shared.call_count, 4)
            for suffix in ("", "_ripple", "_global", "_global_ripple", "_zero_param"):
                self.assertTrue((root / "results" /
                                 f"track_c_galaxy_summary{suffix}.csv").is_file())
                self.assertTrue((root / "track_c_galaxies" /
                                 f"galaxy_rotation_comparison{suffix}.png").is_file())

    def test_fast_modes_excludes_global_and_reuses_fits(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / "track_c_galaxies").mkdir()
            with (patch.object(galaxy, "ROOT", root),
                  patch.object(galaxy, "fit_curve", wraps=galaxy.fit_curve) as per_curve,
                  patch.object(galaxy, "fit_shared") as shared):
                galaxy.main(["--data-dir", str(root / "absent"), "--fast-modes"])
            self.assertEqual(per_curve.call_count, 14)
            shared.assert_not_called()
            with (root / "results" / "track_c_galaxy_summary_ripple.csv").open() as stream:
                spiral = [row for row in csv.DictReader(stream)
                          if row["model"] == "fvs_spiral_ripple"]
            self.assertEqual(len(spiral), 3)
            for row in spiral:
                k = 6 if row["galaxy"] == "ALL" else 3
                self.assertEqual(int(row["n_fitted"]), k)
                self.assertAlmostEqual(float(row["aic"]), float(row["chi2"]) + 2 * k)
                self.assertAlmostEqual(float(row["bic"]),
                                       float(row["chi2"]) + k * np.log(int(row["n_points"])))
                self.assertEqual(row["cutoff_kpc"], "")
            for suffix in ("", "_ripple", "_zero_param"):
                self.assertTrue((root / "results" /
                                 f"track_c_galaxy_summary{suffix}.csv").is_file())
            self.assertFalse((root / "results" / "track_c_galaxy_summary_global.csv").exists())

    def test_physical_shared_core_recovery(self):
        curve = galaxy.synthetic_curves("disk")[0][0]
        baryon = np.full_like(curve.radius, -100.)
        density = 3e8
        bounds = np.log([curve.radius.min() * 1e-3, curve.radius.max() * 1e3])
        core = galaxy._physical_shared_core(curve, baryon, "fvs_uncut",
                                            density, None, 0., bounds)
        amplitude = np.sqrt(4 * np.pi * galaxy.G * density * core)
        total = baryon + galaxy.halo_velocity_squared(
            curve.radius, "fvs_uncut", [amplitude, core])
        self.assertTrue(np.all(total >= 0))
        with self.assertRaisesRegex(ValueError, "no physical core"):
            galaxy._physical_shared_core(curve, baryon * 1e20, "fvs_uncut",
                                         density, None, 0., bounds)

    def test_shared_fit_has_bounded_search_and_sparse_refinement(self):
        with (patch.object(galaxy, "differential_evolution",
                           wraps=galaxy.differential_evolution) as search,
              patch.object(galaxy, "least_squares",
                           wraps=galaxy.least_squares) as refine):
            galaxy.fit_shared(galaxy.synthetic_curves("disk"), "fvs_uncut")
        self.assertEqual(search.call_args.kwargs["maxiter"], 40)
        self.assertEqual(search.call_args.kwargs["popsize"], 4)
        sparsity = refine.call_args.kwargs["jac_sparsity"].toarray()
        self.assertEqual(sparsity.shape, (60, 3))
        self.assertTrue(np.all(sparsity[:, 0]))
        self.assertTrue(np.all(sparsity[:30, 1]) and not np.any(sparsity[:30, 2]))
        self.assertTrue(np.all(sparsity[30:, 2]) and not np.any(sparsity[30:, 1]))

    def test_ripple_modulates_halo_and_enforces_bound(self):
        radius = np.array([1.2, 1.2 * galaxy.PHI, 2.5])
        for model, parameters in (("fvs_uncut", [100, 1]),
                                  ("fvs_cut", [100, 1, 5])):
            smooth = galaxy.halo_velocity_squared(radius, model, parameters)
            modulated = galaxy.halo_velocity_squared(radius, model, parameters, ripple=0.25)
            expected = 1 + 0.25 * np.sin(2 * np.pi * np.log(radius) / np.log(galaxy.PHI))
            np.testing.assert_allclose(modulated / smooth, expected)
            with self.assertRaises(ValueError):
                galaxy.halo_velocity_squared(radius, model, parameters, ripple=0.5)

    def test_shared_fit_recovers_planted_ripple(self):
        from sparc_loader import RotationCurve

        curves = []
        density, epsilon = 3e8, 0.23
        for index, core in enumerate((1.0, 2.2)):
            radius = np.geomspace(0.15, 12, 35)
            baryon = np.full_like(radius, 30)
            amplitude = np.sqrt(4 * np.pi * galaxy.G * density * core)
            halo = galaxy.halo_velocity_squared(radius, "fvs_uncut", [amplitude, core], epsilon)
            observed = np.sqrt(baryon**2 + halo)
            curve = RotationCurve(str(index), radius, observed, np.ones_like(radius),
                                  np.zeros_like(radius), baryon, np.zeros_like(radius))
            curves.append((curve, baryon**2))
        shared, _, ripple, fits = galaxy.fit_shared(curves, "fvs_uncut", True)
        self.assertAlmostEqual(shared / density, 1, places=4)
        self.assertAlmostEqual(ripple, epsilon, places=4)
        np.testing.assert_allclose([fit[0][1] for fit in fits], [1.0, 2.2], rtol=1e-4)
        self.assertLess(sum(fit[1] for fit in fits), 1e-6)
        parameters, chi2, _ = galaxy.fit_curve(*curves[0], "fvs_uncut", fit_ripple=True)
        self.assertAlmostEqual(parameters[-1], epsilon, places=4)
        self.assertLess(chi2, 1e-6)


if __name__ == "__main__":
    unittest.main()
