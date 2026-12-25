import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np
from scipy.integrate import quad

import density_first_comparison as density
import galaxy_rotation_test as legacy


class DensityFirstComparisonTests(unittest.TestCase):
    def test_modulated_density_is_nonnegative_on_positive_radii(self):
        radius = np.geomspace(1e-8, 1e5, 1200)
        for epsilon in (-0.999, -0.5, 0.0, 0.5, 0.999):
            with self.subTest(epsilon=epsilon):
                result = density.rho_mod(radius, 120.0, 2.0, 30.0, epsilon, np.sqrt(2))
                self.assertTrue(np.all(np.isfinite(result)))
                self.assertTrue(np.all(result >= 0))
                envelope = density.rho_cut(radius, 120.0, 2.0, 30.0)
                self.assertTrue(np.all(result >= (1 - abs(epsilon)) * envelope))
                self.assertTrue(np.all(result <= (1 + abs(epsilon)) * envelope))

    def test_density_rejects_parameters_outside_theory_hypotheses(self):
        with self.assertRaisesRegex(ValueError, "r > 0"):
            density.rho_mod(0.0, 100.0, 1.0, 10.0, 0.1, legacy.PHI)
        for epsilon, base in ((1.0, legacy.PHI), (-1.0, legacy.PHI),
                              (0.1, 1.0)):
            with self.subTest(epsilon=epsilon, base=base), self.assertRaises(ValueError):
                density.rho_mod(1.0, 100.0, 1.0, 10.0, epsilon, base)

    def test_numerical_mass_matches_unmodulated_analytic_mass(self):
        amplitude, core, cutoff = 110.0, 2.3, 14.0
        radii = np.geomspace(1e-4, 1e3, 40)
        numeric = density.mass_mod(radii, amplitude, core, cutoff, 0.0, legacy.PHI)
        analytic = density.mass_cut(radii, amplitude, core, cutoff)
        np.testing.assert_allclose(numeric, analytic, rtol=2e-6, atol=1e-9)
        numeric_total = density.mass_mod_total(
            amplitude, core, cutoff, 0.0, legacy.PHI, tail_log_span=22.0
        )
        analytic_total = density.mass_cut_total(amplitude, core, cutoff)
        self.assertAlmostEqual(numeric_total / analytic_total, 1.0, delta=2e-8)

    def test_numerical_mass_matches_independent_quadrature(self):
        amplitude, core, cutoff, epsilon, base = 100.0, 1.7, 12.0, 0.63, 2.0
        radius = 8.3
        numeric = density.mass_mod(radius, amplitude, core, cutoff, epsilon, base)
        reference = 4 * np.pi * quad(
            lambda s: s**2 * float(density.rho_mod(
                s, amplitude, core, cutoff, epsilon, base
            )),
            0, radius, epsabs=1e-8, epsrel=2e-10, limit=400,
        )[0]
        self.assertAlmostEqual(numeric / reference, 1.0, delta=4e-6)

    def test_finite_total_mass_at_epsilon_zero(self):
        amplitude, core, cutoff = 90.0, 3.0, 20.0
        numerical = density.mass_mod_total(
            amplitude, core, cutoff, 0.0, legacy.PHI, tail_log_span=22
        )
        exact = density.mass_cut_total(amplitude, core, cutoff)
        self.assertAlmostEqual(numerical / exact, 1.0, delta=2e-8)
        self.assertAlmostEqual(
            density.mass_mod_total(amplitude, core, cutoff, 0.0, legacy.PHI,
                                   tail_log_span=22),
            numerical,
        )

    def test_core_velocity_scales_linearly_without_clipping(self):
        amplitude, core, cutoff = 120.0, 2.0, 40.0
        radii = core * np.array([1e-3, 5e-4, 2.5e-4])
        speed = np.sqrt(density.modulated_velocity_squared(
            radii, amplitude, core, cutoff, 0.0, legacy.PHI
        ))
        ratios = speed[1:] / speed[:-1]
        np.testing.assert_allclose(ratios, [0.5, 0.5], rtol=2e-5, atol=0)
        modulated_speed = np.sqrt(density.modulated_velocity_squared(
            radii, amplitude, core, cutoff, 0.4, legacy.PHI
        ))
        self.assertTrue(np.all(np.isfinite(modulated_speed / radii)))
        core_speed_bound = amplitude / (np.sqrt(3) * core) * np.sqrt(1 + 0.4)
        self.assertTrue(np.all(modulated_speed / radii > 0))
        self.assertTrue(np.all(modulated_speed / radii <= core_speed_bound * 1.001))

    def test_fixed_models_and_continuous_base_are_nested(self):
        radius = np.geomspace(0.1, 20, 45)
        expected = density.modulated_velocity_squared(
            radius, 105.0, 1.8, 25.0, 0.2, legacy.PHI
        )
        same = density.modulated_velocity_squared(
            radius, 105.0, 1.8, 25.0, 0.2, legacy.PHI
        )
        np.testing.assert_array_equal(expected, same)
        self.assertFalse(np.allclose(
            density.modulated_velocity_squared(radius, 105, 1.8, 25, .2, np.sqrt(2)),
            expected,
        ))

    def test_synthetic_fallback_is_offline_and_deterministic(self):
        with tempfile.TemporaryDirectory() as temporary:
            missing = Path(temporary) / "no-sparc"
            first, source1 = density.load_curves(missing)
            second, source2 = density.load_curves(missing)
            self.assertEqual((source1, source2), ("synthetic", "synthetic"))
            self.assertEqual([curve.name for curve, _ in first],
                             [curve.name for curve, _ in second])
            self.assertEqual(
                [len(curve.radius) for curve, _ in first],
                [len(curve.radius) for curve, _ in second],
            )
            for (curve_a, baryon_a), (curve_b, baryon_b) in zip(first, second):
                np.testing.assert_array_equal(curve_a.radius, curve_b.radius)
                np.testing.assert_array_equal(curve_a.observed, curve_b.observed)
                np.testing.assert_array_equal(baryon_a, baryon_b)
            masks_a = [density._holdout_mask(curve.radius) for curve, _ in first]
            masks_b = [density._holdout_mask(curve.radius) for curve, _ in second]
            for a, b in zip(masks_a, masks_b):
                np.testing.assert_array_equal(a, b)
            self.assertTrue(all(np.count_nonzero(mask) == 6 for mask in masks_a))
            result_a, _ = density.run_comparison(first, max_nfev=500)
            result_b, _ = density.run_comparison(second, max_nfev=500)
            for model in density.MODEL_NAMES:
                self.assertAlmostEqual(
                    result_a[model]["full_sample"]["chi2"],
                    result_b[model]["full_sample"]["chi2"],
                    places=9,
                )
                self.assertAlmostEqual(
                    result_a[model]["radial_holdout"]["chi2"],
                    result_b[model]["radial_holdout"]["chi2"],
                    places=9,
                )

    def test_galaxy_holdout_and_refitted_influence(self):
        curves = legacy.synthetic_curves("disk")
        clone, baryon = curves[0]
        curves.append((replace(clone, name="UGC06787"), baryon))
        short = replace(clone, name="Four points", radius=clone.radius[:4],
                        observed=clone.observed[:4], error=clone.error[:4],
                        gas=clone.gas[:4], disk=clone.disk[:4], bulge=clone.bulge[:4])
        curves.append((short, baryon[:4]))
        result = density.galaxy_holdout_comparison(curves)
        self.assertEqual(len(result["training_galaxies"]), 3)
        self.assertEqual(len(result["heldout_galaxies"]), 1)
        self.assertFalse(set(result["training_galaxies"]) & set(result["heldout_galaxies"]))
        self.assertEqual(result["radial_holdout_ineligible"], ["Four points"])
        self.assertEqual(result["falsification"]["formal_result"], "inconclusive")
        self.assertEqual(len(result["leave_one_galaxy_out"]["refitted_base_deltas"]), 4)
        for model in density.MODEL_NAMES:
            self.assertEqual(result["scores"][model]["n_points"], 6)
        requested = result["leave_one_galaxy_out"]["requested"]
        self.assertTrue(requested[0]["present"])
        self.assertIn("base_delta", requested[0])
        self.assertTrue(all(not row["present"] for row in requested[1:]))

    def test_warm_started_parallel_leave_one_out_is_deterministic(self):
        curves = legacy.synthetic_curves("disk")
        clone, baryon = curves[0]
        curves.extend(
            (replace(clone, name=f"Parallel copy {index}"), baryon)
            for index in range(2)
        )
        single = density.galaxy_holdout_comparison(
            curves, max_nfev=200, seed=496, workers=1
        )["leave_one_galaxy_out"]
        parallel = density.galaxy_holdout_comparison(
            curves, max_nfev=200, seed=496, workers=2
        )["leave_one_galaxy_out"]
        self.assertEqual(
            [row["galaxy"] for row in single["refitted_base_deltas"]],
            [row["galaxy"] for row in parallel["refitted_base_deltas"]],
        )
        np.testing.assert_allclose(single["full_base"], parallel["full_base"],
                                   rtol=1e-10, atol=1e-12)
        for serial, concurrent in zip(
                single["refitted_base_deltas"], parallel["refitted_base_deltas"]):
            self.assertEqual(serial["rng_seed"], concurrent["rng_seed"])
            np.testing.assert_allclose(
                serial["base_without_galaxy"], concurrent["base_without_galaxy"],
                rtol=1e-10, atol=1e-12,
            )
            np.testing.assert_allclose(
                serial["base_delta"], concurrent["base_delta"],
                rtol=1e-10, atol=1e-12,
            )
            self.assertTrue(serial["warm_start_used"])
            self.assertTrue(concurrent["warm_start_used"])
            self.assertFalse(serial["global_fallback"])
            self.assertFalse(concurrent["global_fallback"])

    def test_four_point_galaxy_stays_in_training_without_holdout(self):
        np.testing.assert_array_equal(density._holdout_mask(np.arange(4)), np.zeros(4, dtype=bool))
        with self.assertRaisesRegex(ValueError, "at least four"):
            density._holdout_mask(np.arange(3))

    def test_training_fit_does_not_use_holdout_velocities_for_bounds(self):
        curve, baryon = legacy.synthetic_curves("disk")[0]
        mask = ~density._holdout_mask(curve.radius)
        changed = curve.observed.copy()
        changed[~mask] = 1000000.0
        modified = replace(curve, observed=changed)
        first = density.fit_models([(curve, baryon)], [mask], "nfw")
        second = density.fit_models([(modified, baryon)], [mask], "nfw")
        np.testing.assert_allclose(first["vector"], second["vector"], rtol=0, atol=0)

    def test_galaxy_holdout_cli_writes_separate_artifacts(self):
        curves = legacy.synthetic_curves("disk")
        clone, baryon = curves[0]
        curves.append((replace(clone, name="Synthetic extra"), baryon))
        with tempfile.TemporaryDirectory() as temporary, \
                patch.object(density, "load_curves", return_value=(curves, "synthetic")):
            prefix = Path(temporary) / "density_v2"
            density.main(["--galaxy-holdout", "--output-prefix", str(prefix)])
            for suffix in ("_summary.json", "_per_galaxy.csv", "_galaxy_holdout.csv"):
                self.assertTrue(prefix.with_name(prefix.name + suffix).is_file())


if __name__ == "__main__":
    unittest.main()
