import unittest
from unittest.mock import patch

import numpy as np

import galaxy_rotation_test as galaxy
import primary_base_comparison as comparison
from sparc_loader import RotationCurve


class PrimaryBaseComparisonTests(unittest.TestCase):
    def test_phi_profile_matches_existing_smooth_spiral(self):
        radius = np.array([1e-8, .01, 1., 10., 100.])
        expected = galaxy.halo_velocity_squared(radius, "fvs_spiral", [100., 2.])
        np.testing.assert_allclose(
            comparison.spiral_squared(radius, 100., 2., galaxy.PHI), expected,
            rtol=1e-12, atol=1e-20,
        )

    def test_primary_base_changes_the_unmodulated_halo(self):
        radius = np.array([.5, 1., 5., 10.])
        phi = comparison.spiral_squared(radius, 100., 2., galaxy.PHI)
        for base in (np.sqrt(2.), 2.):
            theta = np.log1p(radius / 2.) / np.log(base)
            actual = comparison.spiral_squared(radius, 100., 2., base)
            np.testing.assert_allclose(actual, 100.**2 * (1 - np.sin(theta) / theta))
            self.assertFalse(np.allclose(actual, phi))

    def test_synthetic_fit_uses_requested_base_and_fixed_baryons(self):
        radius = np.geomspace(.1, 10., 25)
        gas = np.full_like(radius, 4.)
        disk = np.full_like(radius, 5.)
        bulge = np.zeros_like(radius)
        baryon = gas**2 + galaxy.DISK_MASS_TO_LIGHT * disk**2
        observed = np.sqrt(baryon + comparison.spiral_squared(radius, 80., 2., np.sqrt(2)))
        curve = RotationCurve("synthetic", radius, observed, np.ones_like(radius),
                              gas, disk, bulge)
        fit = comparison.fit_curve(curve, np.sqrt(2))
        self.assertAlmostEqual(fit["amplitude_km_s"], 80., places=4)
        self.assertAlmostEqual(fit["core_kpc"], 2., places=4)
        self.assertLess(fit["chi2"], 1e-12)
        self.assertEqual(fit["local_failures"], 0)
        self.assertEqual(fit["parameters_at_bound"], "")

    def test_summary_pairs_by_name_and_reports_loo_and_ties(self):
        values = {
            "phi": [1., 5., 2.],
            "sqrt2": [3., 2., 2.],
            "two": [1., 5., 2.],
        }
        names = ["UGC06787", "UGC09133", "other"]
        rows = [
            {"galaxy": name, "base": label, "chi2": chi2,
             "global_converged": name != "other",
             "global_failures": int(name == "other"), "local_failures": 0,
             "parameters_at_bound": "core" if name == "UGC09133" else ""}
            for label, scores in values.items()
            for name, chi2 in zip(names, scores)
        ]
        result = comparison.summarize(list(reversed(rows)))
        self.assertEqual(result["by_base"]["phi"]["total_chi2"], 8.)
        self.assertEqual(result["by_base"]["phi"]["median_chi2"], 2.)
        self.assertEqual(result["by_base"]["phi"]["selected_global_tolerance_failures"], 1)
        self.assertEqual(result["by_base"]["phi"]["fits_at_bound"], 1)
        pair = result["paired"]["sqrt2"]
        self.assertEqual((pair["phi_wins"], pair["control_wins"], pair["ties"]), (1, 1, 1))
        self.assertEqual(pair["phi_minus_control_total"], 1.)
        self.assertEqual(pair["top_influential"][0]["galaxy"], "UGC09133")
        self.assertEqual(pair["top_influential"][0]["leave_one_out_delta"], -2.)
        self.assertEqual(len(pair["requested_galaxies"]), 2)
        self.assertEqual(result["paired"]["two"]["wilcoxon_p_two_sided"], 1.)
        with self.assertRaisesRegex(ValueError, "duplicate"):
            comparison.summarize(rows + [rows[0]])
        with self.assertRaisesRegex(ValueError, "same nonempty galaxy"):
            comparison.summarize(rows[:-1])

    def test_summary_treats_roundoff_scale_differences_as_ties(self):
        rows = [
            {"galaxy": "same", "base": label, "chi2": 10. + delta,
             "global_converged": True, "global_failures": 0, "local_failures": 0,
             "parameters_at_bound": ""}
            for label, delta in (("phi", 0), ("sqrt2", 1e-10), ("two", -1e-10))
        ]
        result = comparison.summarize(rows)
        for pair in result["paired"].values():
            self.assertEqual((pair["phi_wins"], pair["control_wins"], pair["ties"]), (0, 0, 1))
            self.assertEqual(pair["wilcoxon_p_two_sided"], 1.)

    def test_failed_local_fit_is_not_reported_as_success(self):
        r = np.linspace(.1, 1., 5)
        curve = RotationCurve("bad", r, r, np.ones(5), r, r, r)
        with patch.object(comparison, "least_squares") as local:
            local.return_value.x = np.log([1., 1.])
            local.return_value.success = False
            local.return_value.message = "iteration limit"
            with self.assertRaisesRegex(RuntimeError, "no physical locally converged fit"):
                comparison.fit_curve(curve, galaxy.PHI)


if __name__ == "__main__":
    unittest.main()
