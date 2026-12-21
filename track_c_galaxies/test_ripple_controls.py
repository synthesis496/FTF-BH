import tempfile
import unittest
from pathlib import Path

import numpy as np

import galaxy_rotation_test as galaxy
import ripple_controls as controls
from sparc_loader import RotationCurve


class RippleControlsTest(unittest.TestCase):
    def test_ripple_period_changes_only_modulation(self):
        radius = np.array([0.6, 1.3, 3.1, 5.2])
        parameters = [100.0, 1.1]
        smooth = galaxy.halo_velocity_squared(radius, "fvs_spiral", parameters)
        for base in (galaxy.PHI, np.sqrt(2), 2.0):
            with self.subTest(base=base):
                result = galaxy.halo_velocity_squared(radius, "fvs_spiral", parameters,
                                                      0.2, base)
                expected = smooth * (1 + 0.2 * np.sin(
                    2 * np.pi * np.log(radius / parameters[1]) / np.log(base)))
                np.testing.assert_allclose(result, expected)
        with self.assertRaises(ValueError):
            galaxy.halo_velocity_squared(radius, "fvs_spiral", parameters, 0.2, 1.0)

    def test_projection_distance_and_gaussian_constraints(self):
        radius = np.array([0.5, 1.0, 2.0, 3.0])
        gas = np.array([-3.0, 5.0, 6.0, 7.0])
        disk = np.array([10.0, 20.0, 25.0, 30.0])
        bulge = np.array([4.0, 3.0, 2.0, 1.0])
        meta = (10.0, 2.0, 60.0, 5.0)
        distance, inclination, disk_ml, bulge_ml = 12.0, 55.0, 0.6, 0.56
        physical_radius = radius * 1.2
        baryon = 1.2 * (gas * np.abs(gas) + disk_ml * disk**2 + bulge_ml * bulge**2)
        halo = galaxy.halo_velocity_squared(physical_radius, "fvs_spiral", [100.0, 2.0])
        observed = np.sin(np.deg2rad(55)) / np.sin(np.deg2rad(60)) * np.sqrt(baryon + halo)
        curve = RotationCurve("example", radius, observed, np.ones(4), gas, disk, bulge)
        parameters = np.array([np.log(100.0), np.log(2.0), distance, inclination,
                               disk_ml, bulge_ml])
        residuals, total, amplitude = controls.objective_residual(parameters, curve, meta, None)
        np.testing.assert_allclose(residuals[:4], 0, atol=1e-12)
        np.testing.assert_allclose(residuals[4:], [1, -1, 1, -1], atol=1e-12)
        np.testing.assert_allclose(total, baryon + halo)
        self.assertAlmostEqual(amplitude, 100.0)

    def test_negative_baryons_use_physical_amplitude_floor(self):
        radius = np.array([0.1, 0.3, 0.7, 1.0])
        curve = RotationCurve("example", radius, np.full(4, 20.), np.ones(4),
                              np.array([-50., 0., 0., 0.]), np.zeros(4), np.zeros(4))
        meta = (10.0, 1.0, 60.0, 5.0)
        parameters = np.array([np.log(1.0), np.log(2.0), 10.0, 60.0, 0.5, 0.7])
        _, total, amplitude = controls.objective_residual(parameters, curve, meta, None)
        self.assertGreater(amplitude, 1.0)
        self.assertTrue(np.all(total > 0))

    def test_metadata_validation(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            table = root / "table.mrt"
            table.write_text("Title: SPARC\nExample 8 5.27 0.24 2 70.0 3.0 1.0\n")
            metadata = controls.load_metadata(table)
            self.assertEqual(metadata["Example"], (5.27, 0.24, 70.0, 3.0))
            path = root / "Example_rotmod.dat"
            path.write_text("# Distance = 5.27 Mpc\n1 20 1 0 0 0\n")
            curve = RotationCurve("Example", *(np.ones(4) for _ in range(6)))
            controls.validate_distances([curve], metadata, root)
            path.write_text("# Distance = 8.00 Mpc\n")
            with self.assertRaisesRegex(ValueError, "inconsistent nominal distance"):
                controls.validate_distances([curve], metadata, root)
            with self.assertRaisesRegex(ValueError, "missing SPARC metadata"):
                controls.validate_distances([curve], {}, root)
            table.write_text("Example 8 5.27 0.24 2 70.0 3.0\n" * 2)
            with self.assertRaisesRegex(ValueError, "duplicate metadata"):
                controls.load_metadata(table)

    def test_ripple_fit_retains_nested_smooth_candidate(self):
        radius = np.geomspace(0.5, 6, 8)
        halo = galaxy.halo_velocity_squared(radius, "fvs_spiral", [80.0, 2.0])
        curve = RotationCurve("example", radius, np.sqrt(halo + 100), np.full(8, 2.0),
                              np.full(8, 10.0), np.zeros(8), np.zeros(8))
        meta = (10.0, 1.0, 60.0, 5.0)
        smooth = controls.fit_control(curve, meta, None, maxiter=2, popsize=3)
        for base in (galaxy.PHI, np.sqrt(2), 2.0):
            ripple = controls.fit_control(curve, meta, base, smooth, maxiter=2, popsize=3)
            self.assertLessEqual(ripple["score"], smooth["score"] + 1e-10)
            self.assertGreaterEqual(ripple["chi2_velocity"], 0)
            self.assertAlmostEqual(ripple["score"],
                                   ripple["chi2_velocity"] + ripple["prior_penalty"])


if __name__ == "__main__":
    unittest.main()
