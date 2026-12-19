import unittest

import numpy as np

import galaxy_rotation_test as galaxy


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


if __name__ == "__main__":
    unittest.main()
