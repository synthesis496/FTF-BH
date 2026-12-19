import unittest

import numpy as np

import galaxy_rotation_test as galaxy


class GalaxyRotationTest(unittest.TestCase):
    def test_geometric_factors(self):
        self.assertAlmostEqual(galaxy.ETA_GEOM, 0.5283193775, places=9)
        self.assertAlmostEqual(np.sqrt(galaxy.ETA_GEOM), 0.7268558162, places=9)

    def test_fvs_ratio_and_finite_mass_asymptote(self):
        radii = np.array([1.0, 10.0, 100.0, 400.0])
        _, newton, fvs, _ = galaxy.rotation_curves(radii, galaxy.GALAXIES[0])
        np.testing.assert_allclose(fvs / newton, np.sqrt(galaxy.ETA_GEOM))
        self.assertAlmostEqual(fvs[-1] / fvs[-2], 0.5, places=8)

    def test_mass_normalization(self):
        self.assertAlmostEqual(galaxy.nfw_enclosed_mass(85.0, 8e11, 85.0, 4), 8e11)
        self.assertAlmostEqual(galaxy.enclosed_disk_mass(1000, 4e10, 2), 4e10)
        with self.assertRaises(ValueError):
            galaxy.circular_velocity(0, 1)


if __name__ == "__main__":
    unittest.main()
