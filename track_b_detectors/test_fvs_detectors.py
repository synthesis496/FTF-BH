import unittest

import numpy as np

import fvs_detector_predictions as detector


class DetectorPredictionsTest(unittest.TestCase):
    def test_energy_benchmarks(self):
        for mass, expected in ((40, 75.8101377097), (74, 140.2487547630),
                               (131, 248.2782009994)):
            with self.subTest(mass=mass):
                self.assertAlmostEqual(detector.recoil_energy(mass), expected, places=8)
        with self.assertRaises(ValueError):
            detector.recoil_energy(0)

    def test_gaussian_peak_positions(self):
        for mass in detector.TARGETS.values():
            center = detector.recoil_energy(mass)
            grid = np.linspace(center - 10, center + 10, 2001)
            peak = detector.gaussian_peak(grid, center, 5)
            self.assertAlmostEqual(grid[np.argmax(peak)], center, places=10)
        with self.assertRaises(ValueError):
            detector.gaussian_peak(np.array([1.0]), 1.0, 0)

    def test_periods_unresolved_in_30_days_but_separable_long_term(self):
        self.assertLess(detector.F_SIDEREAL - detector.F_SOLAR, 1 / 30)
        frequencies = np.linspace(0.99, 1.013, 3000)
        t, rates = detector.synthetic_rates(30)
        short_peaks = detector.resolved_peak_frequencies(
            frequencies, detector.joint_periodogram(t, rates, frequencies)
        )
        self.assertEqual(len(short_peaks), 1)
        t, rates = detector.synthetic_rates(3 * 365.25)
        power = detector.joint_periodogram(t, rates, frequencies)
        peaks = detector.resolved_peak_frequencies(frequencies, power)
        for expected in (detector.F_SOLAR, detector.F_SIDEREAL):
            self.assertLess(np.min(np.abs(peaks - expected)), 0.0002)


if __name__ == "__main__":
    unittest.main()
