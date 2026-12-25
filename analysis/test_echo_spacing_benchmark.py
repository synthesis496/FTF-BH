import unittest

import numpy as np
from scipy.integrate import trapezoid

import echo_spacing_benchmark as benchmark


class EchoSpacingBenchmarkTests(unittest.TestCase):
    def test_arrivals_and_fourier(self):
        np.testing.assert_array_equal(benchmark.arrivals(6, "fibonacci"), [1, 1, 2, 3, 5, 8])
        np.testing.assert_array_equal(benchmark.arrivals(6, "linear"), [1, 2, 3, 4, 5, 6])
        t = np.linspace(-4, 14, 200001)
        omega = 1.7
        signal = benchmark.envelope(t, 1, .4, .7, 6, "fibonacci")
        integral = trapezoid(signal * np.exp(-1j * omega * t), t)
        np.testing.assert_allclose(integral, benchmark.fourier(omega, 1, .4, .7, 6, "fibonacci"), atol=1e-10)

    def test_truncation_bounds(self):
        t = np.linspace(-1, 20, 1000)
        n = 6
        short = benchmark.envelope(t, 1, .4, .7, n, "fibonacci")
        long = benchmark.envelope(t, 1, .4, .7, 20, "fibonacci")
        bounds = benchmark.truncation_bounds(.4, .7, n)
        self.assertLessEqual(np.max(np.abs(long - short)), bounds["time_supremum"])
        omega = np.linspace(-10, 10, 101)
        difference = (benchmark.fourier(omega, 1, .4, .7, 20, "fibonacci")
                      - benchmark.fourier(omega, 1, .4, .7, n, "fibonacci"))
        self.assertLessEqual(np.max(np.abs(difference)), bounds["fourier_supremum"])

    def test_offline_results_reproducible(self):
        first = benchmark.benchmark(trials=10, slides=100)
        second = benchmark.benchmark(trials=10, slides=100)
        self.assertEqual(first, second)
        self.assertGreater(first["background"]["minimum_absolute_offset_seconds"], .010)
        self.assertEqual(len(first["power"]), 10)
        self.assertTrue(all(0 <= row["power"] <= 1 for row in first["power"]))
        odd = benchmark.benchmark(trials=1, slides=101)
        self.assertGreater(odd["background"]["minimum_absolute_offset_seconds"], .010)


if __name__ == "__main__":
    unittest.main()
