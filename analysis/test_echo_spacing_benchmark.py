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
        stress = first["stress_tests"]
        self.assertEqual(len(stress["false_alarm"]), 8)
        self.assertEqual(len(stress["power"]), 80)
        self.assertEqual({row["remnant_spin"] for row in stress["false_alarm"]}, {0.0, 0.67})
        self.assertEqual(stress["config"]["gamma"], 0.85)
        self.assertTrue(stress["spin_scenarios"][0]["ruler"][
            "coherent_first_two_fibonacci_pulses"
        ])
        for row in stress["false_alarm"]:
            for stage in (
                "pre_vetting", "after_time_slide_vetting",
                "after_time_and_coherence_vetting",
            ):
                self.assertEqual(
                    row[stage]["rate"],
                    row[stage]["false_alarms"] / row[stage]["trials"],
                )
        self.assertTrue(all(
            0 <= row["power_after_vetting"] <= 1 for row in stress["power"]
        ))
        odd = benchmark.benchmark(trials=1, slides=101)
        self.assertGreater(odd["background"]["minimum_absolute_offset_seconds"], .010)

    def test_waveform_veto_rejects_near_coincident_glitches(self):
        rng = np.random.default_rng(20261225)
        glitch_coefficients = benchmark._pulse_coefficients(
            rng, "near_coincident_glitch", 200, 10
        )
        glitch = benchmark.waveform_consistency(
            glitch_coefficients, np.zeros(200, dtype=int), .85
        )
        self.assertEqual(int(glitch["passes"].sum()), 0)

    def test_coherent_fibonacci_echoes_pass_phase_and_waveform_veto(self):
        rng = np.random.default_rng(496)
        trials, terms, gamma = 256, 10, .85
        coefficients = (
            rng.standard_normal((trials, 2, 2, terms))
            + 1j * rng.standard_normal((trials, 2, 2, terms))
        ) / np.sqrt(2)
        weights = benchmark._pulse_template_weights(gamma, terms, 0)
        coefficients += 8 * weights[None, None, None, :]
        result = benchmark.waveform_consistency(
            coefficients, np.zeros(trials, dtype=int), gamma
        )
        self.assertGreater(np.mean(result["passes"]), .99)
        self.assertLess(float(np.median(
            result["cross_detector_phase_residual_radians"]
        )), .1)
        self.assertAlmostEqual(weights[0], gamma + gamma**2)
        self.assertAlmostEqual(weights[1], gamma**3)

    def test_v3_benchmark_is_reproducible_and_reports_v2_comparison(self):
        first = benchmark.benchmark_v3(trials=20, slides=100)
        second = benchmark.benchmark_v3(trials=20, slides=100)
        self.assertEqual(first, second)
        stress = first["stress_tests"]
        self.assertEqual(len(stress["false_alarm"]), 8)
        self.assertEqual(len(stress["power"]), 80)
        self.assertEqual(
            stress["config"]["waveform_consistency"][
                "reduced_complex_chi2_null_tail_probability"
            ],
            0.01,
        )
        for row in stress["false_alarm"]:
            self.assertLessEqual(
                row["after_waveform_phase_chi2_v3"]["false_alarms"],
                row["after_time_and_scalar_coherence_v2"]["false_alarms"],
            )
        for row in stress["power"]:
            self.assertIn("power_after_v2_vetting", row)
            self.assertIn("power_after_v3_vetting", row)
            self.assertIn("mean_logL_fibonacci_minus_linear", row)


if __name__ == "__main__":
    unittest.main()
