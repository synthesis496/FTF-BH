import csv
import tempfile
import unittest
from pathlib import Path
import numpy as np

import injection_test as injection
import fibonacci_time_warp as warp


class InjectionTests(unittest.TestCase):
    def test_waveform_has_causal_ringdown_and_optional_echo(self):
        times = np.array([-0.01, 0.0, 0.04, 0.08])
        null = injection.injection_waveform(times, False)
        echo = injection.injection_waveform(times, True)
        self.assertEqual(null[0], 0)
        self.assertEqual(echo[0], 0)
        self.assertAlmostEqual(null[1], injection.RINGDOWN_AMPLITUDE)
        self.assertGreater(np.max(np.abs(echo - null)), 0.001)

    def test_real_pipeline_is_reproducible_and_returns_empirical_statistics(self):
        first = injection.run_suite(1, seed=7)
        second = injection.run_suite(1, seed=7)
        np.testing.assert_array_equal(first[0], second[0])
        self.assertEqual(first[1], np.argmin(np.abs(first[0] - 1)))
        for condition in ("null", "echo"):
            result = first[2][condition][0]
            self.assertEqual(result["p"], second[2][condition][0]["p"])
            np.testing.assert_array_equal(result["spectrum"],
                                          second[2][condition][0]["spectrum"])
            self.assertGreaterEqual(result["p"], 1 / (warp.BACKGROUND_COUNT + 1))
            self.assertLessEqual(result["p"], 1)
            self.assertGreaterEqual(result["broadband_bins"], 6)

    def test_broadband_uses_inverse_psd_and_template_phasing(self):
        rng = np.random.default_rng(108)
        size = 1000
        times = np.arange(size) * warp.DU
        tones = np.array([np.cos(2 * np.pi * k * times) for k in (1, 2, 3)])
        on_h1 = tones.sum(axis=0)
        # A different delay supports each harmonic; the score must not pick all three.
        on_l1 = -tones
        background_h1 = rng.normal(size=(30, size))
        background_l1 = rng.normal(size=(3, 30, size))
        frequencies, _, result = injection.coherent_harmonic_comparison(
            on_h1, on_l1, background_h1, background_l1, on_h1, psd_windows=10)
        indices = np.flatnonzero((frequencies >= 0.2) & (frequencies <= 1.5))
        _, psd_h1 = warp.power_spectrum(background_h1[:10])
        _, psd_l1 = warp.power_spectrum(background_l1[1, :10])
        _, template_power = warp.power_spectrum(on_h1)
        psd_product = psd_h1.mean(axis=0) * psd_l1.mean(axis=0)
        expected_weights = template_power[indices] / psd_product[indices]
        expected_weights /= expected_weights.sum()
        np.testing.assert_allclose(result["integration_weights"], expected_weights)
        scores = []
        for delayed in on_l1:
            _, cross = warp._negative_cross_spectrum(on_h1, delayed)
            scores.append(cross[indices] @ expected_weights)
        self.assertAlmostEqual(result["on_score"], max(scores))
        self.assertEqual(result["p"], (1 + np.count_nonzero(
            result["null_scores"] >= result["on_score"])) / (result["background_count"] + 1))
        self.assertLessEqual(result["background_count"], 20)
        with self.assertRaises(ValueError):
            injection.coherent_harmonic_comparison(
                on_h1, on_l1, background_h1, background_l1, on_h1, psd_windows=29)

    def test_summary_and_figure_report_empirical_rates(self):
        frequencies = np.array([0., 1., 2.])
        output = {
            "null": [{"z": 0.0, "p": 0.5, "spectrum": np.zeros(3), "background_count": 500,
                      "broadband_bins": 2}],
            "echo": [{"z": 3.0, "p": 0.01, "spectrum": np.ones(3), "background_count": 499,
                      "broadband_bins": 2}],
        }
        with tempfile.TemporaryDirectory() as directory:
            figure = Path(directory) / "injection.png"
            summary = Path(directory) / "summary.csv"
            rows = injection.save_results(frequencies, 1, output, figure, summary, seed=7)
            self.assertEqual([row["p_le_0_05_count"] for row in rows], [0, 1])
            self.assertTrue(figure.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            with summary.open(newline="") as stream:
                written = list(csv.DictReader(stream))
            self.assertEqual([row["seed"] for row in written], ["7", "7"])
            self.assertEqual([row["min_background_count"] for row in written], ["500", "499"])
            self.assertEqual([row["k_u_band_low"] for row in written], ["0.2", "0.2"])
            self.assertEqual([row["k_u_band_high"] for row in written], ["1.5", "1.5"])


if __name__ == "__main__":
    unittest.main()
