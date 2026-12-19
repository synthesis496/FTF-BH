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

    def test_summary_and_figure_report_empirical_rates(self):
        frequencies = np.array([0., 1., 2.])
        output = {
            "null": [{"z": 0.0, "p": 0.5, "spectrum": np.zeros(3), "background_count": 500}],
            "echo": [{"z": 3.0, "p": 0.01, "spectrum": np.ones(3), "background_count": 499}],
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


if __name__ == "__main__":
    unittest.main()
