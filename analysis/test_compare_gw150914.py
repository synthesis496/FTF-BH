import contextlib
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from gwpy.timeseries import TimeSeries
from scipy.stats import pearsonr

import compare_gw150914 as comparison


class ComparisonTests(unittest.TestCase):
    def test_processing_keeps_post_merger_samples_and_builds_both_templates(self):
        rng = np.random.default_rng(42)
        strain = TimeSeries(
            rng.normal(size=32 * 4096), t0=1126259446, sample_rate=4096
        )
        times, data, templates = comparison.prepare_comparison(strain)

        self.assertEqual(len(times), len(data))
        self.assertGreaterEqual(times[0], 0)
        self.assertLess(times[-1], comparison.RINGDOWN_DURATION)
        self.assertTrue(np.all(np.isfinite(data)))
        self.assertEqual(set(templates), {"fibonacci", "periodic"})
        for spacing, template in templates.items():
            expected = np.array([
                comparison.compute_echo_waveform(
                    t, comparison.TAU_0, comparison.SIGMA, comparison.F_QNM,
                    comparison.GAMMA, comparison.N_MAX, spacing
                )
                for t in times
            ])
            np.testing.assert_allclose(template, expected)
        self.assertFalse(np.allclose(templates["fibonacci"], templates["periodic"]))

    def test_correlation_has_pearson_zero_lag_and_correct_delay(self):
        template = np.array([0., 1., -1., 0., 0., 0., 0.])
        data = np.array([0., 0., 0., 1., -1., 0., 0.])
        lags, correlation = comparison.normalized_cross_correlation(data, template, 0.01)
        self.assertAlmostEqual(correlation[len(data) - 1], pearsonr(data, template).statistic)
        self.assertAlmostEqual(lags[np.argmax(np.abs(correlation))], 0.02)
        self.assertAlmostEqual(np.max(np.abs(correlation)), 1.0)
        self.assertTrue(np.all(np.abs(correlation) <= 1 + 1e-12))

    def test_correlation_rejects_invalid_inputs(self):
        for data, template, dt in (([1, 1], [1, 2], 1),
                                   ([1, 2], [1, 1], 1),
                                   ([1, np.nan], [1, 2], 1),
                                   ([1, 2], [1, 2, 3], 1),
                                   ([1, 2], [1, 2], 0)):
            with self.subTest(data=data, template=template, dt=dt), self.assertRaises(ValueError):
                comparison.normalized_cross_correlation(data, template, dt)

    def test_main_reports_both_models_and_saves_plot(self):
        times = np.array([0.0, 0.01, 0.02, 0.03])
        strain = np.array([0.1, 0.5, -0.5, -1.0])
        templates = {"fibonacci": np.array([0.2, 1.0, 0.1, 0.3]),
                     "periodic": np.array([0.1, 0.5, -0.4, 0.2])}
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "comparison.png"
            stdout = io.StringIO()
            with patch.object(comparison.TimeSeries, "fetch_open_data", return_value="strain") as fetch, \
                    patch.object(comparison, "prepare_comparison", return_value=(times, strain, templates)), \
                    patch.object(comparison, "OUTPUT_PATH", output), \
                    contextlib.redirect_stdout(stdout):
                comparison.main()
            fetch.assert_called_once_with("H1", 1126259446, 1126259478)
            self.assertTrue(output.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            for name, template in templates.items():
                self.assertIn(name.capitalize(), stdout.getvalue())
                self.assertIn("{:.6f}".format(pearsonr(strain, template).statistic), stdout.getvalue())
            self.assertIn("peak |correlation|", stdout.getvalue())


if __name__ == "__main__":
    unittest.main()
