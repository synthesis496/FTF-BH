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
    def test_processing_gates_and_selects_equal_nonoverlapping_background(self):
        rng = np.random.default_rng(42)
        strain = TimeSeries(
            rng.normal(size=32 * 4096), t0=1126259446, sample_rate=4096
        )
        filtered = strain.whiten(fftlength=4, overlap=2).bandpass(35, 350)
        with patch.object(comparison.TimeSeries, "whiten", return_value=filtered) as whiten, \
                patch.object(comparison.TimeSeries, "bandpass", return_value=filtered) as bandpass:
            times, data, background, templates, dt = comparison.prepare_comparison(strain)
        whiten.assert_called_once_with(fftlength=4, overlap=2)
        bandpass.assert_called_once_with(35, 350)

        self.assertEqual(len(times), len(data))
        self.assertEqual(background.shape, (50, len(data)))
        self.assertGreaterEqual(times[0], 0.015)
        self.assertLess(times[-1], 0.115)
        self.assertEqual(dt, 1 / 4096)
        relative = float(filtered.t0.value) - comparison.MERGER_GPS + np.arange(len(filtered)) * dt
        on_index = np.searchsorted(relative, 0.015)
        np.testing.assert_array_equal(data, filtered.value[on_index:on_index + len(data)])
        starts = np.searchsorted(relative, -12 + np.arange(50) * 0.2)
        self.assertTrue(np.all(np.diff(starts) >= len(data)))
        self.assertGreaterEqual(relative[starts[0]], -12)
        self.assertLess(relative[starts[-1] + len(data) - 1], -2)
        for window, index in zip(background, starts):
            np.testing.assert_array_equal(window, filtered.value[index:index + len(data)])
        self.assertEqual(set(templates), {"fibonacci", "periodic"})
        for spacing, template in templates.items():
            expected = np.array([
                comparison.compute_echo_waveform(
                    t, comparison.TAU_0, comparison.SIGMA, comparison.F_QNM,
                    comparison.GAMMA, comparison.N_MAX, spacing
                )
                for t in times
            ])
            np.testing.assert_array_equal(template, expected)

    def test_processing_rejects_insufficient_time_coverage(self):
        strain = TimeSeries(np.random.default_rng(1).normal(size=4 * 4096),
                            t0=1126259460, sample_rate=4096)
        with patch.object(comparison.TimeSeries, "whiten", return_value=strain), \
                patch.object(comparison.TimeSeries, "bandpass", return_value=strain), \
                self.assertRaisesRegex(ValueError, "cover"):
            comparison.prepare_comparison(strain)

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

    def test_background_uses_same_lag_scan_and_conservative_p_value(self):
        template = np.array([0., 1., -1., 0., 0., 0., 0.])
        data = np.array([0., 0., 0., 1., -1., 0., 0.])
        background = np.array([data, -data, [1., 0., 0., 0., 0., 0., 0.]])
        result = comparison.compare_to_background(data, background, template, 0.01)
        expected = np.array([
            np.max(np.abs(comparison.normalized_cross_correlation(w, template, 0.01)[1]))
            for w in background
        ])
        np.testing.assert_allclose(result["background_peaks"], expected)
        self.assertAlmostEqual(result["background_mean"], np.mean(expected))
        self.assertAlmostEqual(result["background_std"], np.std(expected, ddof=1))
        self.assertAlmostEqual(result["threshold"], np.percentile(expected, 95))
        self.assertAlmostEqual(result["p_value"], 3 / 4)
        self.assertAlmostEqual(result["peak_lag"], 0.02)

    def test_empirical_p_value_with_fifty_windows_and_ties(self):
        rng = np.random.default_rng(42)
        template = rng.normal(size=64)
        background = rng.normal(size=(50, 64))
        result = comparison.compare_to_background(template, background, template, 0.01)
        self.assertAlmostEqual(result["p_value"], 1 / 51)
        background[0] = template
        result = comparison.compare_to_background(template, background, template, 0.01)
        self.assertAlmostEqual(result["p_value"], 2 / 51)

    def test_main_reports_both_models_and_saves_plot(self):
        times = np.array([0.015, 0.025, 0.035, 0.045])
        strain = np.array([0.1, 0.5, -0.5, -1.0])
        background = np.array([[0.1, 0.5, -0.5, -1.0], [1., -0.5, 0.5, 0.1]] * 25)
        templates = {"fibonacci": np.array([0.2, 1.0, 0.1, 0.3]),
                     "periodic": np.array([0.1, 0.5, -0.4, 0.2])}
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "comparison.png"
            stdout = io.StringIO()
            with patch.object(comparison.TimeSeries, "fetch_open_data", return_value="strain") as fetch, \
                    patch.object(comparison, "prepare_comparison",
                                 return_value=(times, strain, background, templates, 0.01)), \
                    patch.object(comparison, "OUTPUT_PATH", output), \
                    contextlib.redirect_stdout(stdout):
                comparison.main()
            fetch.assert_called_once_with("H1", 1126259446, 1126259478)
            self.assertTrue(output.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            for name, template in templates.items():
                self.assertIn(name.capitalize(), stdout.getvalue())
                self.assertIn("{:.6f}".format(pearsonr(strain, template).statistic), stdout.getvalue())
            self.assertIn("empirical p", stdout.getvalue())
            self.assertIn("background mean", stdout.getvalue())


if __name__ == "__main__":
    unittest.main()
