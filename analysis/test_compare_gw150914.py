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
    def test_processing_keeps_post_merger_samples_and_normalizes(self):
        rng = np.random.default_rng(42)
        strain = TimeSeries(
            rng.normal(size=32 * 4096), t0=1126259446, sample_rate=4096
        )
        times, data, template = comparison.prepare_comparison(strain)

        self.assertEqual(len(times), len(data))
        self.assertEqual(len(times), len(template))
        self.assertGreaterEqual(times[0], 0)
        self.assertLess(times[-1], comparison.RINGDOWN_DURATION)
        self.assertAlmostEqual(np.max(np.abs(data)), 1.0)
        self.assertAlmostEqual(np.max(template), 1.0)
        self.assertTrue(np.all(np.isfinite(data)))
        self.assertTrue(np.all(np.isfinite(template)))
        expected = np.array([
            comparison.compute_t_fib_smooth(
                t, comparison.TAU_0, comparison.SIGMA, comparison.N_MAX
            )
            for t in times
        ])
        np.testing.assert_allclose(template, expected / expected.max())

    def test_main_fetches_requested_data_and_reports_correlation(self):
        times = np.array([0.0, 0.01, 0.02, 0.03])
        strain = np.array([0.1, 0.5, -0.5, -1.0])
        template = np.array([0.2, 1.0, 0.1, 0.3])
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "comparison.png"
            stdout = io.StringIO()
            with patch.object(comparison.TimeSeries, "fetch_open_data", return_value="strain") as fetch, \
                    patch.object(comparison, "prepare_comparison", return_value=(times, strain, template)), \
                    patch.object(comparison, "OUTPUT_PATH", output), \
                    contextlib.redirect_stdout(stdout):
                comparison.main()
            fetch.assert_called_once_with("H1", 1126259446, 1126259478)
            self.assertTrue(output.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            self.assertIn("{:.6f}".format(pearsonr(strain, template)[0]), stdout.getvalue())


if __name__ == "__main__":
    unittest.main()
