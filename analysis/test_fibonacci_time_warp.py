import contextlib
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from gwpy.timeseries import TimeSeries

import fibonacci_time_warp as warp


class FibonacciTimeWarpTests(unittest.TestCase):
    def test_warp_grid_and_background_windows_use_same_interpolation(self):
        sample_rate = 4096
        values = np.arange(32 * sample_rate, dtype=float)
        strain = TimeSeries(values, t0=1126259446, sample_rate=sample_rate)
        u, times, on_source, background = warp.warp_windows(strain)

        self.assertTrue(np.allclose(np.diff(u), 0.02))
        np.testing.assert_allclose(times, warp.inverse_exact_fibonacci_coordinate(u))
        self.assertAlmostEqual(times[0], 0.015)
        self.assertLessEqual(times[-1], 0.150)
        self.assertLess(0.150 - times[-1], 0.002)
        self.assertEqual(background.shape, (50, len(u)))
        self.assertEqual(on_source[0], 0)
        np.testing.assert_array_equal(background[:, 0], np.zeros(50))
        self.assertTrue(np.all(np.isfinite(on_source)))
        self.assertTrue(np.all(np.isfinite(background)))
        starts = warp.BACKGROUND_START + np.arange(50) * 0.2
        self.assertGreaterEqual(np.min(np.diff(starts)), warp.TIME_END - warp.TIME_START)
        self.assertLessEqual(starts[-1] + warp.TIME_END, warp.BACKGROUND_END)

    def test_tapered_segments_are_upsampled_fourfold(self):
        sample_rate = 4096
        strain = TimeSeries(np.random.default_rng(42).normal(size=32 * sample_rate),
                            t0=1126259446, sample_rate=sample_rate)
        original_resample = warp.resample
        output_sizes = []

        def capture_resample(values, num):
            output_sizes.append(num)
            return original_resample(values, num)

        with patch.object(warp, "resample", side_effect=capture_resample):
            _, _, on_source, background = warp.warp_windows(strain)
        self.assertEqual(len(output_sizes), warp.BACKGROUND_COUNT + 1)
        self.assertTrue(all(size % warp.UPSAMPLE_FACTOR == 0 for size in output_sizes))
        self.assertTrue(all(size == output_sizes[0] for size in output_sizes))
        self.assertEqual(len(on_source), background.shape[1])

    def test_window_rejects_missing_or_nonfinite_data(self):
        for strain in (TimeSeries(np.zeros(500), t0=warp.MERGER_GPS, sample_rate=4096),
                       TimeSeries([0, np.nan, 0, 0], t0=1126259446, sample_rate=4096)):
            with self.subTest(strain=strain), self.assertRaises(ValueError):
                warp.warp_windows(strain)

    def test_fibonacci_markers_use_actual_sequence(self):
        self.assertEqual(warp.fibonacci_sequence_until(13), [1, 1, 2, 3, 5, 8, 13])
        arrivals, coordinates = warp.distinct_fibonacci_knots(13)
        np.testing.assert_array_equal(arrivals, [1, 2, 3, 5, 8, 13])
        np.testing.assert_array_equal(coordinates, [1, 2, 3, 4, 5, 6])
        physical_times = arrivals * warp.TAU_0
        np.testing.assert_allclose(warp.exact_fibonacci_coordinate(physical_times), coordinates)
        np.testing.assert_allclose(warp.inverse_exact_fibonacci_coordinate(coordinates),
                                   physical_times)
        self.assertAlmostEqual(
            warp.exact_fibonacci_coordinate([warp.TAU_0])[0], 1
        )
        markers = list(warp.fibonacci_markers(0, 100))
        self.assertEqual([n for n, _, _ in markers], [10, 11, 12, 13, 14])
        self.assertEqual([arrival for _, arrival, _ in markers], [55, 89, 144, 233, 377])
        self.assertEqual([coordinate for _, _, coordinate in markers], [9, 10, 11, 12, 13])

    def test_synthetic_periodic_signal_and_empirical_p(self):
        u = np.arange(400) * warp.DU
        tone = np.cos(2 * np.pi * u)
        background = np.zeros((50, len(u)))
        frequencies, power, mean, threshold, index, p = warp.spectrum_comparison(tone, background)
        self.assertEqual(frequencies[index], 1)
        self.assertEqual(np.argmax(power), index)
        self.assertEqual(mean[index], 0)
        self.assertEqual(threshold[index], 0)
        self.assertAlmostEqual(p, 1 / 51)
        background[0] = tone
        *_, p = warp.spectrum_comparison(tone, background)
        self.assertAlmostEqual(p, 2 / 51)
        with self.assertRaises(ValueError):
            warp.spectrum_comparison(tone, background[:49])

    def test_load_prefers_local_file_and_falls_back_to_gwosc(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / warp.CACHE_NAME
            path.touch()
            with patch.object(warp.Path, "cwd", return_value=Path(directory)), \
                    patch.object(warp.TimeSeries, "read", return_value="local") as read, \
                    patch.object(warp.TimeSeries, "fetch_open_data") as fetch:
                self.assertEqual(warp.load_strain(), "local")
                read.assert_called_once_with(str(path), format="hdf5.gwosc")
                fetch.assert_not_called()
        with patch.object(warp.Path, "is_file", return_value=False), \
                patch.object(warp.TimeSeries, "fetch_open_data", return_value="remote") as fetch:
            self.assertEqual(warp.load_strain(), "remote")
            fetch.assert_called_once_with("H1", warp.DATA_START, warp.DATA_END)

    def test_main_saves_figure_and_reports_fixed_bin(self):
        u = np.arange(239) * warp.DU + 8.8
        times = warp.inverse_exact_fibonacci_coordinate(u)
        tone = np.cos(2 * np.pi * u)
        background = np.zeros((50, len(u)))
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "warp.png"
            stdout = io.StringIO()
            mock_strain = unittest.mock.MagicMock()
            with patch("sys.argv", ["fibonacci_time_warp.py"]), \
                    patch.object(warp, "load_strain", return_value=mock_strain), \
                    patch.object(warp, "warp_windows", return_value=(u, times, tone, background)), \
                    patch.object(warp, "OUTPUT_PATH", output), contextlib.redirect_stdout(stdout):
                warp.main()
            self.assertTrue(output.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            self.assertIn("empirical p = 0.019608", stdout.getvalue())


if __name__ == "__main__":
    unittest.main()
