import contextlib
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import h5py
import numpy as np
from gwpy.segments import DataQualityFlag
from gwpy.timeseries import TimeSeries

import fibonacci_time_warp as warp


class FibonacciTimeWarpTests(unittest.TestCase):
    def test_warp_grid_and_background_windows_use_same_interpolation(self):
        sample_rate = 4096
        values = np.arange(128 * sample_rate, dtype=float)
        strain = TimeSeries(values, t0=warp.DATA_START, sample_rate=sample_rate)
        u, times, on_source, background = warp.warp_windows(strain, warp.MERGER_GPS["H1"])

        self.assertTrue(np.allclose(np.diff(u), 0.005))
        self.assertEqual(0.5 / warp.DU, 100)
        self.assertGreater(0.5 / warp.DU, warp.maximum_warped_band_frequency())
        np.testing.assert_allclose(times, warp.inverse_exact_fibonacci_coordinate(u))
        self.assertAlmostEqual(times[0], 0.015)
        self.assertLessEqual(times[-1], 0.150)
        self.assertLess(0.150 - times[-1], 0.002)
        self.assertEqual(background.shape, (500, len(u)))
        self.assertEqual(on_source[0], 0)
        np.testing.assert_array_equal(background[:, 0], np.zeros(500))
        self.assertTrue(np.all(np.isfinite(on_source)))
        self.assertTrue(np.all(np.isfinite(background)))
        starts = warp.BACKGROUND_START + np.arange(500) * warp.BACKGROUND_STEP
        self.assertGreaterEqual(np.min(np.diff(starts)), warp.TIME_END - warp.TIME_START)
        self.assertLessEqual(starts[-1] + warp.TIME_END, -2)

    def test_tapered_segments_are_upsampled_eightfold(self):
        sample_rate = 4096
        strain = TimeSeries(np.random.default_rng(42).normal(size=128 * sample_rate),
                            t0=warp.DATA_START, sample_rate=sample_rate)
        original_resample = warp.resample
        output_sizes = []

        def capture_resample(values, num):
            output_sizes.append(num)
            return original_resample(values, num)

        with patch.object(warp, "resample", side_effect=capture_resample):
            _, _, on_source, background = warp.warp_windows(strain, warp.MERGER_GPS["H1"])
        self.assertEqual(len(output_sizes), warp.BACKGROUND_COUNT + 1)
        self.assertTrue(all(size % warp.UPSAMPLE_FACTOR == 0 for size in output_sizes))
        self.assertTrue(all(size == output_sizes[0] for size in output_sizes))
        self.assertEqual(len(on_source), background.shape[1])

    def test_window_rejects_missing_or_nonfinite_data(self):
        for strain in (TimeSeries(np.zeros(500), t0=warp.MERGER_GPS["H1"], sample_rate=4096),
                       TimeSeries([0, np.nan, 0, 0], t0=1126259446, sample_rate=4096)):
            with self.subTest(strain=strain), self.assertRaises(ValueError):
                warp.warp_windows(strain, warp.MERGER_GPS["H1"])

    def test_detector_delay_aligns_injected_waveforms(self):
        sample_rate = 4096
        absolute_offsets = warp.DATA_START + np.arange(128 * sample_rate) / sample_rate
        output = {}
        for detector in ("H1", "L1"):
            relative = absolute_offsets - warp.MERGER_GPS[detector]
            values = np.sin(2 * np.pi * 40 * relative)
            strain = TimeSeries(values, t0=warp.DATA_START, sample_rate=sample_rate)
            output[detector] = warp.warp_windows(strain, warp.MERGER_GPS[detector])[2]
        # Detector gates fall at different sub-sample phases, including within the taper.
        np.testing.assert_allclose(output["H1"], output["L1"], rtol=0, atol=0.02)

    def test_subtract_ringdown_recovers_post_merger_damped_sinusoid(self):
        sample_rate = 4096
        merger = warp.MERGER_GPS["H1"]
        relative = np.arange(-0.02, 0.04, 1 / sample_rate)
        ringdown = np.where(
            relative >= 0,
            2.5 * np.exp(-relative / 0.004)
            * np.cos(2 * np.pi * 250 * relative + 0.3),
            0,
        )
        strain = TimeSeries(ringdown, t0=merger - 0.02, sample_rate=sample_rate)
        residual = warp.subtract_ringdown(strain, merger)
        np.testing.assert_array_equal(residual.value[relative < 0], strain.value[relative < 0])
        self.assertLess(np.max(np.abs(residual.value[relative >= 0])), 1e-8)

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
        rng = np.random.default_rng(4)
        background = {d: rng.normal(scale=0.1, size=(500, len(u))) for d in ("H1", "L1")}
        signal = {"H1": tone, "L1": -tone}
        frequencies, index, results = warp.spectrum_comparison(signal, background)
        self.assertEqual(frequencies[index], 1)
        self.assertEqual(np.argmax(results["H1"]["on"]), index)
        for result in results.values():
            self.assertAlmostEqual(result["p"], 1 / 501)
            self.assertGreaterEqual(result["p99"][index], result["p95"][index])
        self.assertGreater(results["H1+L1"]["on"][index], 0)
        self.assertAlmostEqual(results["H1+L1"]["mean"][index], 0, places=12)
        background["H1"][0] = tone
        background["L1"][0] = -tone
        _, _, results = warp.spectrum_comparison(signal, background)
        self.assertEqual(results["H1+L1"]["background_count"], 499)
        self.assertNotIn(0, results["H1+L1"]["background_indices"])
        self.assertAlmostEqual(results["H1+L1"]["p"], 1 / 500)
        with self.assertRaises(ValueError):
            warp.spectrum_comparison(signal, {"H1": background["H1"][:499], "L1": background["L1"]})

    def test_coincidence_background_uses_paired_windows(self):
        rng = np.random.default_rng(42)
        tone = np.cos(2 * np.pi * np.arange(400) * warp.DU)
        base = rng.normal(scale=0.1, size=(500, 400))
        amplitudes = np.linspace(0.1, 2, 500)
        windows = base + amplitudes[:, None] * tone
        signal = {"H1": tone, "L1": tone}
        _, index, paired = warp.spectrum_comparison(signal, {"H1": windows, "L1": windows})
        _, _, reversed_pairs = warp.spectrum_comparison(signal, {"H1": windows, "L1": windows[::-1]})
        self.assertAlmostEqual(paired["H1"]["p95"][index], reversed_pairs["H1"]["p95"][index])
        self.assertAlmostEqual(paired["L1"]["p95"][index], reversed_pairs["L1"]["p95"][index])
        self.assertNotEqual(paired["H1+L1"]["p95"][index],
                            reversed_pairs["H1+L1"]["p95"][index])

    def test_quality_checks_on_source_and_each_background_window(self):
        merger = warp.MERGER_GPS["H1"]
        first = merger + warp.BACKGROUND_START + warp.TIME_START
        gap = first + 10 * warp.BACKGROUND_STEP + 0.05
        clean = DataQualityFlag(active=[(warp.DATA_START, warp.DATA_END)]).active
        split = DataQualityFlag(active=[
            (warp.DATA_START, gap), (gap + 0.01, warp.DATA_END)
        ]).active
        for bad_flag in ("H1:DATA", "H1:NO_CBC_HW_INJ"):
            flags = {"H1:DATA": clean, "H1:NO_CBC_HW_INJ": clean}
            flags[bad_flag] = split
            mask = warp.quality_window_mask(flags, merger)
            self.assertEqual(np.flatnonzero(~mask).tolist(), [10])
            on_gap = merger + warp.TIME_START + 0.05
            flags[bad_flag] = DataQualityFlag(active=[
                (warp.DATA_START, on_gap), (on_gap + 0.001, warp.DATA_END)
            ]).active
            with self.assertRaisesRegex(RuntimeError, bad_flag):
                warp.quality_window_mask(flags, merger)
        on_start = merger + warp.TIME_START
        on_end = merger + warp.TIME_END
        exact = DataQualityFlag(active=[(on_start, on_end)]).active
        self.assertFalse(np.any(warp.quality_window_mask({"H1:DATA": exact}, merger)))
        incomplete = DataQualityFlag(active=[(on_start, on_end - 0.001)]).active
        with self.assertRaisesRegex(RuntimeError, "H1:DATA"):
            warp.quality_window_mask({"H1:DATA": incomplete}, merger)
        self.assertTrue(np.all(warp.quality_window_mask(None, merger)))

    def test_quality_veto_is_paired_and_precedes_glitch_statistics(self):
        rng = np.random.default_rng(42)
        background = {d: rng.normal(size=(500, 400)) for d in ("H1", "L1")}
        signal = {"H1": np.cos(2 * np.pi * np.arange(400) * warp.DU)}
        signal["L1"] = -signal["H1"]
        masks = {d: np.ones(500, dtype=bool) for d in ("H1", "L1")}
        masks["H1"][3] = False
        masks["L1"][7] = False
        _, index, baseline = warp.spectrum_comparison(signal, background, masks)
        background["H1"][7] *= 10000
        background["L1"][3] *= 10000
        _, index, results = warp.spectrum_comparison(signal, background, masks)
        result = results["H1+L1"]
        np.testing.assert_array_equal(result["background_indices"],
                                      baseline["H1+L1"]["background_indices"])
        np.testing.assert_array_equal(result["background"], baseline["H1+L1"]["background"])
        self.assertNotIn(3, result["background_indices"])
        self.assertNotIn(7, result["background_indices"])
        self.assertLessEqual(result["background_count"], 498)
        self.assertEqual(result["background"].shape[0], result["background_count"])
        self.assertEqual(result["exceedances"],
                         np.count_nonzero(result["background"][:, index] >= result["on"][index]))
        self.assertAlmostEqual(result["p"], (1 + result["exceedances"])
                               / (result["background_count"] + 1))
        masks["H1"][:] = False
        with self.assertRaisesRegex(ValueError, "fewer than two"):
            warp.spectrum_comparison(signal, background, masks)

    def test_load_fetches_and_rejects_insufficient_coverage(self):
        series = TimeSeries(np.zeros(128 * 64), t0=warp.DATA_START, sample_rate=64)
        active = DataQualityFlag(active=[(warp.DATA_START, warp.DATA_END)])
        with patch.object(warp.TimeSeries, "fetch_open_data", return_value=series) as fetch, \
                patch.object(warp.DataQualityFlag, "fetch_open_data", return_value=active) as query:
            loaded, flags = warp.load_strain("L1")
            self.assertEqual(len(loaded), len(series))
            self.assertEqual(set(flags), {"L1:DATA", "L1:NO_CBC_HW_INJ"})
            fetch.assert_called_once_with("L1", warp.DATA_START, warp.DATA_END)
            self.assertEqual(
                [call.args for call in query.call_args_list],
                [("L1_DATA", warp.DATA_START, warp.DATA_END),
                 ("L1_NO_CBC_HW_INJ", warp.DATA_START, warp.DATA_END)],
            )
        with patch.object(warp.TimeSeries, "fetch_open_data", return_value=series), \
                patch.object(warp.DataQualityFlag, "fetch_open_data") as query:
            _, flags = warp.load_strain("L1", skip_dq=True)
            self.assertIsNone(flags)
            query.assert_not_called()
        merger = warp.MERGER_GPS["L1"]
        gap = merger + warp.BACKGROUND_START + 12 * warp.BACKGROUND_STEP + 0.05
        fragmented = DataQualityFlag(active=[
            (warp.DATA_START, gap), (gap + 0.01, warp.DATA_END)
        ])
        with patch.object(warp.TimeSeries, "fetch_open_data", return_value=series), \
                patch.object(warp.DataQualityFlag, "fetch_open_data",
                             side_effect=[fragmented, active]):
            _, flags = warp.load_strain("L1")
            self.assertEqual(np.flatnonzero(~warp.quality_window_mask(flags, merger)).tolist(),
                             [12])
        for invalid in (
            TimeSeries(np.full(128 * 64, np.nan), t0=warp.DATA_START, sample_rate=64),
            TimeSeries(np.zeros(128), times=warp.DATA_START + np.r_[np.arange(64),
                                                                   np.arange(65, 129)]),
        ):
            with patch.object(warp.TimeSeries, "fetch_open_data", return_value=invalid), \
                    self.assertRaisesRegex(ValueError, "nonfinite|gaps|irregular"):
                warp.load_strain("L1", skip_dq=True)
        short = TimeSeries(np.zeros(32 * 64), t0=1126259446, sample_rate=64)
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "short.hdf5"
            with h5py.File(path, "w") as data:
                data.create_dataset("meta/Detector", data=np.bytes_("H1"))
            with patch.object(warp.TimeSeries, "read", return_value=short), \
                    self.assertRaisesRegex(ValueError, "128-second"):
                warp.load_strain("H1", path)
            with self.assertRaisesRegex(ValueError, "detector"):
                warp.load_strain("L1", path)

    def test_load_checks_text_detector_and_coverage(self):
        import gzip
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "data.txt.gz"
            with gzip.open(path, "wt", encoding="ascii") as stream:
                stream.write("# Gravitational wave strain for GW150914 for H1\n")
                stream.write("# This file has 1 samples per second\n")
                stream.write("# starting GPS {} duration 128\n".format(warp.DATA_START))
                stream.writelines("{}\n".format(x) for x in range(128))
            series, flags = warp.load_strain("H1", path)
            self.assertIsNone(flags)
            np.testing.assert_array_equal(series.value, np.arange(128))
            with self.assertRaisesRegex(ValueError, "detector"):
                warp.load_strain("L1", path)

    def test_main_saves_figure_and_reports_fixed_bin(self):
        u = np.arange(239) * warp.DU + 8.8
        times = warp.inverse_exact_fibonacci_coordinate(u)
        tone = np.cos(2 * np.pi * u)
        rng = np.random.default_rng(4)
        background = {d: rng.normal(scale=0.1, size=(500, len(u))) for d in ("H1", "L1")}
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "warp.png"
            stdout = io.StringIO()
            mock_strain = unittest.mock.MagicMock()
            with patch("sys.argv", ["fibonacci_time_warp.py"]), \
                    patch.object(warp, "load_strain", return_value=(mock_strain, None)), \
                    patch.object(warp, "warp_windows", side_effect=[
                        (u, times, tone, background["H1"]),
                        (u, times, -tone, background["L1"]),
                    ]), \
                    patch.object(warp, "subtract_ringdown", side_effect=lambda strain, gps: strain), \
                    patch.object(warp, "OUTPUT_PATH", output), contextlib.redirect_stdout(stdout):
                warp.main()
            self.assertTrue(output.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            self.assertIn("H1+L1", stdout.getvalue())
            self.assertIn("empirical p = 0.001996", stdout.getvalue())


if __name__ == "__main__":
    unittest.main()
