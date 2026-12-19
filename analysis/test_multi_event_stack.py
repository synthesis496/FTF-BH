import contextlib
import csv
import io
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from gwpy.segments import DataQualityFlag
from gwpy.timeseries import TimeSeries
from scipy.stats import chi2

import fibonacci_time_warp as warp
import multi_event_stack as multi


class MultiEventStackTests(unittest.TestCase):
    def test_mass_specific_coordinate_and_default_compatibility(self):
        for mass, spin, _ in multi.EVENTS.values():
            tau = multi.kerr_timescale(mass, spin)
            arrivals, coordinates = warp.distinct_fibonacci_knots(warp.TIME_END / tau)
            np.testing.assert_allclose(
                warp.exact_fibonacci_coordinate(arrivals * tau, tau), coordinates
            )
            np.testing.assert_allclose(
                warp.inverse_exact_fibonacci_coordinate(coordinates, tau), arrivals * tau
            )
        times = [0.015, 0.075, 0.150]
        np.testing.assert_array_equal(warp.exact_fibonacci_coordinate(times),
                                      warp.exact_fibonacci_coordinate(times, warp.TAU_0))
        with self.assertRaises(ValueError):
            warp.exact_fibonacci_coordinate(times, 0)

    def test_kerr_timescale(self):
        schwarzschild = multi.G * 10 * warp.SOLAR_MASS_KG / multi.c**3
        self.assertAlmostEqual(multi.kerr_timescale(10, 0), 2 * schwarzschild)
        self.assertAlmostEqual(multi.kerr_timescale(10, 0.6), 1.8 * schwarzschild)
        for mass, spin in ((0, 0.5), (10, -0.1), (10, 1.0), (10, np.nan)):
            with self.assertRaises(ValueError):
                multi.kerr_timescale(mass, spin)

    def test_stack_interpolates_trials_and_fisher_uses_event_p_values(self):
        events = []
        for j, name in enumerate(multi.EVENTS):
            frequencies = np.array([0.0, 0.5 + j * 0.01, 1.0 + j * 0.02, 1.5])
            null = np.tile(frequencies + j + 1, (500, 1))
            null[-1] += 10
            on = frequencies + j + 5
            events.append({
                "name": name, "frequencies": frequencies,
                "coincidence": {"on": on, "background": null, "p": (j + 1) / 501},
            })
        result = multi.stack_events(events)
        i = result["index"]
        self.assertEqual(result["frequencies"][i], 1)
        self.assertAlmostEqual(result["on"][i], 7.5)
        self.assertAlmostEqual(result["background"][0, i], 3.5)
        self.assertAlmostEqual(result["background"][-1, i], 13.5)
        self.assertEqual(result["exceedances"], 1)
        self.assertAlmostEqual(result["p"], 2 / 501)
        fisher = -2 * sum(np.log((j + 1) / 501) for j in range(4))
        self.assertAlmostEqual(result["fisher_statistic"], fisher)
        self.assertAlmostEqual(result["fisher_p"], chi2.sf(fisher, 8))
        with self.assertRaises(ValueError):
            multi.stack_events(events[:-1])

    def test_stack_pairs_only_background_indices_clean_in_every_event(self):
        events = []
        indices = (
            np.arange(500),
            np.delete(np.arange(500), 4),
            np.delete(np.arange(500), 7),
            np.delete(np.arange(500), [4, 7]),
        )
        for j, (name, kept) in enumerate(zip(multi.EVENTS, indices)):
            frequencies = np.array([0.0, 0.5, 1.0, 1.5])
            null = np.tile(frequencies + j + 1, (len(kept), 1))
            events.append({
                "name": name, "frequencies": frequencies,
                "coincidence": {
                    "on": frequencies + 5, "background": null,
                    "background_indices": kept, "p": (j + 1) / 501,
                },
            })
        result = multi.stack_events(events)
        self.assertEqual(result["background_count"], 498)
        np.testing.assert_array_equal(result["background_indices"], np.delete(np.arange(500), [4, 7]))
        self.assertEqual(result["background"].shape, (498, 4))

    def test_complete_pipeline_with_synthetic_data(self):
        rng = np.random.default_rng(42)

        def fake_load(detector, path, start, end, skip_dq=False):
            self.assertEqual(end - start, 128)
            gps = next(gps for _, _, gps in multi.EVENTS.values()
                       if int(gps["H1"]) - 112 == start)
            gap_index = 3 if detector == "H1" else 7
            gap = (gps[detector] + warp.BACKGROUND_START
                   + gap_index * warp.BACKGROUND_STEP + warp.TIME_START + 0.05)
            split = DataQualityFlag(active=[(start, gap), (gap + 0.01, end)]).active
            clean = DataQualityFlag(active=[(start, end)]).active
            flags = {detector + ":DATA": split, detector + ":NO_CBC_HW_INJ": clean}
            return TimeSeries(rng.normal(size=128 * 4096), t0=start, sample_rate=4096), flags

        with tempfile.TemporaryDirectory() as directory:
            figure = Path(directory) / "comparison.png"
            summary = Path(directory) / "summary.csv"
            original_compare = warp.spectrum_comparison
            comparisons = []

            def capture_comparison(*args):
                result = original_compare(*args)
                comparisons.append(result)
                return result

            with patch.object(warp, "load_strain", side_effect=fake_load), \
                    patch.object(warp, "warp_windows", wraps=warp.warp_windows) as windows, \
                    patch.object(warp, "spectrum_comparison", side_effect=capture_comparison), \
                    patch.object(multi, "FIGURE_PATH", figure), \
                    patch.object(multi, "SUMMARY_PATH", summary), \
                    patch("sys.argv", ["multi_event_stack.py"]), \
                    contextlib.redirect_stdout(io.StringIO()):
                # Patch default paths through the public output functions.
                original_figure = multi.save_figure
                original_summary = multi.save_summary
                with patch.object(multi, "save_figure",
                                  side_effect=lambda e, s: original_figure(e, s, figure)), \
                        patch.object(multi, "save_summary",
                                     side_effect=lambda e, s: original_summary(e, s, summary)):
                    multi.main()
            self.assertEqual(windows.call_count, 8)
            self.assertEqual(len(comparisons), len(multi.EVENTS))
            for _, _, results in comparisons:
                indices = results["H1+L1"]["background_indices"]
                self.assertNotIn(3, indices)
                self.assertNotIn(7, indices)
            for call, (mass, spin, gps), detector in zip(
                    windows.call_args_list,
                    (event for event in multi.EVENTS.values() for _ in multi.DETECTORS),
                    multi.DETECTORS * len(multi.EVENTS)):
                self.assertEqual(call.args[1], gps[detector])
                self.assertAlmostEqual(call.args[2], multi.kerr_timescale(mass, spin))
            self.assertTrue(figure.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            with summary.open(newline="") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual([row["event"] for row in rows], [*multi.EVENTS, "stack"])
            for row, (mass, spin, gps) in zip(rows, multi.EVENTS.values()):
                self.assertEqual(float(row["remnant_mass_solar"]), mass)
                self.assertEqual(float(row["remnant_spin"]), spin)
                self.assertAlmostEqual(float(row["tau_kerr_seconds"]),
                                       multi.kerr_timescale(mass, spin))
                self.assertEqual(float(row["h1_merger_gps"]), gps["H1"])
                self.assertGreaterEqual(float(row["empirical_p"]), 1 / 501)
                self.assertLessEqual(float(row["empirical_p"]), 1)
            self.assertTrue(0 < float(rows[-1]["fisher_p"]) <= 1)


if __name__ == "__main__":
    unittest.main()
