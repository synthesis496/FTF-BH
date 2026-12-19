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

import catalog_scanner as catalog
import fibonacci_time_warp as warp


class CatalogScannerTests(unittest.TestCase):
    def test_stack_intersects_clean_trials_and_combines_p_values(self):
        events = []
        names = tuple(catalog.EVENTS)
        for j, name in enumerate(names):
            frequencies = np.array([0., .5, 1., 1.5])
            indices = np.delete(np.arange(20), [j])
            null = np.tile(frequencies + j, (len(indices), 1))
            events.append({
                "name": name, "frequencies": frequencies,
                "coincidence": {"on": frequencies + 10, "background": null,
                                "background_indices": indices, "p": (j + 1) / 21},
            })
        stack = catalog.stack_events(events)
        np.testing.assert_array_equal(stack["background_indices"], np.arange(4, 20))
        self.assertAlmostEqual(stack["p"], 1 / 17)
        statistic = -2 * sum(np.log((j + 1) / 21) for j in range(4))
        self.assertAlmostEqual(stack["fisher_p"], chi2.sf(statistic, 8))
        with self.assertRaises(ValueError):
            catalog.stack_events(events[:-1])

    def test_real_pipeline_uses_mass_scaled_gates_and_paired_quality_veto(self):
        rng = np.random.default_rng(42)
        name, (mass, spin, gps) = next(iter(catalog.EVENTS.items()))
        reference = gps["H1"]
        common_gps = {"H1": reference, "L1": reference}
        gate = warp.adaptive_gate(warp.kerr_timescale(mass, spin))
        offsets = warp.background_offsets(gate)

        def fake_load(detector, path, start, end, skip_dq=False):
            index = 3 if detector == "H1" else 7
            gap = reference + offsets[index] + (gate[0] + gate[1]) / 2
            split = DataQualityFlag(active=[(start, gap), (gap + .001, end)]).active
            clean = DataQualityFlag(active=[(start, end)]).active
            return (TimeSeries(rng.normal(size=128 * 4096), t0=start, sample_rate=4096),
                    {detector + ":DATA": split, detector + ":NO_CBC_HW_INJ": clean})

        with patch.object(warp, "load_strain", side_effect=fake_load):
            event = catalog.analyze_event(name, mass, spin, common_gps)
        result = event["coincidence"]
        self.assertNotIn(3, result["background_indices"])
        self.assertNotIn(7, result["background_indices"])
        self.assertTrue(0 < result["p"] <= 1)
        self.assertEqual(event["gate"], gate)
        self.assertEqual(event["start"] + 128, event["end"])
        self.assertAlmostEqual(event["frequencies"][event["index"]], 1, delta=.01)

    def test_catalog_groups_outputs_and_reference_times(self):
        names = tuple(catalog.EVENTS) + tuple(catalog.O3_EVENTS)
        self.assertFalse(set(catalog.EVENTS) & set(catalog.O3_EVENTS))
        frequencies = np.array([0., .5, 1., 1.5])
        null = np.tile(np.array([0., .1, .2, .3]), (20, 1))
        events = []
        for name, mass, spin in (
                [(n, v[0], v[1]) for n, v in catalog.EVENTS.items()]
                + [(n, v[0], v[1]) for n, v in catalog.O3_EVENTS.items()]):
            events.append({
                "name": name, "mass": mass, "spin": spin, "tau_kerr": .001,
                "gate": (.01, .1), "gps": {"H1": 1000., "L1": 1000.},
                "start": 888, "end": 1016, "frequencies": frequencies, "index": 2,
                "coincidence": {
                    "on": np.array([0., 0., 1., 0.]), "background": null,
                    "background_indices": np.arange(20), "background_count": 20,
                    "mean": np.mean(null, axis=0), "p95": np.percentile(null, 95, axis=0),
                    "p99": np.percentile(null, 99, axis=0), "exceedances": 0, "p": 1 / 21,
                },
            })
        stacks = {
            "Initial four": catalog.stack_events(events[:4], names[:4]),
            "O3 four": catalog.stack_events(events[4:], names[4:]),
            "Combined eight": catalog.stack_events(events, names),
        }
        with tempfile.TemporaryDirectory() as directory:
            figure, summary = Path(directory) / "plot.png", Path(directory) / "results.csv"
            catalog.save_figure(events, stacks, figure)
            catalog.save_summary(events, stacks, summary)
            self.assertTrue(figure.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            with summary.open(newline="") as stream:
                self.assertEqual([row["event"] for row in csv.DictReader(stream)],
                                 [*names, *stacks])
        with patch.object(catalog, "event_gps", side_effect=[2000., 3000., 4000., 5000.]), \
                patch.object(catalog, "analyze_event", side_effect=events) as analyze, \
                patch.object(catalog, "save_figure"), patch.object(catalog, "save_summary"), \
                patch("sys.argv", ["catalog_scanner.py", "--skip-dq"]), \
                contextlib.redirect_stdout(io.StringIO()):
            catalog.main()
        self.assertEqual([call.args[0] for call in analyze.call_args_list], list(names))
        for call in analyze.call_args_list:
            self.assertEqual(call.args[3]["H1"], call.args[3]["L1"])
            self.assertTrue(call.args[5])


if __name__ == "__main__":
    unittest.main()
