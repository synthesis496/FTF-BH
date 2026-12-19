import csv
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
from gwpy.timeseries import TimeSeries

import blind_gwtc3_test as blind
import fibonacci_time_warp as warp
import multi_event_stack as multi


class BlindCatalogTests(unittest.TestCase):
    def test_fixed_catalog_uses_common_catalog_time_and_shared_stack(self):
        names = tuple(blind.CATALOG)
        self.assertEqual(len(names), 4)
        self.assertFalse(set(names) & set(multi.EVENTS))
        frequencies = np.array([0., 0.5, 1., 1.5])
        null = np.tile(np.array([0.0, 0.1, 0.2, 0.3]), (500, 1))

        def fake_analyze(name, mass, spin, gps, data_dir, skip_dq):
            self.assertEqual(gps["H1"], gps["L1"])
            self.assertEqual((mass, spin), blind.CATALOG[name])
            self.assertEqual(data_dir, Path("/data"))
            self.assertTrue(skip_dq)
            return {
                "name": name, "mass": mass, "spin": spin, "tau_kerr": 0.001,
                "gps": gps, "start": int(gps["H1"]) - 112,
                "end": int(gps["H1"]) + 16,
                "frequencies": frequencies, "index": 2,
                "coincidence": {
                    "on": np.array([0., 0., 1., 0.]), "background": null,
                    "background_indices": np.arange(500), "background_count": 500,
                    "mean": np.mean(null, axis=0), "p95": np.percentile(null, 95, axis=0),
                    "p99": np.percentile(null, 99, axis=0), "exceedances": 0, "p": 1 / 501,
                },
            }

        with patch.object(blind, "event_gps", side_effect=[1000., 2000., 3000., 4000.]) as gps, \
                patch.object(multi, "analyze_event", side_effect=fake_analyze) as analyze:
            events, stack = blind.analyze_catalog(Path("/data"), skip_dq=True)
        self.assertEqual([call.args[0] for call in gps.call_args_list], list(names))
        self.assertEqual([call.args[0] for call in analyze.call_args_list], list(names))
        self.assertAlmostEqual(stack["p"], 1 / 501)
        self.assertEqual(stack["background_count"], 500)
        with tempfile.TemporaryDirectory() as directory:
            summary = Path(directory) / "summary.csv"
            figure = Path(directory) / "plot.png"
            multi.save_summary(events, stack, summary)
            multi.save_figure(events, stack, figure)
            with summary.open(newline="") as stream:
                self.assertEqual([row["event"] for row in csv.DictReader(stream)],
                                 [*names, "stack"])
            self.assertTrue(figure.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))

    def test_rejects_original_catalog_overlap(self):
        with patch.dict(blind.CATALOG, {"GW150914": (62.0, 0.67)}):
            with self.assertRaisesRegex(ValueError, "overlaps"):
                blind.analyze_catalog()

    def test_synthetic_catalog_runs_shared_pipeline_at_each_fixed_mass(self):
        rng = np.random.default_rng(42)

        def fake_load(detector, path, start, end, skip_dq=False):
            return TimeSeries(rng.normal(size=128 * 4096), t0=start, sample_rate=4096), None

        with patch.object(blind, "event_gps", side_effect=[1242442982.4, 1242315362.3,
                                                          1246487219.3, 1251009263.3]), \
                patch.object(warp, "load_strain", side_effect=fake_load):
            events, stack = blind.analyze_catalog(skip_dq=True)
        self.assertEqual([event["name"] for event in events], list(blind.CATALOG))
        for event, (mass, spin) in zip(events, blind.CATALOG.values()):
            self.assertAlmostEqual(event["tau_kerr"], multi.kerr_timescale(mass, spin))
            self.assertGreaterEqual(event["coincidence"]["background_count"], 2)
        self.assertGreaterEqual(stack["background_count"], 2)
        self.assertTrue(0 < stack["p"] <= 1)


if __name__ == "__main__":
    unittest.main()
