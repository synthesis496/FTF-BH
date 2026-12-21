import csv
import tempfile
import unittest
from pathlib import Path

import plot_readme_overview as overview


class ReadmeOverviewTest(unittest.TestCase):
    def write_rows(self, path, rows):
        with path.open("w", newline="", encoding="utf-8") as out:
            writer = csv.DictWriter(out, fieldnames=rows[0].keys())
            writer.writeheader()
            writer.writerows(rows)

    def fixture(self, root):
        def model(name, scores, fitted):
            rows = [{"model": name, "galaxy": galaxy, "source": "sparc",
                     "n_points": 2, "n_fitted": fitted, "chi2": score}
                    for galaxy, score in scores.items()]
            rows.append({"model": name, "galaxy": "ALL", "source": "sparc",
                         "n_points": 4, "n_fitted": 2 * fitted,
                         "chi2": sum(scores.values())})
            return rows

        base = (model("nfw", {"A": 10, "B": 4}, 2)
                + model("fvs_uncut", {"B": 3, "A": 12}, 2)
                + model("fvs_spiral", {"A": 9, "B": 5}, 2))
        ripple = model("fvs_spiral_ripple", {"A": 8, "B": 3}, 3)
        controls = [{"control": control, "galaxy": galaxy, "n_points": 2,
                     "score": score}
                    for control in ("smooth", "phi", "sqrt2", "two")
                    for galaxy, score in (("A", 3), ("B", 2))]
        self.write_rows(root / "track_c_galaxy_summary.csv", base)
        self.write_rows(root / "track_c_galaxy_summary_ripple.csv", ripple)
        self.write_rows(root / "track_c_ripple_controls.csv", controls)
        return controls

    def test_paired_wins_and_scores_use_matching_galaxies(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            self.fixture(root)
            count, points, models, controls = overview.overview_data(root)
            self.assertEqual((count, points), (2, 4))
            self.assertEqual([model[3] for model in models], [0, 1, 1, 2])
            self.assertEqual([model[2] for model in models], [2, 2, 2, 3])
            self.assertEqual([control[1] for control in controls], [5, 5, 5, 5])

    def test_incomplete_control_is_rejected(self):
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            controls = self.fixture(root)
            controls.pop()
            self.write_rows(root / "track_c_ripple_controls.csv", controls)
            with self.assertRaisesRegex(ValueError, "different galaxy sample"):
                overview.overview_data(root)


if __name__ == "__main__":
    unittest.main()
