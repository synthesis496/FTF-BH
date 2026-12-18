import math
import unittest

from simulation import fibonacci_intervals, simulate


class SimulationTests(unittest.TestCase):
    def test_fibonacci_intervals(self):
        self.assertEqual(fibonacci_intervals(7), [1, 1, 2, 3, 5, 8, 13])

    def test_unitary_evolution_conserves_state_norm(self):
        rows, initial_norm = simulate(steps=12)
        for row in rows:
            self.assertTrue(math.isclose(row["state_norm"], initial_norm, rel_tol=1e-12))
            self.assertGreaterEqual(row["folded_time"], 0)
            self.assertLess(row["folded_time"], 1)

    def test_antisymmetric_eigenstate_cancels_symmetric_component(self):
        rows, _ = simulate(steps=5, initial_state=(0, 1))
        self.assertTrue(all(row["symmetric_component"] == 0 for row in rows))
        self.assertTrue(all(row["weighted_partial_sum"] == 0 for row in rows))

    def test_symmetric_component_is_not_generally_cancelled(self):
        rows, _ = simulate(steps=1, initial_state=(1, 0))
        self.assertGreater(rows[0]["symmetric_component"], 0)
        self.assertGreater(rows[0]["weighted_partial_sum"], 0)

    def test_invalid_inputs_are_rejected(self):
        with self.assertRaises(ValueError):
            simulate(steps=0)
        with self.assertRaises(ValueError):
            simulate(dt_unit=0)


if __name__ == "__main__":
    unittest.main()
