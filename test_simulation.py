import math
import csv
import io
import tempfile
import subprocess
import sys
import unittest
from pathlib import Path

from simulation import (
    compute_echo_waveform,
    compute_spectral_density,
    compute_t_fib_fold,
    compute_t_fib_smooth,
    fibonacci_intervals,
    simulate,
    simulate_periodic,
    add_binet_pairing,
    solve_qball_profile,
    qball_scattering,
)


class SimulationTests(unittest.TestCase):
    def test_echo_waveform_matches_damped_oscillatory_sum(self):
        t, tau, sigma, freq, gamma = 0.13, 0.1, 0.08, 3.0, 0.7
        for spacing, arrivals in (("fibonacci", [1, 1, 2, 3, 5]),
                                  ("periodic", [1, 2, 3, 4, 5])):
            expected = sum(
                gamma ** n * math.exp(-((t - arrival * tau) / sigma) ** 2)
                * math.cos(2 * math.pi * freq * (t - arrival * tau))
                for n, arrival in enumerate(arrivals, 1)
            )
            self.assertAlmostEqual(
                compute_echo_waveform(t, tau, sigma, freq, gamma, 5, spacing),
                expected,
            )
        self.assertEqual(
            compute_echo_waveform(t, tau, sigma, freq, gamma, 5),
            compute_echo_waveform(t, tau, sigma, freq, gamma, 5, "fibonacci"),
        )

    def test_echo_waveform_oscillates_and_damps(self):
        self.assertAlmostEqual(compute_echo_waveform(1, 1, 0.1, 5, 0.5, 1), 0.5)
        self.assertAlmostEqual(compute_echo_waveform(1.1, 1, 0.1, 5, 0.5, 1),
                               -0.5 * math.exp(-1))
        self.assertAlmostEqual(
            compute_echo_waveform(2, 1, 0.01, 5, 0.5, 2, "periodic"), 0.25
        )

    def test_echo_waveform_rejects_invalid_parameters(self):
        kwargs = dict(t=0, tau_0=1, sigma=0.1, f_qnm=5, gamma=0.7, n_max=2)
        for name, value in (("t", float("nan")), ("tau_0", 0), ("sigma", -1),
                            ("f_qnm", 0), ("f_qnm", float("inf")),
                            ("gamma", 0), ("gamma", 1), ("gamma", float("nan")),
                            ("n_max", 0), ("n_max", True), ("spacing", "other")):
            with self.subTest(name=name, value=value), self.assertRaises(ValueError):
                compute_echo_waveform(**dict(kwargs, **{name: value}))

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

    def test_periodic_even_state_cancels_but_odd_state_does_not(self):
        even, _ = simulate_periodic(steps=5, initial_state=(1, 0))
        odd, _ = simulate_periodic(steps=5, initial_state=(0, 1))
        self.assertTrue(all(row["weighted_partial_sum"] < 1e-14 for row in even))
        self.assertTrue(all(row["normalized_cancellation_norm"] == 0 for row in even))
        self.assertTrue(all(row["phase_residual_rms_rad"] < 1e-12 for row in even))
        self.assertGreater(odd[-1]["weighted_partial_sum"], 0)
        self.assertGreater(odd[-1]["phase_residual_rms_rad"], 1)
        self.assertTrue(all(0 <= row["normalized_cancellation_norm"] <= 1 + 1e-12
                            for row in odd))

    def test_periodic_sum_uses_fibonacci_time_weights(self):
        rows, _ = simulate_periodic(steps=3, dt_unit=0.2, initial_state=(0, 1))
        expected = sum(f * 0.2 * complex(math.cos(t), math.sin(t))
                       for f, t in zip((1, 1, 2), (0.2, 0.4, 0.8)))
        self.assertAlmostEqual(rows[-1]["weighted_partial_sum"],
                               math.sqrt(2) * abs(expected))
        self.assertAlmostEqual(rows[-1]["increment_norm"], math.sqrt(2) * 0.4)
        with self.assertRaises(ValueError):
            simulate_periodic(dt_unit=float("nan"))

    def test_binet_pairing_cancels_even_indices_and_reports_baseline(self):
        rows, _ = simulate_periodic(steps=6)
        paired = add_binet_pairing(rows)
        self.assertEqual(paired[1]["binet_paired_increment_norm"], 0)
        self.assertEqual(paired[3]["binet_paired_increment_norm"], 0)
        self.assertGreater(paired[0]["binet_paired_increment_norm"], 0)
        for row in paired:
            self.assertIn("unpaired_convergence_ratio", row)
            self.assertIn("binet_paired_convergence_ratio", row)
            self.assertGreaterEqual(row["binet_paired_convergence_ratio"], 0)

    def test_relaxed_qball_profile_and_scattering_flux(self):
        profile = solve_qball_profile(radius_max=20, points=2001)
        self.assertEqual(len(profile["radius"]), 2001)
        self.assertAlmostEqual(profile["radius"][-1], 20)
        self.assertGreater(profile["central_amplitude"], 0)
        self.assertLess(profile["profile"][-1], 1e-5)
        self.assertLess(abs(profile["relaxation_boundary_residual"]), 1e-7)
        self.assertLess(profile["relaxation_equation_residual"], 1e-8)
        results = qball_scattering(profile)
        self.assertEqual(len(results), 4)
        for result in results:
            self.assertAlmostEqual(result["flux_sum"], 1, places=6)
            self.assertGreaterEqual(result["reflection"], 0)
            self.assertGreaterEqual(result["transmission"], 0)
        self.assertGreater(results[0]["reflection"], results[-1]["reflection"])

    def test_qball_cli_writes_scattering_csv(self):
        script = Path(__file__).with_name("simulation.py")
        with tempfile.TemporaryDirectory() as directory:
            output = Path(directory) / "qball.csv"
            subprocess.run([sys.executable, str(script), "--mode", "qball",
                            "--csv", str(output)], check=True, capture_output=True, text=True)
            with output.open(newline="") as stream:
                rows = list(csv.DictReader(stream))
            self.assertEqual(len(rows), 4)
            self.assertIn("reflection", rows[0])
            self.assertIn("transmission", rows[0])

    def test_operator_cli_periodic_and_default(self):
        script = Path(__file__).with_name("simulation.py")
        for boundary in ("open", "periodic"):
            result = subprocess.run(
                [sys.executable, str(script), "--mode", "operator", "--steps", "2",
                 "--boundary", boundary], check=True, capture_output=True, text=True)
            rows = list(csv.DictReader(io.StringIO(result.stdout)))
            self.assertEqual(len(rows), 2)
            if boundary == "periodic":
                self.assertEqual(rows[0]["boundary"], "periodic")
                self.assertIn("phase_residual_rms_rad", rows[0])
                self.assertIn("normalized_cancellation_norm", rows[0])
            else:
                self.assertNotIn("boundary", rows[0])

    def test_smooth_waveform_peaks_at_fibonacci_times(self):
        peak = compute_t_fib_smooth(t=2.0, tau_0=1.0, sigma=0.1, n_max=4)
        off_peak = compute_t_fib_smooth(t=2.5, tau_0=1.0, sigma=0.1, n_max=4)
        self.assertGreater(peak, off_peak)

    def test_folded_waveform_uses_fractional_golden_ratio_coordinate(self):
        time = 0.75
        folded_time = (1 + math.sqrt(5)) / 2 * time % 1
        expected = compute_t_fib_smooth(folded_time, 0.2, 0.1, 3)
        self.assertTrue(math.isclose(
            compute_t_fib_fold(time, 0.2, 0.1, 3),
            expected,
            rel_tol=1e-12,
        ))

    def test_spectral_density_converges_as_harmonics_are_added(self):
        partial_sums = [
            compute_spectral_density(omega=0, tau_0=1, a=1, m_max=m)
            for m in range(1, 8)
        ]
        limit = (1 + math.sqrt(5)) / 2
        self.assertTrue(all(left < right for left, right in zip(partial_sums, partial_sums[1:])))
        self.assertTrue(all(value < limit for value in partial_sums))
        self.assertLess(limit - partial_sums[-1], limit - partial_sums[0])

    def test_spectral_density_applies_provided_phases(self):
        expected = sum(
            ((1 + math.sqrt(5)) / 2) ** (-m)
            * math.cos(((1 + math.sqrt(5)) / 2) ** m * 0.5 + phase)
            for m, phase in enumerate((0.2, -0.3), start=1)
        )
        self.assertTrue(math.isclose(
            compute_spectral_density(0.5, 1, 1, 2, phases=(0.2, -0.3)),
            expected,
            rel_tol=1e-12,
        ))

    def test_waveform_cli_writes_expected_csv_columns(self):
        script = Path(__file__).with_name("simulation.py")
        result = subprocess.run(
            [
                sys.executable,
                str(script),
                "--mode", "waveform",
                "--tau-0", "1",
                "--sigma", "0.1",
                "--t-max", "0.2",
                "--dt", "0.1",
                "--n-max", "2",
            ],
            check=True,
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.stdout.splitlines()[0], "time,t_fib_smooth,t_fib_fold")
        self.assertEqual(len(result.stdout.splitlines()), 4)


if __name__ == "__main__":
    unittest.main()
