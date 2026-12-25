import math
import cmath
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
    exact_fibonacci_coordinate,
    score_emergence_coordinates,
    simulate,
    simulate_periodic,
    add_binet_pairing,
    folding_field,
    simulate_emergence,
    evolve_coupled_modes,
    emergence_runs,
    scattering_potential,
    scattering_layouts,
    scattering_parameter_sweep,
    scattering_rows,
    spectrum_runs,
    spectrum_rows,
    transfer_transmission,
    transfer_matrix_transmission,
    schwarzschild_scalar_potential,
    closed_wave_energy_check,
    _flux_peaks,
    _smooth_flux_envelope,
    _mirror_commutator_residual,
    _mirror_symmetrize_layout,
    _spectrum_verdict,
    _spectrum_gauss_subcell_potentials,
    _spectrum_layouts,
    _spectrum_barrier_values,
    _normalized_sequence_distance,
    _peak_set_convergence,
    _scattering_verdict,
    _spacing_ratios,
    _spacing_values,
    PHI,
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

    def test_exact_fibonacci_coordinate_knots_and_interpolation(self):
        knots = (1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 144, 233)
        for index, knot in enumerate(knots, 1):
            with self.subTest(knot=knot):
                self.assertAlmostEqual(exact_fibonacci_coordinate(knot * 0.3, 0.3), index)
                if index < len(knots):
                    midpoint = (knot + knots[index]) / 2
                    self.assertAlmostEqual(exact_fibonacci_coordinate(midpoint, 1), index + 0.5)
        for time, tau in ((0.5, 1), (-1, 1), (float("nan"), 1),
                          (float("inf"), 1), (1, 0), (1, float("nan"))):
            with self.subTest(time=time, tau=tau), self.assertRaises(ValueError):
                exact_fibonacci_coordinate(time, tau)

    def test_emergence_coordinate_scoring_and_pair_boundaries(self):
        peaks = [{"arrival_time": time} for time in (0.5, 1.25, 2.25, 3.5, 5.0, 5.01)]
        summary = score_emergence_coordinates(peaks, 1)
        self.assertNotIn("u_exact", peaks[0])
        self.assertEqual(summary["scored_peak_count"], 5)
        self.assertEqual([row["u_match"] for row in peaks[1:]], [1, 1, 1, 1, 1])
        self.assertEqual(summary["matched_knot_count"], 4)
        self.assertEqual(summary["scored_pair_count"], 4)
        self.assertEqual(summary["next_integer_pair_count"], 3)
        self.assertEqual(summary["unit_step_pair_count"], 3)
        self.assertAlmostEqual(peaks[2]["u_spacing"], 1)
        self.assertEqual(peaks[-1]["u_next_integer_match"], 0)
        outside = [{"arrival_time": 1.250001}]
        score_emergence_coordinates(outside, 1)
        self.assertEqual(outside[0]["u_match"], 0)
        self.assertEqual(score_emergence_coordinates([], 1)["peak_match_fraction"], "")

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

    def test_folding_mirror_and_two_mode_evolution(self):
        x, first, second = 0.25, 0.5 + 0j, -1.5 + 0j
        folded, output = folding_field(x, first, second, offset=0.3)
        self.assertAlmostEqual(folded, (PHI * x) % 1)
        field = lambda u: first * cmath.exp(2j * math.pi * u) + second * cmath.exp(-2j * math.pi * u)
        self.assertAlmostEqual(abs(output - (field(folded) + 0.3 - field(-folded))), 0)
        rows = [r for r in simulate_emergence(generations=2) if r["sample_kind"] == "event"]
        self.assertEqual("".join(row["interval"] for row in rows), "ABA")
        self.assertAlmostEqual(rows[1]["arrival_time"], 1 + PHI)
        self.assertAlmostEqual(rows[0]["mode_1_amplitude"], 1 - 0.5 * math.exp(-0.1))
        self.assertAlmostEqual(rows[0]["mode_2_amplitude"], 1 + 0.5 * math.exp(-0.1))
        expected_phase = 2 * math.pi / PHI * (1 - 1 / PHI)
        self.assertAlmostEqual(rows[0]["phase_lock_residual_rad"], expected_phase)
        self.assertTrue(all(0 <= row["normalized_interference"] <= 1 + 1e-14 for row in rows))

    def test_emergence_peaks_and_matching_do_not_set_peak_times(self):
        all_rows = simulate_emergence()
        rows = [row for row in all_rows if row["sample_kind"] == "event"]
        peaks = [row for row in rows if row["is_escape_peak"]]
        self.assertEqual(len(rows), 144)
        self.assertEqual(len(peaks), 37)
        self.assertEqual(rows[0]["matched_peak_count"], 0)
        targets = {value for value in fibonacci_intervals(20)
                   if value <= rows[-1]["arrival_time"]}
        self.assertTrue(all(abs(row["arrival_time"] - target) > 0.25
                            for row in rows[1:-1] for target in targets))
        for i, row in enumerate(rows):
            if row["is_escape_peak"]:
                self.assertGreater(row["normalized_interference"], rows[i-1]["normalized_interference"])
                self.assertGreater(row["normalized_interference"], rows[i+1]["normalized_interference"])
                self.assertGreaterEqual(row["normalized_interference"], 0.8)
                self.assertAlmostEqual(row["fibonacci_residual"],
                                       row["arrival_time"] - row["nearest_fibonacci_time"])
                self.assertAlmostEqual(abs(row["fibonacci_residual"]),
                                       min(abs(row["arrival_time"] - target)
                                           for target in targets))
                self.assertEqual(row["fibonacci_match"],
                                 int(abs(row["fibonacci_residual"]) <= 0.25))
        self.assertEqual(rows[0]["matched_peak_count"],
                         sum(row["fibonacci_match"] for row in peaks))
        continuous = [row for row in all_rows if row["sample_kind"] == "continuous_peak"]
        self.assertEqual(rows[0]["continuous_peak_count"], len(continuous))
        for row in continuous:
            self.assertGreaterEqual(row["normalized_interference"], 0.8)
            self.assertAlmostEqual(abs(row["fibonacci_residual"]),
                                   min(abs(row["arrival_time"] - target) for target in targets))
            self.assertEqual(row["fibonacci_match"], int(abs(row["fibonacci_residual"]) <= 0.25))
            self.assertAlmostEqual(row["u_exact"],
                                   exact_fibonacci_coordinate(row["arrival_time"], 1))
            self.assertAlmostEqual(row["u_residual"], row["u_exact"] - round(row["u_exact"]))
            self.assertEqual(row["u_match"], int(abs(row["u_residual"]) <= 0.25))
        self.assertEqual(rows[0]["continuous_matched_peak_count"],
                         sum(row["fibonacci_match"] for row in continuous))
        self.assertEqual(rows[0]["continuous_u_matched_peak_count"],
                         sum(row["u_match"] for row in continuous))
        scaled = simulate_emergence(tau_0=2)
        for one, two in zip(all_rows, scaled):
            self.assertAlmostEqual(two["arrival_time"], 2 * one["arrival_time"])
            self.assertEqual(one["is_escape_peak"], two["is_escape_peak"])
            self.assertEqual(one["fibonacci_match"], two["fibonacci_match"])
            self.assertEqual(one["u_match"], two["u_match"])
            if one["u_exact"] != "":
                self.assertAlmostEqual(one["u_exact"], two["u_exact"])
        self.assertEqual(simulate_emergence(generations=1)[0]["peak_match_fraction"], "")
        self.assertAlmostEqual(simulate_emergence(generations=2, damping=0)[-1]["mode_1_amplitude"], 0.5)
        self.assertTrue(all(math.isfinite(row["mode_1_amplitude"])
                            for row in simulate_emergence(generations=2, damping=-1000)))

    def test_emergence_cli_and_invalid_inputs(self):
        script = Path(__file__).with_name("simulation.py")
        with tempfile.TemporaryDirectory() as directory:
            subprocess.run([sys.executable, str(script), "--mode", "emergence"],
                           cwd=directory, check=True, capture_output=True, text=True)
            with (Path(directory) / "results" / "emergence_results.csv").open(newline="") as stream:
                rows = list(csv.DictReader(stream))
            events = [row for row in rows if row["sample_kind"] == "event"]
            self.assertEqual(len(events), 144)
            self.assertIn("continuous_u_matched_peak_count", rows[0])
            self.assertIn("u_spacing_residual", rows[0])
            self.assertEqual(rows[0]["peak_count"], str(sum(row["is_escape_peak"] == "1"
                                                             for row in events)))
            alternate = Path(directory) / "alternate.csv"
            subprocess.run([sys.executable, str(script), "--mode", "emergence",
                            "--steps", "2", "--csv", str(alternate)],
                           cwd=directory, check=True, capture_output=True, text=True)
            with alternate.open(newline="") as stream:
                self.assertEqual(sum(row["sample_kind"] == "event"
                                     for row in csv.DictReader(stream)), 3)
            for arguments in (("--steps", "0"), ("--steps", "17"), ("--tau-0", "nan"),
                              ("--tau-0", "0"), ("--damping", "0.1"),
                              ("--damping", "nan"), ("--nonlinear-coupling", "-1"),
                              ("--nonlinear-coupling", "nan"),
                              ("--nonlinear-coupling", "5"), ("--emergence-step", "0")):
                result = subprocess.run([sys.executable, str(script), "--mode", "emergence",
                                         *arguments], cwd=directory, capture_output=True, text=True)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn("error:", result.stderr)

    def test_coupled_dimer_conservation_and_resolution(self):
        initial = [0.5 + 0j, -1.5 + 0j]
        evolved = evolve_coupled_modes(initial, 1.0, 0.0, 0.5, 0.7)
        self.assertAlmostEqual(sum(abs(v)**2 for v in initial),
                               sum(abs(v)**2 for v in evolved), places=11)
        uncoupled = evolve_coupled_modes(initial, 1.0, 0.0, 0.5, 0.0)
        self.assertAlmostEqual(abs(uncoupled[0]), abs(initial[0]), places=11)
        self.assertNotAlmostEqual(abs(evolved[0]), abs(initial[0]), places=3)
        coarse = simulate_emergence(coupling=0.5, max_step=0.02)
        fine = simulate_emergence(coupling=0.5, max_step=0.01)
        baseline = simulate_emergence()
        for key in ("peak_count", "matched_peak_count", "continuous_peak_count",
                    "continuous_matched_peak_count"):
            self.assertEqual(coarse[0][key], fine[0][key])
        self.assertNotAlmostEqual(coarse[20]["phase_lock_residual_rad"],
                                  baseline[20]["phase_lock_residual_rad"], places=3)
        self.assertEqual(coarse[0]["matched_peak_count"], 0)

    def test_sweep_covers_fixed_couplings_and_phases(self):
        rows = emergence_runs(3, 1.0, -0.1, sweep=True)
        groups = {(row["nonlinear_coupling"], row["initial_phase_offset_rad"])
                  for row in rows}
        self.assertEqual(groups, {(g, phase) for g in (0, 0.25, 0.5, 1, 2)
                                  for phase in (0, math.pi / 2, math.pi, 3 * math.pi / 2)})
        for coupling, phase in groups:
            group = [r for r in rows if r["nonlinear_coupling"] == coupling
                     and r["initial_phase_offset_rad"] == phase]
            for kind, prefix in (("event", "event_u_"),
                                 ("continuous_peak", "continuous_u_")):
                peaks = [r for r in group if r["sample_kind"] == kind and r["is_escape_peak"]]
                eligible = [r for r in peaks if r["u_exact"] != ""]
                self.assertEqual(group[0][prefix + "scored_peak_count"], len(eligible))
                self.assertEqual(group[0][prefix + "matched_peak_count"],
                                 sum(r["u_match"] for r in eligible))
                self.assertEqual(group[0][prefix + "next_integer_pair_count"],
                                 sum(r["u_next_integer_match"]
                                     for r in eligible if r["u_next_integer_match"] != ""))
        comparison = emergence_runs(3, 1.0, -0.1, coupling=0.5)
        self.assertEqual({row["nonlinear_coupling"] for row in comparison}, {0, 0.5})
        early = simulate_emergence(coupling=2, initial_phase=3 * math.pi / 2)
        excluded = [row for row in early if row["sample_kind"] == "continuous_peak"
                    and row["arrival_time"] < 1]
        self.assertTrue(excluded)
        self.assertTrue(all(row["u_exact"] == "" and row["u_match"] == "" for row in excluded))
        self.assertEqual(early[0]["continuous_peak_count"] -
                         early[0]["continuous_u_scored_peak_count"], len(excluded))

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

    def test_scattering_zero_coupling_is_exact_single_barrier_limit(self):
        points = (-8.0, -2.0, 0.0, 3.0, 8.0, 15.0)
        potential_with_word = scattering_potential(
            points, mass=1, chi=0.4, l_ang=2, generation=3, coupling=0,
        )
        potential_without_barriers = [
            schwarzschild_scalar_potential(point, mass=1, l_ang=2)
            for point in points
        ]
        self.assertEqual(potential_with_word, potential_without_barriers)

    def test_scattering_closed_boundary_discrete_energy_conservation(self):
        result = closed_wave_energy_check(points=81, steps=120, dx=0.2, dt=0.08)
        self.assertGreater(result["initial_energy"], 0)
        self.assertLess(result["relative_drift"], 1e-10)

    def test_scattering_controls_match_barrier_count_and_optical_length(self):
        layouts = scattering_layouts(5, 1.0, PHI, 1.7, 4.0, seed=31, shuffles=4)
        counts = {layout["barrier_count"] for layout in layouts}
        lengths = [layout["optical_length"] for layout in layouts]
        self.assertEqual(len(counts), 1)
        self.assertTrue(all(math.isclose(length, lengths[0], rel_tol=1e-14)
                            for length in lengths))
        self.assertEqual(sorted(layouts[2]["gaps"]), sorted(layouts[0]["gaps"]))
        self.assertNotEqual(layouts[2]["gaps"], layouts[0]["gaps"])

    def test_scattering_full_spacing_sequence_and_ratios(self):
        peaks = [1.0, 3.0, 7.0, 15.0]
        spacings = _spacing_values(peaks)
        self.assertEqual(spacings, [2.0, 4.0, 8.0])
        self.assertEqual(_spacing_ratios(spacings), [2.0, 2.0])
        self.assertEqual(_normalized_sequence_distance(spacings, [2.0, 4.0, 8.0]), 0.0)
        self.assertGreater(_normalized_sequence_distance(spacings, [2.0, 4.0]), 0.0)

    def test_scattering_verdict_keeps_unconverged_distinct_from_falsified(self):
        converged = [{"peak_set_converged": True}]
        unresolved = [{"peak_set_converged": False}]
        nondistinguishing = [{
            "normalized_sequence_distance": 0.01,
            "numerical_sequence_tolerance": 0.02,
        }]
        distinguishing = [{
            "normalized_sequence_distance": 0.1,
            "numerical_sequence_tolerance": 0.02,
        }]
        self.assertEqual(_scattering_verdict(unresolved, nondistinguishing), "UNCONVERGED")
        self.assertEqual(_scattering_verdict(converged, nondistinguishing),
                         "FALSIFIED_IN_TESTED_PARAMETER_RANGE")
        self.assertEqual(_scattering_verdict(converged, distinguishing),
                         "SEPARATED_IN_TESTED_PARAMETER_RANGE")

    def test_scattering_peak_set_convergence_requires_finest_counts_and_times(self):
        def level(dx, dt, peaks):
            return {"dx": dx, "dt": dt, "peak_times": peaks,
                    "peak_count": len(peaks)}

        converged = [
            level(0.4, 0.18, [1.0, 2.0]),
            level(0.2, 0.09, [1.1, 2.1]),
            level(0.1, 0.045, [1.15, 2.15]),
        ]
        shift, tolerance, passed = _peak_set_convergence(converged)
        self.assertAlmostEqual(shift, 0.05)
        self.assertEqual(tolerance, 0.09)
        self.assertTrue(passed)

        count_mismatch = converged[:2] + [level(0.1, 0.045, [1.15])]
        self.assertEqual(_peak_set_convergence(count_mismatch)[2], False)
        time_mismatch = converged[:2] + [level(0.1, 0.045, [1.3, 2.3])]
        self.assertEqual(_peak_set_convergence(time_mismatch)[2], False)

    def test_scattering_smoothed_squared_flux_is_nonnegative_and_grid_consistent(self):
        peak_centers = (2.0, 5.0, 9.0)

        def sampled(dt):
            count = round(12 / dt) + 1
            times = [index * dt for index in range(count)]
            flux = [
                sum(math.exp(-((time - center) / 0.3) ** 2) for center in peak_centers)
                * (1 + 0.1 * math.cos(2 * math.pi * 8 * time))
                for time in times
            ]
            envelope = _smooth_flux_envelope(times, flux, smoothing_width=0.5)
            return times, envelope, _flux_peaks(times, flux, smoothing_width=0.5)

        coarse = sampled(0.08)
        fine = sampled(0.04)
        finest = sampled(0.02)
        self.assertTrue(all(value >= 0 for value in coarse[1] + fine[1] + finest[1]))
        self.assertEqual([len(coarse[2]), len(fine[2]), len(finest[2])], [3, 3, 3])
        self.assertLessEqual(
            max(abs(a - b) for a, b in zip(fine[2], finest[2])),
            2 * 0.02,
        )

    def test_scattering_fixed_sweep_output_schema(self):
        results = scattering_parameter_sweep(
            generation=2, dx=0.15, duration=12, packet_width=1.0,
            shuffles=1, seed=31,
        )
        self.assertEqual(len(results), 4)
        expected_pairs = {(0.25, 0.6), (0.25, 0.9), (1.0, 0.6), (1.0, 0.9)}
        actual_pairs = set()
        for result in results:
            point = result["sweep_point"]
            actual_pairs.add((point["coupling"], point["l_b"]))
            rows = scattering_rows(result, point)
            self.assertTrue(rows)
            self.assertTrue(all(row["lambda"] == point["coupling"] and
                                row["l_b"] == point["l_b"] for row in rows))
            runs = [row for row in rows if row["record_type"] == "run"]
            comparisons = [row for row in rows if row["record_type"] == "comparison"]
            self.assertEqual(len(runs), 3)
            self.assertEqual(len(comparisons), 2)
            for row in runs:
                self.assertIn("peak_counts_dx_dx2_dx4", row)
                self.assertIn("spacing_sequence_dx4", row)
                self.assertIn("spacing_ratios_dx4", row)
                self.assertIn("ratio_phi_rmse_dx4", row)
                self.assertIn("verdict", row)
            for row in comparisons:
                self.assertIn("normalized_sequence_distance", row)
        self.assertEqual(actual_pairs, expected_pairs)

    def test_scattering_cli_runs_on_small_grid_and_reports_verdict(self):
        script = Path(__file__).with_name("simulation.py")
        result = subprocess.run(
            [sys.executable, str(script), "--mode", "scattering", "--n", "2",
             "--shuffles", "1", "--scatter-dx", "0.16",
             "--scatter-duration", "12", "--packet-width", "1.0", "--sweep"],
            check=True, capture_output=True, text=True,
        )
        rows = list(csv.DictReader(io.StringIO(result.stdout)))
        run_rows = [row for row in rows if row["record_type"] == "run"]
        self.assertTrue(any(row["record_type"] == "comparison" for row in rows))
        self.assertEqual({(float(row["lambda"]), float(row["l_b"])) for row in run_rows},
                         {(0.25, 0.6), (0.25, 0.9), (1.0, 0.6), (1.0, 0.9)})
        self.assertEqual(run_rows[0]["peak_counts_dx_dx2_dx4"].count(";"), 2)
        self.assertIn("spacing_sequence_dx4", run_rows[0])
        self.assertIn("spacing_ratios_dx4", run_rows[0])
        self.assertIn("fine_to_finest_spacing_distance", run_rows[0])
        self.assertEqual(len({row["verdict"] for row in rows}), 1)
        self.assertIn(rows[0]["verdict"], {
            "UNCONVERGED",
            "FALSIFIED_IN_TESTED_PARAMETER_RANGE",
            "SEPARATED_IN_TESTED_PARAMETER_RANGE",
        })
        self.assertTrue(all(row["barrier_count"] == run_rows[0]["barrier_count"]
                            for row in run_rows))
        for row in run_rows:
            dx_levels = [float(value) for value in row["dx_levels"].split(";")]
            dt_levels = [float(value) for value in row["dt_levels"].split(";")]
            self.assertEqual(dx_levels[1:], [dx_levels[0] / 2, dx_levels[0] / 4])
            self.assertTrue(all(dt <= 0.5 * dx for dx, dt in zip(dx_levels, dt_levels)))
            self.assertLessEqual(dx_levels[-1], 0.5 / 12)

    def test_transfer_matrix_unitarity_for_real_compact_barrier(self):
        result = transfer_transmission([0.2, 0.8, 1.1, 0.8, 0.2], 0.1, 0.9)
        self.assertAlmostEqual(
            result["transmission_probability"] + result["reflection_probability"],
            1.0,
            places=12,
        )
        self.assertLess(result["unitarity_residual"], 1e-12)

    def test_transfer_matrix_free_space_identity(self):
        result = transfer_transmission([0.0] * 50, 0.1, 0.7)
        self.assertAlmostEqual(result["transmission_probability"], 1.0, places=12)
        self.assertAlmostEqual(result["reflection_probability"], 0.0, places=12)

    def test_mirror_symmetrized_potential_commutes_with_reflection(self):
        layouts = scattering_layouts(3, 1.0, PHI, 1.7, 0.0, shuffles=1)
        mirrored = _mirror_symmetrize_layout(layouts[0], 0.0)
        grid = [-10 + 0.1 * index for index in range(201)]
        from simulation import _spectrum_barrier_values
        potential = _spectrum_barrier_values(mirrored["positions"], grid, 0.5, 1.0)
        self.assertLess(_mirror_commutator_residual(potential), 1e-12)

    def test_spectrum_verdict_integrity(self):
        converged = [{"refinement_max_log10_difference": 0.01}]
        unconverged = [{"refinement_max_log10_difference": 0.2}]
        comparisons = [
            {"normalized_log_curve_distance": 0.3, "numerical_distance_tolerance": 0.1},
            {"normalized_log_curve_distance": 0.4, "numerical_distance_tolerance": 0.2},
        ]
        self.assertEqual(_spectrum_verdict(unconverged, comparisons, 0.05), "UNCONVERGED")
        self.assertEqual(_spectrum_verdict(converged, comparisons, 0.05),
                         "SEPARATED_IN_TESTED_PARAMETER_RANGE")
        comparisons[1]["normalized_log_curve_distance"] = 0.1
        self.assertEqual(_spectrum_verdict(converged, comparisons, 0.05),
                         "FALSIFIED_IN_TESTED_PARAMETER_RANGE")

    def test_spectrum_mode_reports_all_layouts_and_metrics(self):
        script = Path(__file__).with_name("simulation.py")
        result = subprocess.run(
            [sys.executable, str(script), "--mode", "spectrum",
             "--scatter-generation", "2", "--shuffles", "1",
             "--spectrum-dx", "0.1"],
            check=True, capture_output=True, text=True,
        )
        rows = list(csv.DictReader(io.StringIO(result.stdout)))
        spectra = [row for row in rows if row["record_type"] == "spectrum"]
        comparisons = [row for row in rows if row["record_type"] == "control_comparison"]
        self.assertEqual(len(spectra), 6)
        self.assertEqual(len(comparisons), 4)
        self.assertEqual(len({row["verdict"] for row in rows}), 1)
        for row in spectra:
            self.assertIn("seed", row)
            self.assertIn("unitarity_max_residual", row)
            self.assertIn("refinement_max_log10_difference", row)
            self.assertIn("refinement_normalized_curve_distance", row)
            self.assertIn("gap_fraction_below_0.1", row)
            self.assertIn("gap_fraction_below_0.01", row)
            self.assertIn("eigenvalue_min_dx2", row)
        for row in comparisons:
            self.assertIn("seed", row)
            self.assertIn("normalized_log_curve_distance", row)
            self.assertIn("numerical_distance_tolerance", row)
        self.assertTrue(all(float(row["unitarity_max_residual"]) < 1e-10
                            for row in spectra))
        self.assertTrue(all(float(row["eigenvalue_min_dx2"]) >= 0
                            for row in spectra))
        self.assertTrue(all(float(row["mirror_commutator_residual"]) < 1e-10
                            for row in spectra if row["mirror_symmetrized"] == "True"))

    def test_spectrum_configurable_dx_and_seeded_shuffle_count(self):
        result = spectrum_runs(
            generation=4, dx=0.1, shuffles=2, shuffle_seed_start=0,
        )
        reports = result["reports"]
        self.assertEqual(len(reports), 8)
        self.assertEqual(
            {report["base_arrangement"] for report in reports},
            {"fibonacci", "periodic", "shuffled_seed_0", "shuffled_seed_1"},
        )
        self.assertTrue(all(math.isclose(report["resolutions"][0]["dx"], 0.1,
                                         rel_tol=0, abs_tol=1e-15)
                            for report in reports))
        self.assertTrue(all(math.isclose(report["resolutions"][1]["dx"], 0.05,
                                         rel_tol=0, abs_tol=1e-15)
                            for report in reports))

    def test_spectrum_gauss_quadrature_unitarity_and_free_space(self):
        dx = 0.1
        midpoints = [-1 + (index + 0.5) * dx for index in range(20)]
        free = _spectrum_gauss_subcell_potentials([], midpoints, dx, 0.5, 1.0)
        self.assertTrue(all(value == 0 for value in free))
        free_result = transfer_matrix_transmission(free, dx / 2, 0.7)
        self.assertAlmostEqual(free_result["transmission_probability"], 1.0, places=12)
        self.assertAlmostEqual(free_result["reflection_probability"], 0.0, places=12)

        barrier = _spectrum_gauss_subcell_potentials([0.0], midpoints, dx, 0.5, 1.0)
        result = transfer_matrix_transmission(barrier, dx / 2, 0.9)
        self.assertLess(result["unitarity_residual"], 1e-12)

    def test_spectrum_gauss_quadrature_refinement_drops_below_threshold(self):
        positions = [0.0]
        width = 0.5
        frequencies = (0.7, 1.0, 1.4, 2.0, 3.0)
        curves = {"midpoint": [], "gauss": []}
        for dx in (0.2, 0.1):
            count = round(20 / dx)
            midpoints = [-10 + (index + 0.5) * dx for index in range(count)]
            midpoint_values = _spectrum_barrier_values(
                positions, midpoints, width, 1.0)
            gauss_values = _spectrum_gauss_subcell_potentials(
                positions, midpoints, dx, width, 1.0)
            for name, values, cell_width in (
                    ("midpoint", midpoint_values, dx),
                    ("gauss", gauss_values, dx / 2)):
                solver = (transfer_transmission if name == "midpoint"
                          else transfer_matrix_transmission)
                curves[name].append([
                    math.log10(max(
                        solver(values, cell_width, omega)[
                            "transmission_probability"], 1e-300))
                    for omega in frequencies
                ])
        midpoint_error = max(abs(a - b) for a, b in zip(*curves["midpoint"]))
        gauss_error = max(abs(a - b) for a, b in zip(*curves["gauss"]))
        self.assertLess(gauss_error, midpoint_error)
        self.assertLess(gauss_error, 0.05)
        full_result = spectrum_runs(
            generation=4, coupling=1.0, l_b=0.5, dx=0.025, shuffles=0,
        )
        self.assertTrue(all(
            report["refinement_max_log10_difference"] < 0.05
            for report in full_result["reports"]
        ))

    def test_spectrum_shuffles_exclude_fibonacci_and_reversal(self):
        tau_kerr = 1 + math.sqrt(1 - 0.5 ** 2)
        layouts = _spectrum_layouts(4, 1.0, PHI, tau_kerr, 5.0, 0, 20)
        fib = layouts[0]["letters"]
        fib_key = min(fib, fib[::-1])
        shuffled = layouts[2:]
        keys = [min(row["letters"], row["letters"][::-1]) for row in shuffled]
        self.assertEqual(len(shuffled), 20)
        self.assertEqual(len(set(keys)), 20)
        self.assertNotIn(fib_key, keys)
        self.assertEqual(len({row["seed"] for row in shuffled}), 20)


if __name__ == "__main__":
    unittest.main()
