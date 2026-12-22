import csv
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np

import injection_test as injection
import fibonacci_time_warp as warp


class InjectionTests(unittest.TestCase):
    def test_run_trial_uses_detector_gps_for_ringdown_subtraction(self):
        class FakeSeries:
            def bandpass(self, *_args, **_kwargs):
                return self

        with patch.object(injection, "TimeSeries", return_value=FakeSeries()), \
                patch.object(injection, "injection_waveform", return_value=np.zeros(4)), \
                patch.object(warp, "subtract_ringdown", side_effect=lambda strain, _gps: strain) as subtract, \
                patch.object(warp, "scan_windows", return_value=(
                    None, None, np.zeros((1, 2)), np.zeros((1, 2, 2))
                )), \
                patch.object(injection, "coherent_harmonic_comparison",
                              return_value=(None, None, None)):
            injection.run_trial(
                {"H1": np.zeros(4), "L1": np.zeros(4)}, False, np.zeros(2)
            )

        self.assertEqual(
            [call.args[1] for call in subtract.call_args_list],
            [warp.MERGER_GPS["H1"], warp.MERGER_GPS["L1"]],
        )

    def test_suite_ranks_against_independent_end_to_end_nulls(self):
        def result(z):
            return (np.array([0., 1.]), 1,
                    {"z": z, "p": .01, "on": np.zeros(2),
                     "background_count": 20, "broadband_bins": 2})

        calls = [result(z) for z in (.1, .2, .3, .15, .25)]
        with patch.object(injection, "SAMPLE_RATE", 1), \
                patch.object(injection, "echo_template", return_value=np.zeros(4)), \
                patch.object(injection, "run_trial", side_effect=calls) as run:
            _, _, output = injection.run_suite(1, seed=7, calibration_trials=3)
        self.assertEqual([call.args[1] for call in run.call_args_list],
                         [False, False, False, False, True])
        self.assertEqual(output["null"][0]["p"], .75)
        self.assertEqual(output["echo"][0]["p"], .5)
        self.assertEqual(output["null"][0]["calibration_count"], 3)
        np.testing.assert_array_equal(run.call_args_list[3].args[0]["H1"],
                                      run.call_args_list[4].args[0]["H1"])
        self.assertFalse(np.array_equal(run.call_args_list[0].args[0]["H1"],
                                        run.call_args_list[3].args[0]["H1"]))

    def test_vetoed_evaluation_counts_as_a_non_detection(self):
        result = (np.array([0., 1.]), 1,
                  {"z": .2, "p": .01, "on": np.zeros(2),
                   "background_count": 20, "broadband_bins": 2})
        calls = [result, result, warp.GlitchVetoError("veto"), result, result, result]
        with patch.object(injection, "SAMPLE_RATE", 1), \
                patch.object(injection, "echo_template", return_value=np.zeros(4)), \
                patch.object(injection, "run_trial", side_effect=calls):
            _, _, output = injection.run_suite(2, seed=7, calibration_trials=2)
        vetoed = output["null"][0]
        self.assertTrue(vetoed["vetoed"])
        self.assertEqual(vetoed["p"], 1.)
        self.assertTrue(np.isnan(vetoed["z"]))
        self.assertTrue(np.all(np.isnan(vetoed["spectrum"])))

    def test_waveform_has_causal_ringdown_and_optional_echo(self):
        times = np.array([-0.01, 0.0, 0.04, 0.08])
        null = injection.injection_waveform(times, False)
        echo = injection.injection_waveform(times, True)
        self.assertEqual(null[0], 0)
        self.assertEqual(echo[0], 0)
        self.assertAlmostEqual(null[1], injection.RINGDOWN_AMPLITUDE)
        self.assertGreater(np.max(np.abs(echo - null)), 0.001)

    def test_real_pipeline_is_reproducible_and_returns_empirical_statistics(self):
        first = injection.run_suite(1, seed=7, calibration_trials=2)
        second = injection.run_suite(1, seed=7, calibration_trials=2)
        np.testing.assert_array_equal(first[0], second[0])
        self.assertEqual(first[1], np.argmin(np.abs(first[0] - 1)))
        for condition in ("null", "echo"):
            result = first[2][condition][0]
            self.assertEqual(result["p"], second[2][condition][0]["p"])
            np.testing.assert_array_equal(result["spectrum"],
                                          second[2][condition][0]["spectrum"])
            self.assertGreaterEqual(result["p"], 1 / (warp.BACKGROUND_COUNT + 1))
            self.assertLessEqual(result["p"], 1)
            self.assertGreaterEqual(result["broadband_bins"], 6)

    def test_broadband_uses_inverse_psd_and_template_phasing(self):
        rng = np.random.default_rng(108)
        size = 1000
        times = np.arange(size) * warp.DU
        tones = 0.2 * np.array([np.cos(2 * np.pi * k * times) for k in (1, 2, 3)])
        on_h1 = tones.sum(axis=0)
        # A different delay supports each harmonic; the score must not pick all three.
        on_l1 = -tones
        background_h1 = rng.normal(size=(30, size))
        background_l1 = rng.normal(size=(3, 30, size))
        frequencies, _, result = injection.coherent_harmonic_comparison(
            on_h1, on_l1, background_h1, background_l1, on_h1, psd_windows=10)
        indices = np.flatnonzero((frequencies >= 0.2) & (frequencies <= 1.5))
        _, psd_h1 = warp.power_spectrum(background_h1[:10])
        _, psd_l1 = warp.power_spectrum(background_l1[1, :10])
        def transform(x):
            return np.fft.rfft((x - np.mean(x)) * np.hanning(size))[indices]
        template_fft = transform(on_h1)
        h1_weight = np.conj(template_fft) / psd_h1.mean(axis=0)[indices]
        l1_weight = np.conj(template_fft) / psd_l1.mean(axis=0)[indices]
        h1_weight /= np.sqrt(np.sum(abs(template_fft)**2 / psd_h1.mean(axis=0)[indices]))
        l1_weight /= np.sqrt(np.sum(abs(template_fft)**2 / psd_l1.mean(axis=0)[indices]))
        scores = []
        for delayed in on_l1:
            scores.append(-np.real((transform(on_h1) @ h1_weight)
                                   * np.conj(transform(delayed) @ l1_weight)))
        self.assertAlmostEqual(result["on_score"], max(scores))
        self.assertEqual(result["p"], (1 + np.count_nonzero(
            result["null_scores"] >= result["on_score"])) / (result["background_count"] + 1))
        self.assertLessEqual(result["background_count"], 20)
        with self.assertRaises(ValueError):
            injection.coherent_harmonic_comparison(
                on_h1, on_l1, background_h1, background_l1, on_h1, psd_windows=29)

    def test_injection_veto_is_symmetric(self):
        rng = np.random.default_rng(12)
        h1 = rng.normal(size=400)
        l1 = rng.normal(size=(2, 400))
        bg_h1 = rng.normal(size=(50, 400))
        bg_l1 = rng.normal(size=(2, 50, 400))
        bg_l1[1, 12] *= 100
        _, _, result = injection.coherent_harmonic_comparison(
            h1, l1, bg_h1, bg_l1, h1, psd_windows=10)
        self.assertLess(result["background_count"], 40)
        l1[1] *= 100
        with self.assertRaises(warp.GlitchVetoError):
            injection.coherent_harmonic_comparison(
                h1, l1, bg_h1, bg_l1, h1, psd_windows=10)
        with self.assertRaises(warp.GlitchVetoError):
            injection.coherent_harmonic_comparison(
                100 * h1, l1 / np.array([1., 100.])[:, None],
                bg_h1, bg_l1, h1, psd_windows=10)

    def test_matched_filter_responds_to_relative_phase_across_bins(self):
        rng = np.random.default_rng(44)
        t = np.arange(1000) * warp.DU
        first = .2 * np.cos(2 * np.pi * .4 * t)
        second = .2 * np.cos(2 * np.pi * 1.2 * t)
        template = first + second
        bg_h1 = rng.normal(size=(50, t.size))
        bg_l1 = rng.normal(size=(1, 50, t.size))
        _, _, coherent = injection.coherent_harmonic_comparison(
            template, -template[None, :], bg_h1, bg_l1, template, psd_windows=20)
        scrambled = first - second
        _, _, incoherent = injection.coherent_harmonic_comparison(
            scrambled, -scrambled[None, :], bg_h1, bg_l1, template, psd_windows=20)
        self.assertGreater(coherent["on_score"], incoherent["on_score"] * 3)

    def test_parity_diagnostic_separates_odd_and_even_templates(self):
        t = np.arange(1000) * warp.DU
        odd = np.cos(2 * np.pi * .4 * t)
        even = np.cos(2 * np.pi * 1.2 * t)
        odd_result = injection.parity_consistency(odd, -odd, odd, even)
        even_result = injection.parity_consistency(even, -even, odd, even)
        self.assertGreater(odd_result["contrast"], .99)
        self.assertLess(even_result["contrast"], -.99)
        with self.assertRaises(ValueError):
            injection.parity_consistency(odd, -odd, odd, np.zeros_like(odd))

    def test_dimer_profile_modulates_echo_and_rejects_mixed_runs(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "dimer.csv"
            fields = ["sample_kind", "nonlinear_coupling", "initial_phase_offset_rad",
                      "damping", "tau_0", "generations", "max_step_tau_0",
                      "arrival_time", "mode_1_amplitude", "phase_lock_residual_rad"]
            rows = [
                ["event", 1, 0, -.1, 2, 12, .02, time, 2, 0]
                for time in (2, 800)
            ]
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(fields)
                writer.writerows(rows)
            profile = injection.load_dimer_profile(path)
            t = np.linspace(0, .2, 1000)
            ring = injection.injection_waveform(t, False)
            standard = injection.injection_waveform(t, True) - ring
            modified = injection.injection_waveform(t, True, profile) - ring
            np.testing.assert_allclose(modified, 2 * standard, atol=1e-14)
            with self.assertRaisesRegex(ValueError, "cover"):
                injection.injection_waveform(t, True,
                                            (profile[0] / 10, profile[1], profile[2]))
            rows[1][1] = 2
            with path.open("w", newline="") as stream:
                writer = csv.writer(stream)
                writer.writerow(fields)
                writer.writerows(rows)
            with self.assertRaisesRegex(ValueError, "exactly one"):
                injection.load_dimer_profile(path)

    def test_summary_and_figure_report_empirical_rates(self):
        frequencies = np.array([0., 1., 2.])
        output = {
            "null": [{"z": 0.0, "p": 0.5, "spectrum": np.zeros(3), "background_count": 500,
                      "broadband_bins": 2}],
            "echo": [{"z": 3.0, "p": 0.01, "spectrum": np.ones(3), "background_count": 499,
                      "broadband_bins": 2}],
        }
        with tempfile.TemporaryDirectory() as directory:
            figure = Path(directory) / "injection.png"
            summary = Path(directory) / "summary.csv"
            rows = injection.save_results(frequencies, 1, output, figure, summary, seed=7)
            self.assertEqual([row["p_le_0_05_count"] for row in rows], [0, 1])
            self.assertTrue(figure.read_bytes().startswith(b"\x89PNG\r\n\x1a\n"))
            with summary.open(newline="") as stream:
                written = list(csv.DictReader(stream))
            self.assertEqual([row["seed"] for row in written], ["7", "7"])
            self.assertEqual([row["min_background_count"] for row in written], ["500", "499"])
            self.assertEqual([row["k_u_band_low"] for row in written], ["0.2", "0.2"])
            self.assertEqual([row["k_u_band_high"] for row in written], ["1.5", "1.5"])


if __name__ == "__main__":
    unittest.main()
