#!/usr/bin/env python3
"""Offline Fibonacci versus linear echo-spacing benchmark; not a detection pipeline."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid
from scipy.stats import gamma as gamma_distribution

from fibonacci_time_warp import (
    exact_fibonacci_coordinate,
    inverse_exact_fibonacci_coordinate,
    kerr_timescale,
)

BLIND_CONFIG_V2 = {
    "version": 2,
    "seed": 496,
    "primary_hypothesis": "Fibonacci-time postulate t_n=F_n*tau_0",
    "linear_role": "head-to-head control only",
    "remnant_spins": [0.67, 0.0],
    "gamma_equals_q": True,
    "gamma": 0.85,
    "terms": 10,
    "nominal_false_alarm_probability": 0.01,
    "time_coincidence_seconds": 0.010,
    "coherent_phase_tolerance_radians": 0.5,
    "minimum_detector_amplitude_ratio": 0.5,
    "minimum_coherent_energy_fraction": 0.8,
    "glitches": {
        "single_detector_log_amplitude_median": 8.0,
        "log_amplitude_sigma": 0.35,
        "near_coincident_delay_sigma_seconds": 0.003,
    },
    "ringdown_mismatch": {
        "frequency_fraction_sigma": 0.02,
        "damping_time_fraction_sigma": 0.10,
        "amplitude_fraction_sigma": 0.10,
        "phase_sigma_radians": 0.10,
        "frequency_hz": 250.0,
        "damping_time_seconds": 0.004,
        "amplitude": 5.0,
        "network_snr_scale": 20.0,
    },
    "colored_noise": {
        "frequency_bins": 64,
        "psd_low_frequency_hz": 0.1,
        "psd_power": 4,
        "whitening": "ideal inverse-square-root PSD",
    },
}
BLIND_CONFIG = BLIND_CONFIG_V2

BLIND_CONFIG_V3 = {
    **BLIND_CONFIG_V2,
    "version": 3,
    "waveform_consistency": {
        "reduced_complex_chi2_null_tail_probability": 0.01,
        "cross_detector_fitted_phase_max_radians": 0.8,
        "fitted_amplitude_ratio_min": 0.25,
        "fitted_amplitude_ratio_max": 4.0,
        "veto_template": "detected spacing hypothesis; Fibonacci is primary",
    },
    "glitches": {
        **BLIND_CONFIG_V2["glitches"],
        "near_coincident_pulse_index": "same randomized pulse window in H1 and L1",
        "single_pulse_injection": True,
    },
}


def arrivals(count, spacing):
    if count < 1:
        raise ValueError("count must be positive")
    if spacing == "linear":
        return np.arange(1, count + 1, dtype=float)
    if spacing != "fibonacci":
        raise ValueError("spacing must be fibonacci or linear")
    values = [1, 1]
    while len(values) < count:
        values.append(values[-1] + values[-2])
    return np.asarray(values[:count], dtype=float)


def envelope(t, tau, sigma, gamma, count, spacing):
    if tau <= 0 or sigma <= 0 or not 0 < gamma < 1:
        raise ValueError("require tau, sigma > 0 and 0 < gamma < 1")
    times = arrivals(count, spacing) * tau
    weights = gamma ** np.arange(1, count + 1)
    return np.exp(-((np.asarray(t)[..., None] - times) / sigma) ** 2) @ weights


def fourier(omega, tau, sigma, gamma, count, spacing):
    if tau <= 0 or sigma <= 0 or not 0 < gamma < 1:
        raise ValueError("require tau, sigma > 0 and 0 < gamma < 1")
    omega = np.asarray(omega)
    times = arrivals(count, spacing) * tau
    weights = gamma ** np.arange(1, count + 1)
    return (np.sqrt(np.pi) * sigma * np.exp(-sigma**2 * omega**2 / 4)
            * (np.exp(-1j * omega[..., None] * times) @ weights))


def truncation_bounds(sigma, gamma, count):
    if sigma <= 0 or not 0 < gamma < 1 or count < 1:
        raise ValueError("invalid truncation parameters")
    tail = gamma ** (count + 1) / (1 - gamma)
    return {"time_supremum": tail, "fourier_supremum": np.sqrt(np.pi) * sigma * tail}


def spectral_fraction(tau, sigma, gamma, count, spacing):
    # The ruler is the existing exact distinct-Fibonacci-knot coordinate.
    u = np.arange(1.0, 9.0, 1 / 256)
    t = inverse_exact_fibonacci_coordinate(u, tau)
    values = envelope(t, tau, sigma, gamma, count, spacing)
    power = np.abs(np.fft.rfft(values - values.mean())) ** 2
    frequency = np.fft.rfftfreq(len(u), d=1 / 256)
    band = (frequency >= .875) & (frequency <= 1.125)
    return float(power[band].sum() / power[1:].sum())


def _complex_colored_noise(rng, count):
    """Draw colored frequency-domain noise and apply the locked ideal whitening."""
    settings = BLIND_CONFIG["colored_noise"]
    frequencies = np.linspace(0.01, 1.0, settings["frequency_bins"])
    psd = 1 + (settings["psd_low_frequency_hz"] / frequencies) ** settings["psd_power"]
    shape = (count, 2, 2, len(frequencies))
    raw = (rng.standard_normal(shape) + 1j * rng.standard_normal(shape)) / np.sqrt(2)
    colored = raw * np.sqrt(psd)
    whitened = colored / np.sqrt(psd)
    return whitened.sum(axis=-1) / np.sqrt(len(frequencies))


def _exact_template_bank(tau, sigma, gamma, count, samples=2049):
    """Build both pulse templates on the exact piecewise Fibonacci time ruler."""
    maximum_time = max(arrivals(count, "fibonacci")[-1],
                       arrivals(count, "linear")[-1]) * tau
    coordinate_end = exact_fibonacci_coordinate([maximum_time], tau)[0]
    coordinate = np.linspace(1.0, coordinate_end, samples)
    times = inverse_exact_fibonacci_coordinate(coordinate, tau)
    np.testing.assert_allclose(
        exact_fibonacci_coordinate(times, tau), coordinate, rtol=0, atol=1e-10
    )
    templates = np.stack([
        envelope(times, tau, sigma, gamma, count, spacing)
        for spacing in ("fibonacci", "linear")
    ])
    norms = np.sqrt(trapezoid(templates**2, x=times, axis=1))
    return times, coordinate, templates / norms[:, None]


def _ringdown_leakage(rng, count, times, templates, tau):
    """Project subtraction residuals with perturbed ringdown parameters onto echoes."""
    settings = BLIND_CONFIG["ringdown_mismatch"]
    shape = (count, 2)
    frequency = settings["frequency_hz"] * (
        1 + rng.normal(0, settings["frequency_fraction_sigma"], shape)
    )
    damping = settings["damping_time_seconds"] * (
        1 + rng.normal(0, settings["damping_time_fraction_sigma"], shape)
    )
    amplitude = settings["amplitude"] * (
        1 + rng.normal(0, settings["amplitude_fraction_sigma"], shape)
    )
    phase = rng.normal(0, settings["phase_sigma_radians"], shape)
    delta = times - tau
    causal = delta >= 0
    true = np.zeros((count, 2, len(times)))
    subtracted = np.zeros_like(true)
    true[:, :, causal] = (
        settings["amplitude"]
        * np.exp(-delta[causal] / settings["damping_time_seconds"])
        * np.cos(2 * np.pi * settings["frequency_hz"] * delta[causal])
    )
    subtracted[:, :, causal] = (
        amplitude[:, :, None]
        * np.exp(-delta[causal][None, None, :] / damping[:, :, None])
        * np.cos(
            2 * np.pi * frequency[:, :, None] * delta[causal][None, None, :]
            + phase[:, :, None]
        )
    )
    residual = true - subtracted
    true_norm = np.sqrt(trapezoid(true[0, 0] ** 2, x=times))
    template_norm = np.sqrt(trapezoid(templates**2, x=times, axis=1))
    projections = trapezoid(
        residual[:, :, None, :] * templates[None, None, :, :],
        x=times, axis=-1,
    )
    return settings["network_snr_scale"] * projections / (
        true_norm * template_norm[None, None, :]
    )


def _stress_samples(kind, count, rng, tau, times, templates, injected=False):
    z = _complex_colored_noise(rng, count)
    lag = (rng.normal(0, 0.001, count) if injected
           else rng.uniform(-0.5, 0.5, count))
    if kind == "single_detector_glitch":
        rows = np.arange(count)
        detector = rng.integers(0, 2, count)
        template = rng.integers(0, 2, count)
        amplitude = rng.lognormal(
            np.log(BLIND_CONFIG["glitches"]["single_detector_log_amplitude_median"]),
            BLIND_CONFIG["glitches"]["log_amplitude_sigma"], count,
        )
        phase = rng.uniform(-np.pi, np.pi, count)
        z[rows, detector, template] += amplitude * np.exp(1j * phase)
        if not injected:
            lag = rng.uniform(-0.5, 0.5, count)
    elif kind == "near_coincident_glitch":
        settings = BLIND_CONFIG["glitches"]
        amplitude = rng.lognormal(
            np.log(settings["single_detector_log_amplitude_median"]),
            settings["log_amplitude_sigma"], (count, 2),
        )
        phase = rng.uniform(-np.pi, np.pi, (count, 2))
        template = rng.integers(0, 2, count)
        z[np.arange(count), 0, template] += amplitude[:, 0] * np.exp(1j * phase[:, 0])
        z[np.arange(count), 1, template] += amplitude[:, 1] * np.exp(1j * phase[:, 1])
        lag = rng.normal(0, settings["near_coincident_delay_sigma_seconds"], count)
    elif kind == "ringdown_mismatch":
        z += _ringdown_leakage(rng, count, times, templates, tau)
        lag = rng.normal(0, 0.001, count)
    elif kind != "clean":
        raise ValueError(f"unknown stress condition: {kind}")
    return z, lag


def _statistics(z):
    network_by_template = np.abs((z[:, 0, :] + z[:, 1, :]) / np.sqrt(2))
    template_index = np.argmax(network_by_template, axis=1)
    rows = np.arange(len(z))
    detector_h = z[rows, 0, template_index]
    detector_l = z[rows, 1, template_index]
    denominator = np.abs(detector_h) ** 2 + np.abs(detector_l) ** 2
    coherent_fraction = np.divide(
        np.abs(detector_h + detector_l) ** 2, 2 * denominator,
        out=np.zeros_like(denominator, dtype=float), where=denominator > 0,
    )
    amplitude_ratio = np.minimum(np.abs(detector_h), np.abs(detector_l)) / np.maximum(
        np.maximum(np.abs(detector_h), np.abs(detector_l)), 1e-12
    )
    phase_difference = np.abs(np.angle(detector_h * np.conj(detector_l)))
    return {
        "network": network_by_template[rows, template_index],
        "single": np.max(np.abs(z), axis=(1, 2)),
        "template_index": template_index,
        "coherent": (
            (coherent_fraction >= BLIND_CONFIG["minimum_coherent_energy_fraction"])
            & (amplitude_ratio >= BLIND_CONFIG["minimum_detector_amplitude_ratio"])
            & (phase_difference <= BLIND_CONFIG["coherent_phase_tolerance_radians"])
        ),
    }


def _upper_threshold(values, alpha):
    rank = int(np.ceil((1 - alpha) * (len(values) + 1))) - 1
    return float(np.sort(values)[min(max(rank, 0), len(values) - 1)])


def _empirical_rate(detections):
    count = int(np.count_nonzero(detections))
    return {"false_alarms": count, "trials": int(len(detections)),
            "rate": count / len(detections)}


def _stress_benchmark_for_spin(seed, trials, slides, gamma, count, spin):
    """Evaluate false-alarm leakage and power under glitches and ringdown residuals."""
    if not 0 < gamma < 1:
        raise ValueError("gamma must satisfy 0 < gamma < 1")
    if trials < 1 or slides < 100:
        raise ValueError("require positive trials and at least 100 slides")
    rng = np.random.default_rng(seed)
    tau = kerr_timescale(62.0, spin)
    sigma = 0.15 * tau
    times, coordinate, templates = _exact_template_bank(tau, sigma, gamma, count)
    overlap = np.asarray([
        [trapezoid(templates[i] * templates[j], x=times) for j in range(2)]
        for i in range(2)
    ])
    alpha = BLIND_CONFIG["nominal_false_alarm_probability"]
    background = _complex_colored_noise(rng, slides)
    background_stats = _statistics(background)
    network_threshold = _upper_threshold(background_stats["network"], alpha)
    single_threshold = _upper_threshold(background_stats["single"], alpha)
    background_rate = _empirical_rate(background_stats["network"] > network_threshold)
    conditions = ("clean", "single_detector_glitch", "near_coincident_glitch",
                  "ringdown_mismatch")
    false_alarms = []
    power = []
    snrs = (0.0, 2.0, 4.0, 6.0, 8.0)
    for kind in conditions:
        null, null_lag = _stress_samples(
            kind, trials, rng, tau, times, templates, injected=False
        )
        null_stats = _statistics(null)
        coincidence = np.abs(null_lag) <= BLIND_CONFIG["time_coincidence_seconds"]
        post = (
            (null_stats["network"] >= network_threshold)
            & coincidence & null_stats["coherent"]
        )
        false_alarms.append({
            "condition": kind,
            "pre_vetting": _empirical_rate(null_stats["single"] >= single_threshold),
            "after_time_slide_vetting": _empirical_rate(
                (null_stats["network"] >= network_threshold) & coincidence
            ),
            "after_time_and_coherence_vetting": _empirical_rate(post),
            "network_threshold": network_threshold,
            "single_detector_threshold": single_threshold,
            "nominal_alpha": alpha,
            "time_coincidence_seconds": BLIND_CONFIG["time_coincidence_seconds"],
        })
        for injected, truth_index in (("fibonacci", 0), ("linear", 1)):
            for snr in snrs:
                signal, lag = _stress_samples(
                    kind, trials, rng, tau, times, templates, injected=True
                )
                signal += (
                    snr / np.sqrt(2)
                    * overlap[truth_index][None, None, :]
                )
                stats = _statistics(signal)
                signal_post = (
                    (stats["network"] >= network_threshold)
                    & (np.abs(lag) <= BLIND_CONFIG["time_coincidence_seconds"])
                    & stats["coherent"]
                )
                log_lf = snr * signal[:, :, 0].sum(axis=1).real / np.sqrt(2) - 0.5 * snr**2
                log_ll = snr * signal[:, :, 1].sum(axis=1).real / np.sqrt(2) - 0.5 * snr**2
                power.append({
                    "condition": kind, "injected": injected, "network_snr": snr,
                    "trials": trials,
                    "detected_before_vetting": int(np.count_nonzero(
                        stats["single"] >= single_threshold
                    )),
                    "power_before_vetting": float(np.mean(
                        stats["single"] >= single_threshold
                    )),
                    "detected_after_vetting": int(np.count_nonzero(signal_post)),
                    "power_after_vetting": float(np.mean(signal_post)),
                    "mean_logL_fibonacci_minus_linear": float(np.mean(log_lf - log_ll)),
                })
    return {
        "config": {
            **BLIND_CONFIG,
            "seed": seed, "trials": trials, "slides": slides, "gamma": gamma,
            "terms": count, "remnant_spin": spin,
        },
        "ruler": {
            "remnant_spin": spin,
            "coordinate": "exact piecewise-linear u_exact(t) through distinct Fibonacci knots",
            "sampled_coordinate_min": float(coordinate[0]),
            "sampled_coordinate_max": float(coordinate[-1]),
            "time_samples": int(len(times)),
            "coherent_first_two_fibonacci_pulses": bool(
                arrivals(count, "fibonacci")[0] == arrivals(count, "fibonacci")[1] == 1
            ),
            "linear_control_only": True,
        },
        "time_slide_background": {
            "independent_detector_pairs": slides,
            "threshold": network_threshold,
            "nominal_tail_probability": alpha,
            "empirical_tail": background_rate,
            "single_detector_threshold": single_threshold,
            "interpretation": "Synthetic PSD-shaped Gaussian noise, ideally whitened; finite-sample background, not an observational false-alarm calibration.",
        },
        "false_alarm": false_alarms,
        "power": power,
        "limitations": [
            "Glitch populations and ringdown parameter uncertainties are locked synthetic stress assumptions, not estimated from detector data.",
            "No spin-dependent inference or observational noise PSD is used.",
            "Empirical false-alarm rates are exact sample proportions at the stated trial counts; they are not astrophysical event rates.",
        ],
    }


def stress_benchmark(seed=496, trials=1000, slides=4096, gamma=0.85, count=10):
    """Run the locked spinning and no-spin stress conditions with paired seeds."""
    scenarios = [
        _stress_benchmark_for_spin(seed, trials, slides, gamma, count, spin)
        for spin in BLIND_CONFIG["remnant_spins"]
    ]
    primary = scenarios[0]
    return {
        "config": primary["config"],
        "spin_scenarios": [
            {
                "remnant_spin": scenario["ruler"]["remnant_spin"],
                "ruler": scenario["ruler"],
                "time_slide_background": scenario["time_slide_background"],
                "false_alarm": scenario["false_alarm"],
                "power": scenario["power"],
            }
            for scenario in scenarios
        ],
        "false_alarm": [
            {"remnant_spin": scenario["ruler"]["remnant_spin"], **row}
            for scenario in scenarios for row in scenario["false_alarm"]
        ],
        "power": [
            {"remnant_spin": scenario["ruler"]["remnant_spin"], **row}
            for scenario in scenarios for row in scenario["power"]
        ],
        "limitations": primary["limitations"],
    }


def _pulse_coefficients(rng, kind, trials, terms):
    """Simulate complex H1/L1 projections in every hypothesized pulse window."""
    coefficients = (
        rng.standard_normal((trials, 2, 2, terms))
        + 1j * rng.standard_normal((trials, 2, 2, terms))
    ) / np.sqrt(2)
    if kind == "single_detector_glitch":
        rows = np.arange(trials)
        detectors = rng.integers(0, 2, trials)
        windows = rng.integers(0, terms, trials)
        amplitude = rng.lognormal(
            np.log(BLIND_CONFIG_V3["glitches"]["single_detector_log_amplitude_median"]),
            BLIND_CONFIG_V3["glitches"]["log_amplitude_sigma"], trials,
        )
        phase = rng.uniform(-np.pi, np.pi, trials)
        for model in range(2):
            coefficients[rows, detectors, model, windows] += amplitude * np.exp(1j * phase)
    elif kind == "near_coincident_glitch":
        rows = np.arange(trials)
        windows = rng.integers(0, terms, trials)
        amplitudes = rng.lognormal(
            np.log(BLIND_CONFIG_V3["glitches"]["single_detector_log_amplitude_median"]),
            BLIND_CONFIG_V3["glitches"]["log_amplitude_sigma"], (trials, 2),
        )
        phases = rng.uniform(-np.pi, np.pi, (trials, 2))
        for model in range(2):
            for detector in range(2):
                coefficients[rows, detector, model, windows] += (
                    amplitudes[:, detector] * np.exp(1j * phases[:, detector])
                )
    elif kind == "ringdown_mismatch":
        pulse = np.arange(terms, dtype=float)
        envelope_weights = np.exp(-pulse / 3)
        phase_walk = rng.normal(0, 0.25, (trials, 2, 1))
        frequency_residual = rng.normal(0, 0.2, (trials, 2, 1)) * pulse
        mismatch = envelope_weights * np.exp(1j * (phase_walk + frequency_residual))
        coefficients += 1.5 * mismatch[:, :, None, :]
    elif kind != "clean":
        raise ValueError(f"unknown stress condition: {kind}")

    return coefficients


def _pulse_template_weights(gamma, terms, template_index):
    """Return pulse-window amplitudes, combining the overlapping F1 and F2 terms."""
    if template_index == 0:
        if terms == 1:
            return np.array([gamma])
        return np.asarray(
            [gamma + gamma**2, *gamma ** np.arange(3, terms + 1), 0.0],
            dtype=float,
        )
    return gamma ** np.arange(1, terms + 1)


def _inject_pulse_train(coefficients, gamma, terms, snr, truth_index):
    weights = _pulse_template_weights(gamma, terms, truth_index)
    if np.linalg.norm(weights) == 0:
        return coefficients
    amplitude = snr / (np.sqrt(2) * np.linalg.norm(weights))
    coefficients[:, :, truth_index, :] += amplitude * weights[None, None, :]
    return coefficients


def waveform_consistency(coefficients, template_index, gamma):
    """Return full pulse-train reduced chi-square and inter-detector phase tests."""
    coefficients = np.asarray(coefficients)
    template_index = np.asarray(template_index, dtype=int)
    if (coefficients.ndim != 4 or coefficients.shape[1:3] != (2, 2)
            or template_index.shape != (coefficients.shape[0],)
            or np.any(~np.isfinite(coefficients))
            or np.any((template_index < 0) | (template_index > 1))
            or not np.isfinite(gamma) or not 0 < gamma < 1):
        raise ValueError("invalid pulse coefficients or spacing-template indices")
    selected = coefficients[np.arange(len(coefficients)), :, template_index, :]
    weights = np.stack([
        _pulse_template_weights(gamma, coefficients.shape[-1], int(index))
        for index in template_index
    ])
    norm_squared = np.sum(np.abs(weights) ** 2, axis=1)
    fitted = np.einsum("ndk,nk->nd", selected, weights.conj()) / norm_squared[:, None]
    residual = selected - fitted[:, :, None] * weights[:, None, :]
    reduced_chi2 = np.sum(np.abs(residual) ** 2, axis=(1, 2)) / (
        2 * max(1, coefficients.shape[-1] - 1)
    )
    phase_difference = np.abs(np.angle(fitted[:, 0] * np.conj(fitted[:, 1])))
    amplitude_ratio = np.minimum(np.abs(fitted[:, 0]), np.abs(fitted[:, 1])) / np.maximum(
        np.maximum(np.abs(fitted[:, 0]), np.abs(fitted[:, 1])), 1e-12
    )
    thresholds = BLIND_CONFIG_V3["waveform_consistency"]
    chi2_threshold = gamma_distribution.ppf(
        1 - thresholds["reduced_complex_chi2_null_tail_probability"],
        a=2 * max(1, coefficients.shape[-1] - 1),
    ) / (2 * max(1, coefficients.shape[-1] - 1))
    return {
        "reduced_complex_chi2": reduced_chi2,
        "cross_detector_phase_residual_radians": phase_difference,
        "fitted_amplitude_ratio": amplitude_ratio,
        "passes": (
            (reduced_chi2 <= chi2_threshold)
            & (phase_difference <= thresholds["cross_detector_fitted_phase_max_radians"])
            & (amplitude_ratio >= thresholds["fitted_amplitude_ratio_min"])
            & (amplitude_ratio <= thresholds["fitted_amplitude_ratio_max"])
        ),
    }


def stress_benchmark_v3(seed=496, trials=1000, slides=4096, gamma=0.85, count=10):
    """Apply the locked pulse-train and detector-phase veto to the v2 trials."""
    legacy = stress_benchmark(seed, trials, slides, gamma, count)
    scenarios = []
    for spin in BLIND_CONFIG_V2["remnant_spins"]:
        rng = np.random.default_rng(seed)
        tau = kerr_timescale(62.0, spin)
        sigma = 0.15 * tau
        times, coordinate, templates = _exact_template_bank(tau, sigma, gamma, count)
        background = _complex_colored_noise(rng, slides)
        background_stats = _statistics(background)
        network_threshold = _upper_threshold(
            background_stats["network"], BLIND_CONFIG_V2["nominal_false_alarm_probability"]
        )
        single_threshold = _upper_threshold(background_stats["single"],
                                             BLIND_CONFIG_V2["nominal_false_alarm_probability"])
        feature_rng = np.random.default_rng(
            np.random.SeedSequence([seed, int(round(spin * 1_000_000)), 3000])
        )
        conditions = ("clean", "single_detector_glitch", "near_coincident_glitch",
                      "ringdown_mismatch")
        false_alarms = []
        power = []
        for kind in conditions:
            null, lag = _stress_samples(kind, trials, rng, tau, times, templates)
            pulse = _pulse_coefficients(feature_rng, kind, trials, count)
            null_stats = _statistics(null)
            consistency = waveform_consistency(
                pulse, null_stats["template_index"], gamma
            )
            coincident = np.abs(lag) <= BLIND_CONFIG_V2["time_coincidence_seconds"]
            v2_keep = (
                (null_stats["network"] >= network_threshold)
                & coincident & null_stats["coherent"]
            )
            v3_keep = v2_keep & consistency["passes"]
            false_alarms.append({
                "condition": kind,
                "pre_vetting": _empirical_rate(null_stats["single"] >= single_threshold),
                "after_time_and_scalar_coherence_v2": _empirical_rate(v2_keep),
                "after_waveform_phase_chi2_v3": _empirical_rate(v3_keep),
                "median_v3_reduced_complex_chi2": float(np.median(
                    consistency["reduced_complex_chi2"]
                )),
                "network_threshold": network_threshold,
                "single_detector_threshold": single_threshold,
                "nominal_alpha": BLIND_CONFIG_V2["nominal_false_alarm_probability"],
                "time_coincidence_seconds": BLIND_CONFIG_V2["time_coincidence_seconds"],
            })
            for injected, truth_index in (("fibonacci", 0), ("linear", 1)):
                for snr in (0., 2., 4., 6., 8.):
                    signal, signal_lag = _stress_samples(
                        kind, trials, rng, tau, times, templates, injected=True
                    )
                    signal += snr / np.sqrt(2) * np.asarray([
                        [trapezoid(templates[i] * templates[j], x=times)
                         for j in range(2)] for i in range(2)
                    ])[truth_index][None, None, :]
                    pulse_signal = _inject_pulse_train(
                        _pulse_coefficients(feature_rng, kind, trials, count),
                        gamma, count, snr, truth_index,
                    )
                    stats = _statistics(signal)
                    consistency_signal = waveform_consistency(
                        pulse_signal, stats["template_index"], gamma
                    )
                    coincident_signal = (
                        np.abs(signal_lag) <= BLIND_CONFIG_V2["time_coincidence_seconds"]
                    )
                    v2_detected = (
                        (stats["network"] >= network_threshold)
                        & coincident_signal & stats["coherent"]
                    )
                    v3_detected = v2_detected & consistency_signal["passes"]
                    log_lf = snr * signal[:, :, 0].sum(axis=1).real / np.sqrt(2) - 0.5 * snr**2
                    log_ll = snr * signal[:, :, 1].sum(axis=1).real / np.sqrt(2) - 0.5 * snr**2
                    log_likelihood_delta = log_lf - log_ll
                    power.append({
                        "condition": kind, "injected": injected, "network_snr": snr,
                        "trials": trials,
                        "detected_after_v2_vetting": int(np.count_nonzero(v2_detected)),
                        "power_after_v2_vetting": float(np.mean(v2_detected)),
                        "detected_after_v3_vetting": int(np.count_nonzero(v3_detected)),
                        "power_after_v3_vetting": float(np.mean(v3_detected)),
                        "mean_logL_fibonacci_minus_linear": float(
                            np.mean(log_likelihood_delta)
                        ),
                        "mean_logL_delta_after_v2_vetting": (
                            float(np.mean(log_likelihood_delta[v2_detected]))
                            if np.any(v2_detected) else None
                        ),
                        "mean_logL_delta_after_v3_vetting": (
                            float(np.mean(log_likelihood_delta[v3_detected]))
                            if np.any(v3_detected) else None
                        ),
                        "median_v3_reduced_complex_chi2": float(np.median(
                            consistency_signal["reduced_complex_chi2"]
                        )),
                    })
        scenarios.append({
            "remnant_spin": spin,
            "ruler": {
                "coordinate": "exact piecewise-linear u_exact(t) through distinct Fibonacci knots",
                "sampled_coordinate_min": float(coordinate[0]),
                "sampled_coordinate_max": float(coordinate[-1]),
                "coherent_first_two_fibonacci_pulses": True,
                "linear_control_only": True,
            },
            "false_alarm": false_alarms,
            "power": power,
        })
    return {
        "config": {
            **BLIND_CONFIG_V3, "seed": seed, "trials": trials, "slides": slides,
            "gamma": gamma, "terms": count,
            "waveform_consistency": {
                **BLIND_CONFIG_V3["waveform_consistency"],
                "reduced_complex_chi2_max": float(gamma_distribution.ppf(
                    1 - BLIND_CONFIG_V3["waveform_consistency"][
                        "reduced_complex_chi2_null_tail_probability"
                    ],
                    a=2 * max(1, count - 1),
                ) / (2 * max(1, count - 1))),
            },
        },
        "comparison_with_v2": {
            "v2_false_alarm": legacy["false_alarm"],
            "v3_false_alarm": [row for scenario in scenarios
                               for row in scenario["false_alarm"]],
            "v2_fibonacci_power": [
                {"remnant_spin": scenario["remnant_spin"], **row}
                for scenario in legacy["spin_scenarios"] for row in scenario["power"]
                if row["injected"] == "fibonacci"
            ],
            "v3_fibonacci_power": [
                {"remnant_spin": scenario["remnant_spin"], **row}
                for scenario in scenarios for row in scenario["power"]
                if row["injected"] == "fibonacci"
            ],
        },
        "spin_scenarios": scenarios,
        "false_alarm": [
            {"remnant_spin": scenario["remnant_spin"], **row}
            for scenario in scenarios for row in scenario["false_alarm"]
        ],
        "power": [
            {"remnant_spin": scenario["remnant_spin"], **row}
            for scenario in scenarios for row in scenario["power"]
        ],
        "limitations": [
            "Pulse-window coefficients are synthetic; their waveform chi-square is not a detector-calibrated veto.",
            "Thresholds are fixed in the blind config and were not tuned on the test seed.",
            "The linear spacing hypothesis remains a head-to-head control; the Fibonacci-time hypothesis is primary.",
        ],
    }


def benchmark(seed=496, trials=1000, slides=4096, count=10, gamma=0.85):
    if trials < 1 or slides < 100:
        raise ValueError("require positive trials and at least 100 slides")
    rng = np.random.default_rng(seed)
    tau = kerr_timescale(62.0, .67)
    sigma = .15 * tau
    dt = .05 * tau
    t = np.arange(0, 60 * tau, dt)
    templates = np.stack([
        envelope(t, tau, sigma, gamma, count, spacing)
        for spacing in ("fibonacci", "linear")
    ])
    templates /= np.linalg.norm(templates, axis=1)[:, None]

    # Reverse distinct L windows so every pair has a distinct nonzero offset.
    if len(t) * dt <= .010:
        raise ValueError("noise windows must be longer than the 10 ms light-travel window")
    windows = slides + slides % 2
    h = rng.standard_normal((windows, len(t))) @ templates.T
    l = rng.standard_normal((windows, len(t))) @ templates.T
    indices = np.arange(slides)
    l_indices = windows - 1 - indices
    background = np.max((h[indices] + l[l_indices]) / np.sqrt(2), axis=1)
    offsets = (l_indices - indices) * len(t) * dt
    # Empirical upper-tail threshold. Rank is fixed before injection trials.
    alpha = .01
    rank = int(np.ceil((1 - alpha) * (slides + 1))) - 1
    threshold = float(np.sort(background)[rank])
    empirical_fap = (1 + int(np.sum(background > threshold))) / (slides + 1)
    tail_counts = [
        {"threshold": level, "exceedances": int(np.sum(background > level)),
         "probability_plus_one": (1 + int(np.sum(background > level))) / (slides + 1),
         "rate_per_second_plus_one": ((1 + int(np.sum(background > level)))
                                     / ((slides + 1) * len(t) * dt))}
        for level in (2., 2.5, 3., 3.5, 4.)
    ]
    records = []
    for injected, index in (("fibonacci", 0), ("linear", 1)):
        for snr in (0., 2., 4., 6., 8.):
            scores = (rng.standard_normal((trials, len(t))) @ templates.T
                       + rng.standard_normal((trials, len(t))) @ templates.T)
            scores = scores / np.sqrt(2) + snr * (templates @ templates[index])
            detections = np.max(scores, axis=1) > threshold
            # Fixed known amplitude and unit-variance whitened Gaussian noise.
            log_lr = snr * scores - .5 * snr**2
            records.append({
                "injected": injected, "network_snr": snr, "trials": trials,
                "detected": int(detections.sum()), "power": float(detections.mean()),
                "mean_log_lr_fibonacci_null": float(log_lr[:, 0].mean()),
                "mean_log_lr_linear_null": float(log_lr[:, 1].mean()),
                "mean_log_lr_fibonacci_linear": float((log_lr[:, 0] - log_lr[:, 1]).mean()),
            })
    output = {
        "seed": seed, "tau_kerr_seconds": tau, "sigma_seconds": sigma,
        "gamma": gamma, "terms": count, "truncation_bounds": truncation_bounds(sigma, gamma, count),
        "spectral_fraction_band_cycles_per_u": [.875, 1.125],
        "spectral_fraction": {spacing: spectral_fraction(tau, sigma, gamma, count, spacing)
                              for spacing in ("fibonacci", "linear")},
        "physical_fourier_zero": {spacing: float(abs(fourier(0, tau, sigma, gamma, count, spacing)))
                                  for spacing in ("fibonacci", "linear")},
        "background": {"slides": slides, "minimum_absolute_offset_seconds": float(np.min(np.abs(offsets))),
                       "maximum_absolute_offset_seconds": float(np.max(np.abs(offsets))),
                       "baseline_seconds": windows * len(t) * dt,
                       "threshold": threshold, "nominal_tail_probability": alpha,
                       "empirical_tail_probability_plus_one": empirical_fap,
                       "minimum_resolvable_probability": 1 / (slides + 1),
                       "tail_counts": tail_counts},
        "assumptions": "Synthetic independent whitened Gaussian detectors; fixed known templates and amplitude. Rates are per non-overlapping simulated window, not observational rates. No trials correction beyond the two-template maximum. Not observational evidence.",
        "power": records,
    }
    output["stress_tests"] = stress_benchmark(seed, trials, slides, gamma, count)
    return output


def benchmark_v3(seed=496, trials=1000, slides=4096, count=10, gamma=0.85):
    """Return the unchanged v2 reference beside the v3 glitch-vetted benchmark."""
    output = benchmark(seed, trials, slides, count, gamma)
    output["stress_tests_v2"] = output.pop("stress_tests")
    output["stress_tests"] = stress_benchmark_v3(
        seed, trials, slides, gamma, count
    )
    return output


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-prefix", type=Path,
                        help="write JSON/CSV using a new versioned prefix; default prints JSON only")
    parser.add_argument("--trials", type=int, default=1000)
    parser.add_argument("--slides", type=int, default=4096)
    args = parser.parse_args(argv)
    if args.output_prefix is not None:
        json_path = args.output_prefix.with_name(args.output_prefix.name + "_summary.json")
        csv_path = args.output_prefix.with_name(args.output_prefix.name + "_power.csv")
        stress_power_path = args.output_prefix.with_name(
            args.output_prefix.name + "_stress_power.csv"
        )
        false_alarm_path = args.output_prefix.with_name(
            args.output_prefix.name + "_stress_false_alarm.csv"
        )
        comparison_path = args.output_prefix.with_name(
            args.output_prefix.name + "_v2_v3_comparison.csv"
        )
        if any(path.exists() for path in
               (json_path, csv_path, stress_power_path, false_alarm_path,
                comparison_path)):
            parser.error("output exists; choose a fresh versioned prefix")
    output = benchmark_v3(trials=args.trials, slides=args.slides)
    if args.output_prefix is not None:
        json_path.parent.mkdir(parents=True, exist_ok=True)
        with json_path.open("x", encoding="utf-8") as file:
            json.dump(output, file, indent=2, allow_nan=False)
            file.write("\n")
        with csv_path.open("x", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=list(output["power"][0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(output["power"])
        stress = output["stress_tests"]
        with stress_power_path.open("x", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=list(stress["power"][0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(stress["power"])
        false_alarm_rows = []
        v2_false_alarm = {
            (row["condition"], row["remnant_spin"]): row
            for row in stress["comparison_with_v2"]["v2_false_alarm"]
        }
        for row in stress["false_alarm"]:
            flattened = {
                "remnant_spin": row["remnant_spin"],
                "condition": row["condition"],
                "v2_final_false_alarms": v2_false_alarm[
                    (row["condition"], row["remnant_spin"])
                ]["after_time_and_coherence_vetting"]["false_alarms"],
                "v2_final_rate": v2_false_alarm[
                    (row["condition"], row["remnant_spin"])
                ]["after_time_and_coherence_vetting"]["rate"],
                "network_threshold": row["network_threshold"],
                "single_detector_threshold": row["single_detector_threshold"],
                "nominal_alpha": row["nominal_alpha"],
                "time_coincidence_seconds": row["time_coincidence_seconds"],
            }
            for stage in ("pre_vetting",):
                flattened[f"{stage}_false_alarms"] = row[stage]["false_alarms"]
                flattened[f"{stage}_trials"] = row[stage]["trials"]
                flattened[f"{stage}_rate"] = row[stage]["rate"]
            for stage in (
                    "after_time_and_scalar_coherence_v2",
                    "after_waveform_phase_chi2_v3"):
                flattened[f"{stage}_false_alarms"] = row[stage]["false_alarms"]
                flattened[f"{stage}_trials"] = row[stage]["trials"]
                flattened[f"{stage}_rate"] = row[stage]["rate"]
            false_alarm_rows.append(flattened)
        with false_alarm_path.open("x", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(
                file, fieldnames=list(false_alarm_rows[0]), lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(false_alarm_rows)
        comparison_rows = []
        v2_power = {
            (row["condition"], row["remnant_spin"], row["network_snr"]): row
            for row in stress["comparison_with_v2"]["v2_fibonacci_power"]
        }
        for row in stress["power"]:
            if row["injected"] != "fibonacci":
                continue
            prior = v2_power[
                (row["condition"], row["remnant_spin"], row["network_snr"])
            ]
            comparison_rows.append({
                "remnant_spin": row["remnant_spin"],
                "condition": row["condition"],
                "injected": row["injected"],
                "network_snr": row["network_snr"],
                "trials": row["trials"],
                "v2_power": prior["power_after_vetting"],
                "v3_power": row["power_after_v3_vetting"],
                "v2_detected": prior["detected_after_vetting"],
                "v3_detected": row["detected_after_v3_vetting"],
                "v2_mean_logL_fibonacci_minus_linear":
                    prior["mean_logL_fibonacci_minus_linear"],
                "v3_mean_logL_fibonacci_minus_linear":
                    row["mean_logL_fibonacci_minus_linear"],
                "v2_detected_mean_logL_delta":
                    row["mean_logL_delta_after_v2_vetting"],
                "v3_detected_mean_logL_delta":
                    row["mean_logL_delta_after_v3_vetting"],
            })
        with comparison_path.open("x", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(
                file, fieldnames=list(comparison_rows[0]), lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(comparison_rows)
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
