#!/usr/bin/env python3
"""Offline Fibonacci versus linear echo-spacing benchmark; not a detection pipeline."""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

from fibonacci_time_warp import (
    inverse_exact_fibonacci_coordinate,
    kerr_timescale,
)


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
    return {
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
        if json_path.exists() or csv_path.exists():
            parser.error("output exists; choose a fresh versioned prefix")
    output = benchmark(trials=args.trials, slides=args.slides)
    if args.output_prefix is not None:
        json_path.parent.mkdir(parents=True, exist_ok=True)
        with json_path.open("x", encoding="utf-8") as file:
            json.dump(output, file, indent=2, allow_nan=False)
            file.write("\n")
        with csv_path.open("x", encoding="utf-8", newline="") as file:
            writer = csv.DictWriter(file, fieldnames=list(output["power"][0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(output["power"])
    print(json.dumps(output, indent=2))


if __name__ == "__main__":
    main()
