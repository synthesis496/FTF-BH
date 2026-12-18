#!/usr/bin/env python3
"""Illustrative comparison of GW150914 H1 strain and echo templates."""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from gwpy.timeseries import TimeSeries
from scipy.constants import G, c
from scipy.signal import correlate, correlation_lags

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from simulation import compute_echo_waveform


MERGER_GPS = 1126259462.4
RINGDOWN_START = 0.015
RINGDOWN_DURATION = 0.1
BACKGROUND_START = -12.0
BACKGROUND_END = -2.0
BACKGROUND_COUNT = 50
SOLAR_MASS_KG = 1.988409870698051e30
TAU_0 = G * (62 * SOLAR_MASS_KG) / c**3
SIGMA = 2 * TAU_0
F_QNM = 250.0
GAMMA = 0.7
N_MAX = 13
OUTPUT_PATH = Path(__file__).resolve().with_name("gw150914_comparison.png")


def prepare_comparison(strain):
    """Filter once and extract equal-length on-source and off-source windows."""
    filtered = strain.whiten(fftlength=4, overlap=2).bandpass(35, 350)
    sample_interval = float(filtered.dt.value)
    if not np.isfinite(sample_interval) or sample_interval <= 0:
        raise ValueError("sample interval must be finite and positive")
    values = np.asarray(filtered.value)
    relative_times = (float(filtered.t0.value) - MERGER_GPS
                      + np.arange(values.size) * sample_interval)
    start = np.searchsorted(relative_times, RINGDOWN_START)
    end = np.searchsorted(relative_times, RINGDOWN_START + RINGDOWN_DURATION)
    times = relative_times[start:end]
    on_source = values[start:end]
    if times.size < 2:
        raise ValueError("ringdown window must contain at least two samples")
    if (relative_times.size == 0 or relative_times[0] > BACKGROUND_START
            or relative_times[-1] + sample_interval < RINGDOWN_START + RINGDOWN_DURATION):
        raise ValueError("filtered strain does not cover the requested windows")
    step = (BACKGROUND_END - BACKGROUND_START) / BACKGROUND_COUNT
    background_indices = np.searchsorted(
        relative_times, BACKGROUND_START + np.arange(BACKGROUND_COUNT) * step
    )
    if (np.any(np.diff(background_indices) < times.size)
            or relative_times[background_indices[-1] + times.size - 1] >= BACKGROUND_END):
        raise ValueError("background windows must be non-overlapping and within the off-source interval")
    background = np.stack([values[i:i + times.size] for i in background_indices])
    templates = {
        spacing: np.array([
            compute_echo_waveform(t, TAU_0, SIGMA, F_QNM, GAMMA, N_MAX, spacing)
            for t in times
        ])
        for spacing in ("fibonacci", "periodic")
    }
    return times, on_source, background, templates, sample_interval


def normalized_cross_correlation(data, template, sample_interval):
    """Return lags and globally normalized, mean-subtracted linear correlation.

    Positive lag means that data is delayed relative to the template. Full
    window norms are used at every lag; samples outside the window are zero.
    """
    data = np.asarray(data, dtype=float)
    template = np.asarray(template, dtype=float)
    if (data.ndim != 1 or template.ndim != 1 or data.size < 2
            or data.size != template.size):
        raise ValueError("data and template must be equal-length 1D arrays")
    if not np.isfinite(sample_interval) or sample_interval <= 0:
        raise ValueError("sample interval must be finite and positive")
    if not np.all(np.isfinite(data)) or not np.all(np.isfinite(template)):
        raise ValueError("data and template must contain only finite values")
    data = data - np.mean(data)
    template = template - np.mean(template)
    norm = np.linalg.norm(data) * np.linalg.norm(template)
    if not np.isfinite(norm) or norm == 0:
        raise ValueError("correlation requires finite, nonconstant data and template")
    lags = correlation_lags(data.size, template.size, mode="full") * sample_interval
    return lags, correlate(data, template, mode="full", method="auto") / norm


def compare_to_background(data, background, template, sample_interval):
    """Compare the absolute lag-scan peak with identically scanned noise windows."""
    lags, correlation = normalized_cross_correlation(data, template, sample_interval)
    peak_index = np.argmax(np.abs(correlation))
    background_peaks = np.array([
        np.max(np.abs(normalized_cross_correlation(window, template, sample_interval)[1]))
        for window in background
    ])
    if background_peaks.size < 2:
        raise ValueError("at least two background windows are required")
    peak = correlation[peak_index]
    return {
        "lags": lags,
        "correlation": correlation,
        "peak": peak,
        "peak_lag": lags[peak_index],
        "background_peaks": background_peaks,
        "background_mean": np.mean(background_peaks),
        "background_std": np.std(background_peaks, ddof=1),
        "threshold": np.percentile(background_peaks, 95),
        "p_value": (1 + np.count_nonzero(background_peaks >= abs(peak))) / (len(background_peaks) + 1),
    }


def main():
    strain = TimeSeries.fetch_open_data("H1", 1126259446, 1126259478)
    times, data, background, templates, sample_interval = prepare_comparison(strain)
    results = {
        spacing: compare_to_background(data, background, template, sample_interval)
        for spacing, template in templates.items()
    }

    fig, (ax_data, ax_corr, ax_hist) = plt.subplots(3, 1, figsize=(11, 12))
    histogram_values = np.concatenate([
        np.append(result["background_peaks"], abs(result["peak"]))
        for result in results.values()
    ])
    histogram_bins = np.histogram_bin_edges(histogram_values, bins=12)
    ax_data.plot(times, data / np.max(np.abs(data)), label="H1 whitened, bandpassed strain")
    fib = templates["fibonacci"]
    ax_data.plot(times, fib / np.max(np.abs(fib)), label="Fibonacci echo template")
    ax_data.set_xlabel("Time after GPS 1126259462.4 (s)")
    ax_data.set_ylabel("Individually scaled amplitude")
    ax_data.set_title("GW150914 gated post-merger (0.015–0.115 s)")
    ax_data.legend()

    print("GW150914 H1 gated post-merger comparison (normalized cross-correlation, not calibrated SNR):")
    for spacing, result in results.items():
        lags, correlation = result["lags"], result["correlation"]
        zero_lag = correlation[len(data) - 1]
        peak = result["peak"]
        line, = ax_corr.plot(lags, correlation, label="{} echoes".format(spacing.capitalize()))
        color = line.get_color()
        threshold = result["threshold"]
        ax_corr.axhline(threshold, color=color, linestyle="--", alpha=0.8,
                        label="{} 95% |peak|".format(spacing.capitalize()))
        ax_corr.axhline(-threshold, color=color, linestyle="--", alpha=0.8)
        ax_hist.hist(result["background_peaks"], bins=histogram_bins,
                     histtype="step", linewidth=1.5, color=color,
                     label="{} background".format(spacing.capitalize()))
        ax_hist.axvline(abs(peak), color=color, linestyle="--",
                        label="{} on-source".format(spacing.capitalize()))
        print("{}: zero-lag Pearson r = {:.6f}; peak |correlation| = {:.6f} "
              "(signed {:.6f}, lag {:+.6f} s); background mean = {:.6f}, "
              "sample std = {:.6f}, 95th percentile = {:.6f}, empirical p = {:.6f}".format(
                  spacing.capitalize(), zero_lag, abs(peak), peak, result["peak_lag"],
                  result["background_mean"], result["background_std"], threshold, result["p_value"]))
    ax_corr.set_xlabel("Lag (s; positive = strain delayed relative to template)")
    ax_corr.set_ylabel("Normalized cross-correlation")
    ax_corr.set_title("Fixed-energy normalized correlation vs. lag")
    ax_corr.legend()
    ax_hist.set_xlabel("Peak absolute normalized cross-correlation")
    ax_hist.set_ylabel("Off-source windows")
    ax_hist.set_title("50 off-source peak correlations vs. on-source peaks")
    ax_hist.legend()
    fig.tight_layout()
    fig.savefig(OUTPUT_PATH, dpi=150)
    plt.close(fig)
    print("Empirical p = (1 + background peaks >= on-source peak) / 51; "
          "per-template only, no correction for model selection.")
    print("Gated unnormalized template peak amplitudes: Fibonacci = {:.3e}, periodic = {:.3e}; "
          "normalization hides their absolute scale.".format(
              np.max(np.abs(templates["fibonacci"])), np.max(np.abs(templates["periodic"]))))
    print("Illustrative only: filtering can leak merger signal into the gate; "
          "no merger subtraction or calibrated detection significance.")
    print("Saved comparison plot to {}".format(OUTPUT_PATH))


if __name__ == "__main__":
    main()
