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
RINGDOWN_DURATION = 0.1
SOLAR_MASS_KG = 1.988409870698051e30
TAU_0 = G * (62 * SOLAR_MASS_KG) / c**3
SIGMA = 2 * TAU_0
F_QNM = 250.0
GAMMA = 0.7
N_MAX = 13
OUTPUT_PATH = Path(__file__).resolve().with_name("gw150914_comparison.png")


def prepare_comparison(strain):
    """Whiten and bandpass the full segment, then construct both templates."""
    filtered = strain.whiten(fftlength=4, overlap=2).bandpass(35, 350)
    ringdown = filtered.crop(MERGER_GPS, MERGER_GPS + RINGDOWN_DURATION)
    times = ringdown.times.value - MERGER_GPS
    window = (times >= 0) & (times < RINGDOWN_DURATION)
    values = np.asarray(ringdown.value)[window]
    times = times[window]
    if times.size < 2:
        raise ValueError("ringdown window must contain at least two samples")
    templates = {
        spacing: np.array([
            compute_echo_waveform(t, TAU_0, SIGMA, F_QNM, GAMMA, N_MAX, spacing)
            for t in times
        ])
        for spacing in ("fibonacci", "periodic")
    }
    return times, values, templates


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


def main():
    strain = TimeSeries.fetch_open_data("H1", 1126259446, 1126259478)
    times, data, templates = prepare_comparison(strain)
    sample_interval = np.median(np.diff(times))
    correlations = {
        spacing: normalized_cross_correlation(data, template, sample_interval)
        for spacing, template in templates.items()
    }

    fig, (ax_data, ax_corr) = plt.subplots(2, 1, figsize=(10, 8))
    ax_data.plot(times, data / np.max(np.abs(data)), label="H1 whitened, bandpassed strain")
    fib = templates["fibonacci"]
    ax_data.plot(times, fib / np.max(np.abs(fib)), label="Fibonacci echo template")
    ax_data.set_xlabel("Time after GPS 1126259462.4 (s)")
    ax_data.set_ylabel("Individually scaled amplitude")
    ax_data.set_title("GW150914 post-merger (0–0.1 s)")
    ax_data.legend()

    print("GW150914 H1 post-merger comparison (normalized cross-correlation, not calibrated SNR):")
    for spacing, (lags, correlation) in correlations.items():
        zero_lag = correlation[len(data) - 1]
        peak_index = np.argmax(np.abs(correlation))
        peak = correlation[peak_index]
        ax_corr.plot(lags, correlation, label="{} echoes".format(spacing.capitalize()))
        print("{}: zero-lag Pearson r = {:.6f}; peak |correlation| = {:.6f} "
              "(signed {:.6f}, lag {:+.6f} s)".format(
                  spacing.capitalize(), zero_lag, abs(peak), peak, lags[peak_index]))
    ax_corr.set_xlabel("Lag (s; positive = strain delayed relative to template)")
    ax_corr.set_ylabel("Normalized cross-correlation")
    ax_corr.set_title("Fixed-energy normalized correlation vs. lag")
    ax_corr.legend()
    fig.tight_layout()
    fig.savefig(OUTPUT_PATH, dpi=150)
    plt.close(fig)
    print("Illustrative only: no merger subtraction, significance, or trials correction.")
    print("Saved comparison plot to {}".format(OUTPUT_PATH))


if __name__ == "__main__":
    main()
