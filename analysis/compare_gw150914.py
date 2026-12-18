#!/usr/bin/env python3
"""Illustrative comparison of GW150914 H1 strain and a Fibonacci envelope."""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from gwpy.timeseries import TimeSeries
from scipy.constants import G, c
from scipy.stats import pearsonr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from simulation import compute_t_fib_smooth


MERGER_GPS = 1126259462.4
RINGDOWN_DURATION = 0.1
SOLAR_MASS_KG = 1.988409870698051e30
TAU_0 = G * (62 * SOLAR_MASS_KG) / c**3
SIGMA = 2 * TAU_0
N_MAX = 13
OUTPUT_PATH = Path(__file__).resolve().with_name("gw150914_comparison.png")


def prepare_comparison(strain):
    """Whiten and bandpass the full segment, then compare post-merger samples."""
    filtered = strain.whiten(fftlength=4, overlap=2).bandpass(35, 350)
    ringdown = filtered.crop(MERGER_GPS, MERGER_GPS + RINGDOWN_DURATION)
    times = ringdown.times.value - MERGER_GPS
    window = (times >= 0) & (times < RINGDOWN_DURATION)
    values = np.asarray(ringdown.value)[window]
    times = times[window]
    if times.size < 2:
        raise ValueError("ringdown window must contain at least two samples")
    template = np.array([
        compute_t_fib_smooth(t, TAU_0, SIGMA, N_MAX) for t in times
    ])
    strain_scale = np.max(np.abs(values))
    template_scale = np.max(template)
    if not np.isfinite(strain_scale) or strain_scale == 0:
        raise ValueError("ringdown strain must have a finite nonzero amplitude")
    if not np.isfinite(template_scale) or template_scale == 0:
        raise ValueError("template must have a finite nonzero amplitude")
    return times, values / strain_scale, template / template_scale


def main():
    strain = TimeSeries.fetch_open_data("H1", 1126259446, 1126259478)
    times, strain_normalized, template = prepare_comparison(strain)
    coefficient = pearsonr(strain_normalized, template)[0]
    if not np.isfinite(coefficient):
        raise ValueError("correlation is undefined for the selected data")

    fig, ax = plt.subplots(figsize=(10, 5))
    ax.plot(times, strain_normalized, label="H1 whitened, bandpassed strain")
    ax.plot(times, template, label="Normalized Fibonacci envelope")
    ax.set_xlabel("Time after GPS 1126259462.4 (s)")
    ax.set_ylabel("Normalized amplitude")
    ax.set_title("GW150914 post-merger comparison (zero-lag Pearson r = {:.3f})".format(coefficient))
    ax.legend()
    fig.tight_layout()
    fig.savefig(OUTPUT_PATH, dpi=150)
    plt.close(fig)
    print("Zero-lag Pearson correlation coefficient: {:.6f}".format(coefficient))
    print("Saved comparison plot to {}".format(OUTPUT_PATH))


if __name__ == "__main__":
    main()
