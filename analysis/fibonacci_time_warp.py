#!/usr/bin/env python3
"""Explore GW150914 strain power in logarithmic Fibonacci-time coordinates."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from gwpy.timeseries import TimeSeries
from scipy.constants import G, c


MERGER_GPS = 1126259462.4
DATA_START = 1126259446
DATA_END = 1126259478
SOLAR_MASS_KG = 1.988409870698051e30
TAU_0 = G * (62 * SOLAR_MASS_KG) / c**3
PHI = (1 + np.sqrt(5)) / 2
TIME_START = 0.005
TIME_END = 0.150
DU = 0.02
BACKGROUND_START = -12.0
BACKGROUND_END = -2.0
BACKGROUND_COUNT = 50
CACHE_NAME = "H-H1_LOSC_4_V2-1126259446-32.hdf5"
OUTPUT_PATH = Path(__file__).resolve().with_name("gw150914_fib_warp.png")


def load_strain(hdf5_path=None):
    """Load a local GWOSC-format HDF5 file if available; otherwise fetch H1."""
    if hdf5_path is not None:
        path = Path(hdf5_path)
        print("Loading H1 strain from {}".format(path))
        return TimeSeries.read(str(path), format="hdf5.gwosc")

    root = Path(__file__).resolve().parents[1]
    for path in (Path.cwd() / CACHE_NAME, root / CACHE_NAME, root / "analysis" / CACHE_NAME):
        if path.is_file():
            print("Loading H1 strain from {}".format(path))
            return TimeSeries.read(str(path), format="hdf5.gwosc")

    print("No local H1 HDF5 file found; fetching GWOSC open data.")
    return TimeSeries.fetch_open_data("H1", DATA_START, DATA_END)


def warp_windows(filtered):
    """Interpolate the same logarithmic time grid over on- and off-source data."""
    dt = float(filtered.dt.value)
    values = np.asarray(filtered.value, dtype=float)
    if not np.isfinite(dt) or dt <= 0 or values.ndim != 1 or values.size < 2:
        raise ValueError("filtered strain must be a sampled one-dimensional time series")
    if not np.all(np.isfinite(values)):
        raise ValueError("filtered strain must contain only finite values")
    relative_times = float(filtered.t0.value) - MERGER_GPS + np.arange(values.size) * dt
    u_start = np.log(TIME_START / TAU_0) / np.log(PHI)
    u_end = np.log(TIME_END / TAU_0) / np.log(PHI)
    u = u_start + DU * np.arange(int(np.floor((u_end - u_start) / DU)) + 1)
    coordinate_times = TAU_0 * PHI**u
    starts = BACKGROUND_START + np.arange(BACKGROUND_COUNT) * (
        (BACKGROUND_END - BACKGROUND_START) / BACKGROUND_COUNT
    )
    if np.any(np.diff(starts) < TIME_END - TIME_START):
        raise ValueError("background windows overlap")
    if (relative_times[0] > starts[0]
            or relative_times[-1] < TIME_END
            or starts[-1] + TIME_END - TIME_START > BACKGROUND_END):
        raise ValueError("filtered strain does not cover the requested windows")

    on_source = np.interp(coordinate_times, relative_times, values)
    background = np.stack([
        np.interp(start + coordinate_times - TIME_START, relative_times, values)
        for start in starts
    ])
    return u, coordinate_times, on_source, background


def power_spectrum(series):
    """Return one-sided Hann-windowed PSD in strain-squared per cycle/u."""
    series = np.asarray(series, dtype=float)
    if series.ndim < 1 or series.shape[-1] < 4 or not np.all(np.isfinite(series)):
        raise ValueError("series must contain at least four finite samples")
    window = np.hanning(series.shape[-1])
    centered = series - np.mean(series, axis=-1, keepdims=True)
    fft = np.fft.rfft(centered * window, axis=-1)
    power = np.abs(fft)**2 / ((1 / DU) * np.sum(window**2))
    power[..., 1:-1 if series.shape[-1] % 2 == 0 else None] *= 2
    return np.fft.rfftfreq(series.shape[-1], d=DU), power


def spectrum_comparison(on_source, background):
    """Calculate pointwise background thresholds and a fixed-bin empirical p."""
    if np.asarray(background).ndim != 2 or len(background) != BACKGROUND_COUNT:
        raise ValueError("exactly 50 background windows are required")
    if np.asarray(background).shape[1] != len(on_source):
        raise ValueError("on-source and background windows must have the same length")
    frequencies, on_power = power_spectrum(on_source)
    _, off_power = power_spectrum(background)
    index = np.argmin(np.abs(frequencies - 1.0))
    p_value = (1 + np.count_nonzero(off_power[:, index] >= on_power[index])) / (BACKGROUND_COUNT + 1)
    return frequencies, on_power, off_power.mean(axis=0), np.percentile(off_power, 95, axis=0), index, p_value


def fibonacci_markers(u_min, u_max):
    """Yield visible, distinct Fibonacci arrival indices and coordinates."""
    previous, current = 0, 1
    n = 1
    while True:
        coordinate = np.log(current) / np.log(PHI)
        if coordinate > u_max:
            break
        if coordinate >= u_min and n != 2:
            yield n, coordinate
        previous, current = current, previous + current
        n += 1


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hdf5", type=Path, help="local GWOSC-format H1 strain file")
    args = parser.parse_args()
    strain = load_strain(args.hdf5)
    filtered = strain.whiten(fftlength=4, overlap=2).bandpass(35, 350)
    u, coordinate_times, on_source, background = warp_windows(filtered)
    frequencies, power, mean, threshold, index, p_value = spectrum_comparison(on_source, background)

    fig, (ax_time, ax_power) = plt.subplots(2, 1, figsize=(11, 8))
    ax_time.plot(u, on_source, linewidth=1, label="H1 whitened, bandpassed strain")
    for n, coordinate in fibonacci_markers(u[0], u[-1]):
        ax_time.axvline(coordinate, color="tab:orange", linestyle="--", alpha=0.6)
        ax_time.text(coordinate, 0.98, "F{}".format(n), transform=ax_time.get_xaxis_transform(),
                     rotation=90, va="top", ha="right", fontsize=8)
    ax_time.set_xlabel(r"Fibonacci time $u=\log_\varphi(t/\tau_0)$")
    ax_time.set_ylabel("Whitened strain")
    ax_time.set_title("GW150914 H1: 0.005–0.150 s after merger")
    ax_time.legend(loc="lower right")

    ax_power.plot(frequencies, power, label="On-source")
    ax_power.plot(frequencies, mean, label="Off-source mean")
    ax_power.plot(frequencies, threshold, linestyle="--", label="Off-source 95th percentile")
    ax_power.axvline(1.0, color="black", linestyle=":", label=r"$k_u=1$")
    ax_power.set_yscale("log")
    ax_power.set_xlim(0, 5)
    ax_power.set_xlabel(r"Fibonacci frequency $k_u$ (cycles per unit $u$)")
    ax_power.set_ylabel("One-sided PSD (strain² / cycles per u)")
    ax_power.set_title("Hann-windowed warped spectra (50 off-source windows)")
    ax_power.legend()
    fig.tight_layout()
    fig.savefig(OUTPUT_PATH, dpi=150)
    plt.close(fig)

    print("Warped samples: {}; time range {:.6f}–{:.6f} s; du = {:.3f}".format(
        len(u), coordinate_times[0], coordinate_times[-1], DU))
    print("Nearest FFT bin to k_u=1: {:.6f} cycles/u (resolution {:.6f})".format(
        frequencies[index], frequencies[1] - frequencies[0]))
    print("On-source power = {:.6g}; off-source mean = {:.6g}; "
          "95th percentile = {:.6g}; empirical p = {:.6f}".format(
              power[index], mean[index], threshold[index], p_value))
    print("Empirical p = (1 + off-source powers >= on-source power) / 51 at the fixed bin.")
    print("Approximate Fibonacci periodicity, aliasing and merger leakage limit interpretation.")
    print("Saved comparison plot to {}".format(OUTPUT_PATH))


if __name__ == "__main__":
    main()
