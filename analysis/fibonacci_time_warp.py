#!/usr/bin/env python3
"""Explore GW150914 strain power in an exact, piecewise Fibonacci coordinate."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from gwpy.timeseries import TimeSeries
from scipy.constants import G, c
from scipy.signal import resample
from scipy.signal.windows import tukey


MERGER_GPS = 1126259462.4
DATA_START = 1126259446
DATA_END = 1126259478
SOLAR_MASS_KG = 1.988409870698051e30
TAU_0 = G * (62 * SOLAR_MASS_KG) / c**3
TIME_START = 0.015
TIME_END = 0.150
DU = 0.02
UPSAMPLE_FACTOR = 4
TUKEY_ALPHA = 0.1
PASSBAND_HIGH = 350.0
BACKGROUND_START = -12.0
BACKGROUND_END = -2.0
BACKGROUND_COUNT = 50
CACHE_NAME = "H-H1_LOSC_4_V2-1126259446-32.hdf5"
OUTPUT_PATH = Path(__file__).resolve().with_name("gw150914_fib_warp.png")


def fibonacci_sequence_until(maximum):
    """Return indexed F_n values from F_1=F_2=1 through maximum."""
    sequence = [1, 1]
    while sequence[-1] < maximum:
        sequence.append(sequence[-1] + sequence[-2])
    return sequence


def distinct_fibonacci_knots(maximum):
    """Return unique positive arrivals and their exact integer u coordinates."""
    sequence = fibonacci_sequence_until(maximum)
    distinct = []
    for n, value in enumerate(sequence, start=1):
        if not distinct or value != distinct[-1][0]:
            distinct.append((value, n))
    return np.array([value for value, _ in distinct], dtype=float), np.arange(
        1, len(distinct) + 1, dtype=float
    )


def maximum_warped_band_frequency():
    """Estimate the largest mapped passband frequency over the gated interval."""
    arrivals, _ = distinct_fibonacci_knots(TIME_END / TAU_0)
    left = arrivals[:-1] * TAU_0
    right = arrivals[1:] * TAU_0
    overlaps_gate = (right >= TIME_START) & (left <= TIME_END)
    largest_time_per_u = np.max(np.diff(arrivals)[overlaps_gate]) * TAU_0
    return PASSBAND_HIGH * largest_time_per_u


def exact_fibonacci_coordinate(times):
    """Map distinct Fibonacci arrival times to exact integer coordinates."""
    times = np.asarray(times, dtype=float)
    if not np.all(np.isfinite(times)) or np.any(times <= 0):
        raise ValueError("times must be finite and positive")
    maximum = max(TIME_END / TAU_0, float(np.max(times)) / TAU_0)
    arrivals, coordinates = distinct_fibonacci_knots(maximum)
    if np.any(times < arrivals[0] * TAU_0) or np.any(times > arrivals[-1] * TAU_0):
        raise ValueError("times fall outside the Fibonacci interpolation knots")
    return np.interp(times, arrivals * TAU_0, coordinates)


def inverse_exact_fibonacci_coordinate(coordinates):
    """Map exact-coordinate values back to piecewise-linear physical times."""
    coordinates = np.asarray(coordinates, dtype=float)
    if not np.all(np.isfinite(coordinates)):
        raise ValueError("coordinates must be finite")
    arrivals, knot_coordinates = distinct_fibonacci_knots(TIME_END / TAU_0)
    if (np.any(coordinates < knot_coordinates[0])
            or np.any(coordinates > knot_coordinates[-1])):
        raise ValueError("coordinates fall outside the Fibonacci interpolation knots")
    return np.interp(coordinates, knot_coordinates, arrivals * TAU_0)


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
    """Taper, 4x upsample, then warp equal on- and off-source segments."""
    dt = float(filtered.dt.value)
    values = np.asarray(filtered.value, dtype=float)
    if not np.isfinite(dt) or dt <= 0 or values.ndim != 1 or values.size < 2:
        raise ValueError("filtered strain must be a sampled one-dimensional time series")
    if not np.all(np.isfinite(values)):
        raise ValueError("filtered strain must contain only finite values")
    relative_times = float(filtered.t0.value) - MERGER_GPS + np.arange(values.size) * dt
    u_start, u_end = exact_fibonacci_coordinate([TIME_START, TIME_END])
    u = u_start + DU * np.arange(int(np.floor((u_end - u_start) / DU)) + 1)
    coordinate_times = inverse_exact_fibonacci_coordinate(u)
    source_start = np.searchsorted(relative_times, TIME_START)
    source_end = np.searchsorted(relative_times, TIME_END)
    source_count = source_end - source_start
    if source_count < 4:
        raise ValueError("gated strain must contain at least four samples")
    starts = BACKGROUND_START + np.arange(BACKGROUND_COUNT) * (
        (BACKGROUND_END - BACKGROUND_START) / BACKGROUND_COUNT
    )
    if np.any(np.diff(starts) < TIME_END - TIME_START):
        raise ValueError("background windows overlap")
    if (relative_times.size == 0 or relative_times[0] > starts[0] + TIME_START
            or relative_times[-1] < starts[-1] + TIME_END):
        raise ValueError("filtered strain does not cover the requested windows")

    def taper_upsample_and_warp(start, count):
        first = np.searchsorted(relative_times, start + TIME_START)
        segment = values[first:first + count]
        if segment.size != count:
            raise ValueError("filtered strain does not cover a complete window")
        tapered = segment * tukey(count, alpha=TUKEY_ALPHA)
        upsampled = resample(tapered, count * UPSAMPLE_FACTOR)
        fine_times = (relative_times[first]
                      + np.arange(upsampled.size) * dt / UPSAMPLE_FACTOR)
        query_times = start + coordinate_times
        if (query_times[0] < relative_times[first] - dt
                or query_times[-1] > relative_times[first + count - 1] + dt):
            raise ValueError("upsampled strain does not cover the exact-coordinate grid")
        return np.interp(query_times, fine_times, upsampled, left=0.0, right=0.0)

    on_source = taper_upsample_and_warp(0.0, source_count)
    background = np.stack([
        taper_upsample_and_warp(start, source_count) for start in starts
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
    """Yield full-sequence physical arrivals visible in the exact-u plot."""
    maximum = TIME_END / TAU_0
    sequence = fibonacci_sequence_until(maximum)
    for n, arrival in enumerate(sequence, start=1):
        time = arrival * TAU_0
        if TIME_START <= time <= TIME_END:
            coordinate = float(exact_fibonacci_coordinate([time])[0])
            if u_min <= coordinate <= u_max:
                yield n, arrival, coordinate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--hdf5", type=Path, help="local GWOSC-format H1 strain file")
    args = parser.parse_args()
    strain = load_strain(args.hdf5)
    filtered = strain.whiten(fftlength=4, overlap=2).bandpass(35, PASSBAND_HIGH)
    u, coordinate_times, on_source, background = warp_windows(filtered)
    frequencies, power, mean, threshold, index, p_value = spectrum_comparison(on_source, background)

    fig, (ax_time, ax_power) = plt.subplots(2, 1, figsize=(11, 8))
    ax_time.plot(u, on_source, linewidth=1, label="H1 whitened, bandpassed strain")
    for n, arrival, coordinate in fibonacci_markers(u[0], u[-1]):
        ax_time.axvline(coordinate, color="tab:orange", linestyle="--", alpha=0.6)
        ax_time.text(coordinate, 0.98, "F{}={}".format(n, arrival),
                     transform=ax_time.get_xaxis_transform(),
                     rotation=90, va="top", ha="right", fontsize=8)
    ax_time.set_xlabel(r"Exact piecewise Fibonacci coordinate $u_{\rm exact}$")
    ax_time.set_ylabel("Whitened strain")
    ax_time.set_title("GW150914 H1: 0.015–0.150 s; full sequence begins F1=F2=1")
    ax_time.legend(loc="lower right")

    ax_power.plot(frequencies, power, label="On-source")
    ax_power.plot(frequencies, mean, label="Off-source mean")
    ax_power.plot(frequencies, threshold, linestyle="--", label="Off-source 95th percentile")
    ax_power.axvline(1.0, color="black", linestyle=":", label=r"$k_u=1$")
    ax_power.set_yscale("log")
    ax_power.set_xlim(0, 5)
    ax_power.set_xlabel(r"Fibonacci frequency $k_u$ (cycles per unit $u$)")
    ax_power.set_ylabel("One-sided PSD (strain² / cycles per u)")
    ax_power.set_title("Hann-windowed spectra after Tukey taper and 4x resampling")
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
    print("Tukey alpha = {:.2f}; upsample factor = {}.".format(TUKEY_ALPHA, UPSAMPLE_FACTOR))
    print("Approximate mapped 350 Hz band edge = {:.3f} cycles/u; "
          "uniform-grid Nyquist = {:.3f} cycles/u.".format(
              maximum_warped_band_frequency(), 0.5 / DU))
    print("Upsampling improves interpolation but cannot restore information absent "
          "from the original sampling or guarantee no aliasing.")
    print("Saved comparison plot to {}".format(OUTPUT_PATH))


if __name__ == "__main__":
    main()
