#!/usr/bin/env python3
"""Explore GW150914 strain power in an exact, piecewise Fibonacci coordinate."""

import argparse
import gzip
import itertools
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import h5py
import matplotlib.pyplot as plt
import numpy as np
from gwpy.timeseries import TimeSeries
from scipy.constants import G, c
from scipy.signal import resample
from scipy.signal.windows import tukey


MERGER_GPS = {"H1": 1126259462.4000, "L1": 1126259462.3931}
DATA_START = 1126259350
DATA_END = 1126259478
SOLAR_MASS_KG = 1.988409870698051e30
TAU_0 = G * (62 * SOLAR_MASS_KG) / c**3
TIME_START = 0.015
TIME_END = 0.150
DU = 0.02
UPSAMPLE_FACTOR = 4
TUKEY_ALPHA = 0.1
PASSBAND_HIGH = 350.0
BACKGROUND_START = -104.0
BACKGROUND_END = -2.0
BACKGROUND_STEP = 0.2
BACKGROUND_COUNT = 500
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


def maximum_warped_band_frequency(tau_0=TAU_0):
    """Estimate the largest mapped passband frequency over the gated interval."""
    arrivals, _ = distinct_fibonacci_knots(TIME_END / tau_0)
    left = arrivals[:-1] * tau_0
    right = arrivals[1:] * tau_0
    overlaps_gate = (right >= TIME_START) & (left <= TIME_END)
    largest_time_per_u = np.max(np.diff(arrivals)[overlaps_gate]) * tau_0
    return PASSBAND_HIGH * largest_time_per_u


def exact_fibonacci_coordinate(times, tau_0=TAU_0):
    """Map distinct Fibonacci arrival times to exact integer coordinates."""
    times = np.asarray(times, dtype=float)
    if not np.isfinite(tau_0) or tau_0 <= 0:
        raise ValueError("tau_0 must be finite and positive")
    if not np.all(np.isfinite(times)) or np.any(times <= 0):
        raise ValueError("times must be finite and positive")
    maximum = max(TIME_END / tau_0, float(np.max(times)) / tau_0)
    arrivals, coordinates = distinct_fibonacci_knots(maximum)
    if np.any(times < arrivals[0] * tau_0) or np.any(times > arrivals[-1] * tau_0):
        raise ValueError("times fall outside the Fibonacci interpolation knots")
    return np.interp(times, arrivals * tau_0, coordinates)


def inverse_exact_fibonacci_coordinate(coordinates, tau_0=TAU_0):
    """Map exact-coordinate values back to piecewise-linear physical times."""
    coordinates = np.asarray(coordinates, dtype=float)
    if not np.isfinite(tau_0) or tau_0 <= 0:
        raise ValueError("tau_0 must be finite and positive")
    if not np.all(np.isfinite(coordinates)):
        raise ValueError("coordinates must be finite")
    arrivals, knot_coordinates = distinct_fibonacci_knots(TIME_END / tau_0)
    if (np.any(coordinates < knot_coordinates[0])
            or np.any(coordinates > knot_coordinates[-1])):
        raise ValueError("coordinates fall outside the Fibonacci interpolation knots")
    return np.interp(coordinates, knot_coordinates, arrivals * tau_0)


def load_strain(detector, path=None, data_start=DATA_START, data_end=DATA_END):
    """Load a sufficiently long GWOSC HDF5/text file or fetch 128 seconds."""
    if detector not in MERGER_GPS:
        raise ValueError("detector must be H1 or L1")
    if path is None:
        print("Fetching {} open data from GWOSC.".format(detector))
        strain = TimeSeries.fetch_open_data(detector, data_start, data_end)
    else:
        path = Path(path)
        print("Loading {} strain from {}".format(detector, path))
        if path.name.endswith(".txt.gz"):
            with gzip.open(path, "rt", encoding="ascii") as stream:
                header = [next(stream).strip() for _ in range(3)]
                if not re.search(r"\bfor {}\b".format(detector), header[0]):
                    raise ValueError("strain text header does not match detector")
                rate = re.search(r"(\d+) samples per second", header[1])
                coverage = re.search(r"starting GPS (\d+) duration (\d+)", header[2])
                if not rate or not coverage:
                    raise ValueError("unrecognized GWOSC text header")
                sample_rate = int(rate.group(1))
                file_start, duration = map(int, coverage.groups())
                if file_start > data_start or file_start + duration < data_end:
                    raise ValueError("local data must cover the full 128-second segment")
                first = (data_start - file_start) * sample_rate
                count = (data_end - data_start) * sample_rate
                values = np.fromiter(
                    (float(line) for line in itertools.islice(stream, first, first + count)),
                    dtype=float,
                )
                if values.size != count:
                    raise ValueError("GWOSC text file is truncated")
                strain = TimeSeries(values, t0=data_start, sample_rate=sample_rate)
        else:
            with h5py.File(path, "r") as source:
                file_detector = source["meta/Detector"].asstr()[()]
                if file_detector != detector:
                    raise ValueError("strain HDF5 metadata does not match detector")
            strain = TimeSeries.read(str(path), format="hdf5.gwosc")
    if float(strain.t0.value) > data_start or float(strain.span[1]) < data_end:
        raise ValueError("{} data must cover the full 128-second segment".format(detector))
    return strain.crop(data_start, data_end)


def warp_windows(filtered, merger_gps, tau_0=TAU_0):
    """Taper, 4x upsample, then warp equal on- and off-source segments."""
    dt = float(filtered.dt.value)
    values = np.asarray(filtered.value, dtype=float)
    if not np.isfinite(dt) or dt <= 0 or values.ndim != 1 or values.size < 2:
        raise ValueError("filtered strain must be a sampled one-dimensional time series")
    if not np.all(np.isfinite(values)):
        raise ValueError("filtered strain must contain only finite values")
    relative_times = float(filtered.t0.value) - merger_gps + np.arange(values.size) * dt
    u_start, u_end = exact_fibonacci_coordinate([TIME_START, TIME_END], tau_0)
    u = u_start + DU * np.arange(int(np.floor((u_end - u_start) / DU)) + 1)
    coordinate_times = inverse_exact_fibonacci_coordinate(u, tau_0)
    source_start = np.searchsorted(relative_times, TIME_START)
    source_end = np.searchsorted(relative_times, TIME_END)
    source_count = source_end - source_start
    if source_count < 4:
        raise ValueError("gated strain must contain at least four samples")
    starts = BACKGROUND_START + np.arange(BACKGROUND_COUNT) * BACKGROUND_STEP
    if np.any(np.diff(starts) < TIME_END - TIME_START):
        raise ValueError("background windows overlap")
    if (relative_times.size == 0 or relative_times[0] > starts[0] + TIME_START
            or relative_times[-1] < TIME_END or starts[-1] + TIME_END > BACKGROUND_END):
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
    """Compare both detectors and paired normalized geometric-mean powers."""
    powers, backgrounds, means = {}, {}, {}
    frequencies = None
    for detector in ("H1", "L1"):
        samples = np.asarray(on_source[detector])
        windows = np.asarray(background[detector])
        if windows.ndim != 2 or windows.shape != (BACKGROUND_COUNT, len(samples)):
            raise ValueError("each detector must have 500 equal-length background windows")
        bins, powers[detector] = power_spectrum(samples)
        _, backgrounds[detector] = power_spectrum(windows)
        if frequencies is not None and not np.array_equal(frequencies, bins):
            raise ValueError("detectors must use the same warped grid")
        frequencies = bins
        means[detector] = np.mean(backgrounds[detector], axis=0)
        if np.any(~np.isfinite(means[detector])) or np.any(means[detector] <= 0):
            raise ValueError("background mean power must be finite and positive in every bin")

    normalized = {detector: powers[detector] / means[detector] for detector in powers}
    normalized_background = {
        detector: backgrounds[detector] / means[detector] for detector in backgrounds
    }
    powers["H1+L1"] = np.sqrt(normalized["H1"] * normalized["L1"])
    backgrounds["H1+L1"] = np.sqrt(
        normalized_background["H1"] * normalized_background["L1"]
    )
    index = np.argmin(np.abs(frequencies - 1.0))
    results = {}
    for label in ("H1", "L1", "H1+L1"):
        null = backgrounds[label]
        exceedances = np.count_nonzero(null[:, index] >= powers[label][index])
        results[label] = {
            "on": powers[label],
            "background": null,
            "mean": np.mean(null, axis=0),
            "p95": np.percentile(null, 95, axis=0),
            "p99": np.percentile(null, 99, axis=0),
            "exceedances": exceedances,
            "p": (1 + exceedances) / (BACKGROUND_COUNT + 1),
        }
    return frequencies, index, results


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
    parser.add_argument("--h1-data", type=Path, help="local 128s+ GWOSC H1 HDF5 or text.gz")
    parser.add_argument("--l1-data", type=Path, help="local 128s+ GWOSC L1 HDF5 or text.gz")
    args = parser.parse_args()
    on_source, background = {}, {}
    reference_grid = None
    for detector, path in (("H1", args.h1_data), ("L1", args.l1_data)):
        strain = load_strain(detector, path)
        filtered = strain.whiten(fftlength=4, overlap=2).bandpass(35, PASSBAND_HIGH)
        u, coordinate_times, on_source[detector], background[detector] = warp_windows(
            filtered, MERGER_GPS[detector]
        )
        if reference_grid is not None and not np.array_equal(reference_grid, u):
            raise ValueError("detectors must use the same warped grid")
        reference_grid = u
    frequencies, index, results = spectrum_comparison(on_source, background)

    fig, (ax_time, ax_power, ax_joint) = plt.subplots(3, 1, figsize=(11, 12))
    ax_time.plot(u, on_source["H1"], linewidth=1, label="H1")
    ax_time.plot(u, -on_source["L1"], linewidth=1, alpha=0.8, label="L1 (sign inverted)")
    for n, arrival, coordinate in fibonacci_markers(u[0], u[-1]):
        ax_time.axvline(coordinate, color="tab:orange", linestyle="--", alpha=0.6)
        ax_time.text(coordinate, 0.98, "F{}={}".format(n, arrival),
                     transform=ax_time.get_xaxis_transform(),
                     rotation=90, va="top", ha="right", fontsize=8)
    ax_time.set_xlabel(r"Exact piecewise Fibonacci coordinate $u_{\rm exact}$")
    ax_time.set_ylabel("Whitened strain")
    ax_time.set_title("GW150914: detector-aligned 0.015–0.150 s; F1=F2=1")
    ax_time.legend(loc="lower right")

    for detector in ("H1", "L1"):
        result = results[detector]
        line, = ax_power.plot(frequencies, result["on"] / result["mean"], label=detector)
        ax_power.plot(frequencies, result["p95"] / result["mean"], linestyle="--",
                      color=line.get_color(), alpha=0.8, label=detector + " 95%")
        ax_power.plot(frequencies, result["p99"] / result["mean"], linestyle=":",
                      color=line.get_color(), alpha=0.8, label=detector + " 99%")
    ax_power.set_ylabel("Power / off-source mean")
    ax_power.set_title("Detector spectra (500 off-source windows)")
    result = results["H1+L1"]
    ax_joint.plot(frequencies, result["on"], label="Coincident statistic")
    ax_joint.plot(frequencies, result["mean"], label="Off-source mean")
    ax_joint.plot(frequencies, result["p95"], linestyle="--", label="95th percentile")
    ax_joint.plot(frequencies, result["p99"], linestyle=":", label="99th percentile")
    ax_joint.set_ylabel("Geometric-mean normalized power")
    ax_joint.set_title("Paired H1–L1 background")
    for axis in (ax_power, ax_joint):
        axis.axvline(1.0, color="black", linestyle="-.", label=r"$k_u=1$")
        axis.set_yscale("log")
        axis.set_xlim(0, 5)
        axis.set_xlabel(r"Fibonacci frequency $k_u$ (cycles per unit $u$)")
    ax_power.legend(ncol=3, fontsize=8)
    ax_joint.legend(ncol=2, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUTPUT_PATH, dpi=150)
    plt.close(fig)

    print("Warped samples: {}; time range {:.6f}–{:.6f} s; du = {:.3f}".format(
        len(u), coordinate_times[0], coordinate_times[-1], DU))
    print("Nearest FFT bin to k_u=1: {:.6f} cycles/u (resolution {:.6f})".format(
        frequencies[index], frequencies[1] - frequencies[0]))
    for detector, result in results.items():
        print("{}: on-source = {:.6g}; background mean = {:.6g}; 95th = {:.6g}; "
              "99th = {:.6g}; empirical p = {:.6f} ({} of 500 exceedances)".format(
                  detector, result["on"][index], result["mean"][index], result["p95"][index],
                  result["p99"][index], result["p"], result["exceedances"]))
    print("H1 and L1 statistics are one-sided PSD; H1+L1 is dimensionless.")
    print("Empirical p = (1 + off-source values >= on-source) / 501 at the fixed bin.")
    print("Off-source data-quality and hardware-injection flags are not checked.")
    print("Tukey alpha = {:.2f}; upsample factor = {}.".format(TUKEY_ALPHA, UPSAMPLE_FACTOR))
    print("Approximate mapped 350 Hz band edge = {:.3f} cycles/u; "
          "uniform-grid Nyquist = {:.3f} cycles/u.".format(
              maximum_warped_band_frequency(), 0.5 / DU))
    print("Upsampling improves interpolation but cannot restore information absent "
          "from the original sampling or guarantee no aliasing.")
    print("Saved comparison plot to {}".format(OUTPUT_PATH))


if __name__ == "__main__":
    main()
