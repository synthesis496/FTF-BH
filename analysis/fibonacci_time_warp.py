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
from gwpy.segments import DataQualityFlag
from gwpy.timeseries import TimeSeries
from scipy.constants import G, c
from scipy.optimize import curve_fit
from scipy.signal import resample, resample_poly
from scipy.signal.windows import tukey


MERGER_GPS = {"H1": 1126259462.4000, "L1": 1126259462.3931}
DATA_START = 1126259350
DATA_END = 1126259478
SOLAR_MASS_KG = 1.988409870698051e30
TAU_0 = G * (62 * SOLAR_MASS_KG) / c**3
TIME_START = 0.015
TIME_END = 0.150
DU = 0.005
UPSAMPLE_FACTOR = 8
TUKEY_ALPHA = 0.1
PASSBAND_HIGH = 350.0
RINGDOWN_FIT_START = 0.003
RINGDOWN_FIT_END = 0.025
RINGDOWN_TAU_BOUNDS = (0.001, 0.020)
REFERENCE_REMNANT_MASS = 62.0
REFERENCE_REMNANT_SPIN = 0.67
BACKGROUND_START = -104.0
BACKGROUND_END = -2.0
BACKGROUND_STEP = 0.2
BACKGROUND_COUNT = 500
DELAY_LIMIT = 0.010
DELAY_STEP = 0.001
GATE_STEPS = 5.0
OUTPUT_PATH = Path(__file__).resolve().with_name("gw150914_fib_warp.png")


def kerr_timescale(mass, spin):
    """Return the Kerr scale in seconds for a detector-frame mass in solar masses."""
    if not np.isfinite(mass) or mass <= 0:
        raise ValueError("detector-frame mass must be finite and positive")
    if not np.isfinite(spin) or not 0 <= spin < 1:
        raise ValueError("spin must satisfy 0 <= spin < 1")
    return G * mass * SOLAR_MASS_KG / c**3 * (1 + np.sqrt(1 - spin**2))


def qnm_frequency(mass, spin):
    """Predict the dominant Kerr QNM frequency in Hz for detector-frame mass."""
    kerr_timescale(mass, spin)
    return (c**3 / (2 * np.pi * G * mass * SOLAR_MASS_KG)
            * (1.5251 - 1.1568 * (1 - spin)**0.1292))


def ringdown_fit_window(mass, spin):
    """Return the event-scaled ringdown fit interval in seconds."""
    scale = kerr_timescale(mass, spin) / kerr_timescale(
        REFERENCE_REMNANT_MASS, REFERENCE_REMNANT_SPIN
    )
    return RINGDOWN_FIT_START * scale, RINGDOWN_FIT_END * scale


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
    maximum = max(TIME_END / tau_0, 1.0)
    arrivals, knot_coordinates = distinct_fibonacci_knots(maximum)
    while np.max(coordinates) > knot_coordinates[-1]:
        maximum *= 2
        arrivals, knot_coordinates = distinct_fibonacci_knots(maximum)
    if (np.any(coordinates < knot_coordinates[0])
            or np.any(coordinates > knot_coordinates[-1])):
        raise ValueError("coordinates fall outside the Fibonacci interpolation knots")
    return np.interp(coordinates, knot_coordinates, arrivals * tau_0)


def adaptive_gate(tau):
    """Scale the reference 15 ms gate and span five Fibonacci coordinates."""
    reference = kerr_timescale(REFERENCE_REMNANT_MASS, REFERENCE_REMNANT_SPIN)
    start = TIME_START * tau / reference
    coordinate = exact_fibonacci_coordinate([start], tau)[0]
    end = inverse_exact_fibonacci_coordinate([coordinate + GATE_STEPS], tau)[0]
    return float(start), float(end)


def background_offsets(gate):
    """Choose up to 500 windows without overlapping the full delay scan."""
    start, end = gate
    if not (np.isfinite(start) and np.isfinite(end) and 0 < start < end):
        raise ValueError("gate must have finite, increasing positive bounds")
    step = max(BACKGROUND_STEP, np.ceil((end - start + 2 * DELAY_LIMIT) * 1000) / 1000)
    offsets = BACKGROUND_START + np.arange(BACKGROUND_COUNT) * step
    return offsets[offsets + end + DELAY_LIMIT <= BACKGROUND_END]


def scan_windows(filtered, merger_gps, tau, offsets, delays):
    """Warp one detector's on-source and off-source windows for each delay."""
    values = np.asarray(filtered.value, dtype=float)
    dt = float(filtered.dt.value)
    offsets = np.asarray(offsets, dtype=float)
    delays = np.asarray(delays, dtype=float)
    if (values.ndim != 1 or values.size < 2 or not np.all(np.isfinite(values))
            or not np.isfinite(dt) or dt <= 0 or offsets.ndim != 1 or offsets.size < 2
            or delays.ndim != 1 or delays.size == 0
            or not np.all(np.isfinite(offsets)) or not np.all(np.isfinite(delays))):
        raise ValueError("invalid strain, background offsets, or delays")
    gate_start, gate_end = adaptive_gate(tau)
    u0 = exact_fibonacci_coordinate([gate_start], tau)[0]
    u = u0 + DU * np.arange(round(GATE_STEPS / DU) + 1)
    arrivals, _ = distinct_fibonacci_knots(gate_end / tau)
    intervals = ((arrivals[:-1] * tau < gate_end)
                 & (arrivals[1:] * tau > gate_start))
    max_mapped_frequency = PASSBAND_HIGH * np.max(np.diff(arrivals)[intervals]) * tau
    factor = max(2, int(np.ceil(2.1 * DU * max_mapped_frequency)))
    # Oversample the warped coordinate before anti-alias filtering to retain DU.
    dense_u = u0 + (DU / factor) * np.arange(factor * (len(u) - 1) + 1)
    times = inverse_exact_fibonacci_coordinate(dense_u, tau)
    fine = resample_poly(values, UPSAMPLE_FACTOR, 1)
    fine_dt = dt / UPSAMPLE_FACTOR
    relative_start = float(filtered.t0.value) - merger_gps
    fine_times = relative_start + np.arange(fine.size) * fine_dt
    starts = np.concatenate(([0.0], offsets))
    minimum = starts.min() + delays.min() + gate_start
    maximum = starts.max() + delays.max() + gate_end
    if minimum < fine_times[0] or maximum > fine_times[-1]:
        raise ValueError("strain does not cover every requested delay and window")
    fraction = (times - gate_start) / (gate_end - gate_start)
    taper = np.ones_like(fraction)
    leading = fraction < TUKEY_ALPHA / 2
    trailing = fraction > 1 - TUKEY_ALPHA / 2
    taper[leading] = 0.5 * (1 + np.cos(np.pi * (2 * fraction[leading] / TUKEY_ALPHA - 1)))
    taper[trailing] = 0.5 * (1 + np.cos(np.pi * (2 * fraction[trailing] / TUKEY_ALPHA
                                                  - 2 / TUKEY_ALPHA + 1)))
    output = []
    for delay in delays:
        query = starts[:, None] + delay + times[None, :]
        dense = np.interp(query, fine_times, fine) * taper
        output.append(resample_poly(dense, 1, factor, axis=-1, padtype="line"))
    output = np.stack(output)
    return u, inverse_exact_fibonacci_coordinate(u, tau), output[:, 0], output[:, 1:]


def load_strain(
    detector, path=None, data_start=DATA_START, data_end=DATA_END, skip_dq=False
):
    """Load strain and, for fetched data, the open-data quality segments."""
    if detector not in MERGER_GPS:
        raise ValueError("detector must be H1 or L1")
    quality_segments = None
    if path is None:
        print("Fetching {} open data from GWOSC.".format(detector))
        strain = TimeSeries.fetch_open_data(detector, data_start, data_end)
        if not skip_dq:
            quality_segments = {}
            for name in ("DATA", "NO_CBC_HW_INJ"):
                flag = DataQualityFlag.fetch_open_data(
                    "{}_{}".format(detector, name), data_start, data_end
                )
                quality_segments["{}:{}".format(detector, name)] = flag.active.coalesce()
    else:
        path = Path(path)
        print("Loading {} strain from {}".format(detector, path))
        print("Local data supplied; GWOSC data-quality flags are not queried.")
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
    try:
        dt = float(strain.dt.value)
    except AttributeError as exc:
        raise ValueError("{} strain has gaps or irregular sample times".format(detector)) from exc
    if not np.isfinite(dt) or dt <= 0:
        raise ValueError("{} strain has an invalid sample interval".format(detector))
    if float(strain.t0.value) > data_start or float(strain.span[1]) < data_end:
        raise ValueError("{} data must cover the full 128-second segment".format(detector))
    strain = strain.crop(data_start, data_end)
    values = np.asarray(strain.value)
    if (values.ndim != 1 or values.size == 0
            or not np.all(np.isfinite(values))):
        raise ValueError("{} strain contains nonfinite or missing samples".format(detector))
    expected_count = (data_end - data_start) / dt
    if not np.isclose(values.size, expected_count, rtol=0, atol=1e-6):
        raise ValueError("{} strain has gaps or incomplete sample coverage".format(detector))
    return strain, quality_segments


def quality_window_mask(quality_segments, merger_gps, gate=None, offsets=None,
                        delay_range=(0.0, 0.0), fit_window=None):
    """Validate the on-source gate and return the clean off-source window mask."""
    if gate is None:
        gate = (TIME_START, TIME_END)
    if offsets is None:
        offsets = BACKGROUND_START + np.arange(BACKGROUND_COUNT) * BACKGROUND_STEP
    offsets = np.asarray(offsets, dtype=float)
    mask = np.ones(len(offsets), dtype=bool)
    if quality_segments is None:
        return mask
    on_start = gate[0] + delay_range[0]
    on_end = gate[1] + delay_range[1]
    if fit_window is not None:
        on_start = min(on_start, fit_window[0])
        on_end = max(on_end, fit_window[1])
    on_start += merger_gps
    on_end += merger_gps
    background_starts = merger_gps + offsets + gate[0] + delay_range[0]
    background_ends = merger_gps + offsets + gate[1] + delay_range[1]
    for flag_name, segments in quality_segments.items():
        on_clean = False
        flag_mask = np.zeros(len(offsets), dtype=bool)
        for start, end in segments:
            on_clean |= start <= on_start and end >= on_end
            flag_mask |= (start <= background_starts) & (end >= background_ends)
        if not on_clean:
            raise RuntimeError("{} is not active over the on-source window".format(flag_name))
        mask &= flag_mask
    return mask


def subtract_ringdown(strain, merger_gps, mass=REFERENCE_REMNANT_MASS,
                      spin=REFERENCE_REMNANT_SPIN):
    """Fit and subtract a bounded damped sinusoid from post-merger samples."""
    dt = float(strain.dt.value)
    values = np.asarray(strain.value, dtype=float)
    if (not np.isfinite(dt) or dt <= 0 or values.ndim != 1
            or values.size < 2 or not np.all(np.isfinite(values))):
        raise ValueError("strain must be a finite sampled one-dimensional time series")
    relative_times = float(strain.t0.value) - merger_gps + np.arange(values.size) * dt
    scale = kerr_timescale(mass, spin) / kerr_timescale(
        REFERENCE_REMNANT_MASS, REFERENCE_REMNANT_SPIN
    )
    initial_frequency = qnm_frequency(mass, spin)
    frequency_bounds = (0.65 * initial_frequency, 1.35 * initial_frequency)
    if frequency_bounds[1] >= 0.5 / dt:
        raise ValueError("ringdown fit frequency bounds exceed the strain Nyquist frequency")
    fit_start, fit_end = ringdown_fit_window(mass, spin)
    fit_mask = (relative_times >= fit_start) & (relative_times <= fit_end)
    if np.count_nonzero(fit_mask) < 8:
        raise ValueError("strain does not contain enough samples in the ringdown fit window")
    fit_times = relative_times[fit_mask]
    fit_values = values[fit_mask]

    def damped_sinusoid(times, cosine_amplitude, sine_amplitude, tau, frequency):
        envelope = np.exp(-times / tau)
        phase = 2 * np.pi * frequency * times
        return envelope * (cosine_amplitude * np.cos(phase) + sine_amplitude * np.sin(phase))

    initial_tau = 0.004 * scale
    phase = 2 * np.pi * initial_frequency * fit_times
    envelope = np.exp(-fit_times / initial_tau)
    initial_amplitudes = np.linalg.lstsq(
        np.column_stack((envelope * np.cos(phase), envelope * np.sin(phase))),
        fit_values,
        rcond=None,
    )[0]
    parameters, _ = curve_fit(
        damped_sinusoid,
        fit_times,
        fit_values,
        p0=(*initial_amplitudes, initial_tau, initial_frequency),
        bounds=(
            (-np.inf, -np.inf, RINGDOWN_TAU_BOUNDS[0] * scale,
             frequency_bounds[0]),
            (np.inf, np.inf, RINGDOWN_TAU_BOUNDS[1] * scale,
             frequency_bounds[1]),
        ),
        maxfev=10000,
    )
    post_merger = relative_times >= 0
    residual_values = values.copy()
    residual_values[post_merger] -= damped_sinusoid(relative_times[post_merger], *parameters)
    return TimeSeries(
        residual_values,
        t0=strain.t0,
        dt=strain.dt,
        unit=strain.unit,
        channel=strain.channel,
        name=strain.name,
    )


def warp_windows(filtered, merger_gps, tau_0=TAU_0):
    """Taper, 8x upsample, then warp equal on- and off-source segments."""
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
    source_count = source_end - source_start + 1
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


class GlitchVetoError(ValueError):
    """The on-source window fails the background-calibrated glitch veto."""


def _veto_metrics(windows):
    windows = np.asarray(windows, dtype=float)
    if windows.ndim not in (2, 3) or not np.all(np.isfinite(windows)):
        raise ValueError("veto windows must be finite two- or three-dimensional arrays")
    rms = np.sqrt(np.mean(windows**2, axis=-1))
    peak = np.max(np.abs(windows), axis=-1)
    if windows.ndim == 3:
        rms = np.max(rms, axis=1)
        peak = np.max(peak, axis=1)
    return rms, peak


def _veto_limits(reference):
    """Fit robust five-sigma thresholds to a set of reference windows."""
    limits = []
    for metric in _veto_metrics(reference):
        center = np.median(metric)
        sigma = 1.4826 * np.median(np.abs(metric - center))
        if sigma == 0:
            sigma = np.std(metric, ddof=1)
        limits.append(center + 5 * sigma if sigma > 0 else center)
    return limits


def _window_veto_mask(windows, limits):
    metrics = _veto_metrics(windows)
    return (metrics[0] <= limits[0]) & (metrics[1] <= limits[1])


def _background_veto_mask(background):
    """Reject windows with robust five-sigma RMS or peak-amplitude outliers."""
    return _window_veto_mask(background, _veto_limits(background))


def _paired_veto(on_h1, on_l1, background_h1, background_l1, reference=None):
    """Apply identical detector-specific veto thresholds to trial and nulls."""
    if reference is None:
        reference = (np.concatenate((on_h1[None, ...], background_h1)),
                     np.concatenate((on_l1[None, ...], background_l1)))
    limits_h1 = _veto_limits(reference[0])
    limits_l1 = _veto_limits(reference[1])
    if (not _window_veto_mask(on_h1[None, ...], limits_h1)[0]
            or not _window_veto_mask(on_l1[None, ...], limits_l1)[0]):
        raise GlitchVetoError("on-source window fails the five-sigma glitch veto")
    return (_window_veto_mask(background_h1, limits_h1)
            & _window_veto_mask(background_l1, limits_l1))


def _negative_cross_spectrum(first, second):
    """Return -Re[FFT(first) FFT(second)*] as a one-sided cross spectrum."""
    first = np.asarray(first, dtype=float)
    second = np.asarray(second, dtype=float)
    if (first.shape != second.shape or first.ndim < 1 or first.shape[-1] < 4
            or not np.all(np.isfinite(first)) or not np.all(np.isfinite(second))):
        raise ValueError("cross-spectrum inputs must be equal-length finite series")
    window = np.hanning(first.shape[-1])
    first_fft = np.fft.rfft(
        (first - np.mean(first, axis=-1, keepdims=True)) * window, axis=-1
    )
    second_fft = np.fft.rfft(
        (second - np.mean(second, axis=-1, keepdims=True)) * window, axis=-1
    )
    cross = -np.real(first_fft * np.conj(second_fft))
    cross /= (1 / DU) * np.sum(window**2)
    cross[..., 1:-1 if first.shape[-1] % 2 == 0 else None] *= 2
    return np.fft.rfftfreq(first.shape[-1], d=DU), cross


def scanned_spectrum_comparison(on_h1, on_l1, background_h1, background_l1,
                                quality_h1, quality_l1):
    """Scan absolute real CSD over L1 delays for on-source and paired nulls."""
    on_h1 = np.asarray(on_h1)
    on_l1 = np.asarray(on_l1)
    background_h1 = np.asarray(background_h1)
    background_l1 = np.asarray(background_l1)
    quality_h1 = np.asarray(quality_h1)
    quality_l1 = np.asarray(quality_l1)
    if (on_h1.ndim != 1 or on_l1.ndim != 2 or background_h1.ndim != 2
            or background_l1.ndim != 3 or on_l1.shape[1:] != on_h1.shape
            or background_h1.shape[1:] != on_h1.shape
            or background_l1.shape != (on_l1.shape[0], *background_h1.shape)
            or quality_h1.shape != (background_h1.shape[0],)
            or quality_l1.shape != quality_h1.shape
            or quality_h1.dtype != bool or quality_l1.dtype != bool):
        raise ValueError("invalid delay-scan windows or quality masks")
    if any(not np.all(np.isfinite(x)) for x in
           (on_h1, on_l1, background_h1, background_l1)):
        raise ValueError("delay-scan windows must be finite")
    keep = quality_h1 & quality_l1
    clean_indices = np.flatnonzero(keep)
    if clean_indices.size < 2:
        raise ValueError("fewer than two paired windows pass data-quality checks")
    glitch_keep = _paired_veto(on_h1, on_l1, background_h1[keep],
                              np.moveaxis(background_l1[:, keep], 0, 1))
    keep[clean_indices] = glitch_keep
    indices = np.flatnonzero(keep)
    if indices.size < 2:
        raise ValueError("fewer than two paired windows survive the glitch veto")
    cross_on, cross_null = [], []
    for on, null in zip(on_l1, background_l1):
        frequencies, on_cross = _negative_cross_spectrum(on_h1, on)
        _, null_cross = _negative_cross_spectrum(background_h1[keep], null[keep])
        cross_on.append(np.abs(on_cross))
        cross_null.append(np.abs(null_cross))
    cross_on = np.max(cross_on, axis=0)
    cross_null = np.max(cross_null, axis=0)
    mean = np.mean(cross_null, axis=0)
    std = np.std(cross_null, axis=0, ddof=1)
    if np.any(~np.isfinite(std)) or np.any(std <= 0):
        raise ValueError("delay-scanned background standard deviation must be positive")
    on = (cross_on - mean) / std
    null = (cross_null - mean) / std
    index = np.argmin(np.abs(frequencies - 1))
    exceedances = np.count_nonzero(null[:, index] >= on[index])
    return frequencies, index, {
        "on": on, "background": null, "mean": np.mean(null, axis=0),
        "p95": np.percentile(null, 95, axis=0),
        "p99": np.percentile(null, 99, axis=0),
        "exceedances": int(exceedances), "p": (1 + exceedances) / (len(indices) + 1),
        "background_count": len(indices), "background_indices": indices,
    }


def spectrum_comparison(on_source, background, quality_masks=None):
    """Compare detector powers and a background-normalized coherent CSD."""
    powers, backgrounds, means = {}, {}, {}
    samples, windows = {}, {}
    frequencies = None
    count = None
    for detector in ("H1", "L1"):
        samples[detector] = np.asarray(on_source[detector])
        windows[detector] = np.asarray(background[detector])
        if (windows[detector].ndim != 2
                or windows[detector].shape[1:] != samples[detector].shape
                or (count is not None and windows[detector].shape[0] != count)):
            raise ValueError("detectors must have paired equal-length background windows")
        count = windows[detector].shape[0]
        if (not np.all(np.isfinite(samples[detector]))
                or not np.all(np.isfinite(windows[detector]))):
            raise ValueError("on-source and background strain must be finite")
    keep = np.ones(count, dtype=bool)
    if quality_masks is not None:
        for detector in ("H1", "L1"):
            mask = np.asarray(quality_masks[detector])
            if mask.shape != (count,) or mask.dtype != np.bool_:
                raise ValueError("each detector must have a boolean quality mask for its windows")
            keep &= mask
    if np.count_nonzero(keep) < 2:
        raise ValueError("fewer than two paired background windows pass data-quality checks")
    clean_indices = np.flatnonzero(keep)
    glitch_keep = _paired_veto(samples["H1"], samples["L1"], windows["H1"][keep],
                              windows["L1"][keep])
    keep[clean_indices] = glitch_keep
    background_count = int(np.count_nonzero(keep))
    if background_count < 2:
        raise ValueError("fewer than two clean paired background windows remain after veto")
    for detector in ("H1", "L1"):
        bins, powers[detector] = power_spectrum(samples[detector])
        _, backgrounds[detector] = power_spectrum(windows[detector][keep])
        if frequencies is not None and not np.array_equal(frequencies, bins):
            raise ValueError("detectors must use the same warped grid")
        frequencies = bins
        means[detector] = np.mean(backgrounds[detector], axis=0)
        if np.any(~np.isfinite(means[detector])) or np.any(means[detector] <= 0):
            raise ValueError("background mean power must be finite and positive in every bin")
    _, cross_on = _negative_cross_spectrum(on_source["H1"], on_source["L1"])
    _, cross_background = _negative_cross_spectrum(
        background["H1"][keep], background["L1"][keep]
    )
    cross_mean = np.mean(cross_background, axis=0)
    cross_std = np.std(cross_background, axis=0, ddof=1)
    if np.any(~np.isfinite(cross_std)) or np.any(cross_std <= 0):
        raise ValueError("coherent background standard deviation must be finite and positive")
    powers["H1+L1"] = (cross_on - cross_mean) / cross_std
    backgrounds["H1+L1"] = (cross_background - cross_mean) / cross_std
    normalized = {detector: powers[detector] / means[detector]
                  for detector in ("H1", "L1")}
    normalized_background = {
        detector: backgrounds[detector] / means[detector] for detector in ("H1", "L1")
    }
    powers["H1"], powers["L1"] = normalized["H1"], normalized["L1"]
    backgrounds["H1"], backgrounds["L1"] = (
        normalized_background["H1"], normalized_background["L1"]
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
            "p": (1 + exceedances) / (background_count + 1),
            "background_count": background_count,
            "background_indices": np.flatnonzero(keep),
        }
    return frequencies, index, results


def fibonacci_markers(u_min, u_max, tau_0=TAU_0, gate=(TIME_START, TIME_END)):
    """Yield full-sequence physical arrivals visible in the exact-u plot."""
    maximum = gate[1] / tau_0
    sequence = fibonacci_sequence_until(maximum)
    for n, arrival in enumerate(sequence, start=1):
        time = arrival * tau_0
        if gate[0] <= time <= gate[1]:
            coordinate = float(exact_fibonacci_coordinate([time], tau_0)[0])
            if u_min <= coordinate <= u_max:
                yield n, arrival, coordinate


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--h1-data", type=Path, help="local 128s+ GWOSC H1 HDF5 or text.gz")
    parser.add_argument("--l1-data", type=Path, help="local 128s+ GWOSC L1 HDF5 or text.gz")
    parser.add_argument(
        "--skip-dq", action="store_true",
        help="skip GWOSC data-quality and hardware-injection flag checks",
    )
    args = parser.parse_args()
    on_source, background, quality_masks = {}, {}, {}
    mass, spin = 61.5 * 1.10, 0.68
    tau = kerr_timescale(mass, spin)
    gate = adaptive_gate(tau)
    offsets = background_offsets(gate)
    delays = np.linspace(-DELAY_LIMIT, DELAY_LIMIT, round(2 * DELAY_LIMIT / DELAY_STEP) + 1)
    reference_gps = MERGER_GPS["H1"]
    reference_grid = None
    for detector, path in (("H1", args.h1_data), ("L1", args.l1_data)):
        strain, quality_segments = load_strain(detector, path, skip_dq=args.skip_dq)
        delay_range = (0, 0) if detector == "H1" else (-DELAY_LIMIT, DELAY_LIMIT)
        quality_masks[detector] = quality_window_mask(
            quality_segments, reference_gps, gate, offsets, delay_range,
            ringdown_fit_window(mass, spin)
        )
        whitened = strain.whiten(fftlength=4, overlap=2)
        residual = subtract_ringdown(whitened, reference_gps, mass, spin)
        filtered = residual.bandpass(35, PASSBAND_HIGH)
        u, coordinate_times, on_source[detector], background[detector] = scan_windows(
            filtered, reference_gps, tau, offsets, [0.0] if detector == "H1" else delays
        )
        if reference_grid is not None and not np.array_equal(reference_grid, u):
            raise ValueError("detectors must use the same warped grid")
        reference_grid = u
    frequencies, index, joint = scanned_spectrum_comparison(
        on_source["H1"][0], on_source["L1"], background["H1"][0], background["L1"],
        quality_masks["H1"], quality_masks["L1"],
    )
    center = len(delays) // 2
    kept = joint["background_indices"]
    results = {"H1+L1": joint}
    for detector, delay_index in (("H1", 0), ("L1", center)):
        _, on_power = power_spectrum(on_source[detector][delay_index])
        _, null_power = power_spectrum(background[detector][delay_index][kept])
        mean = np.mean(null_power, axis=0)
        if np.any(~np.isfinite(mean)) or np.any(mean <= 0):
            raise ValueError("background mean power must be positive")
        on_power /= mean
        null_power /= mean
        exceedances = np.count_nonzero(null_power[:, index] >= on_power[index])
        results[detector] = {
            "on": on_power, "mean": np.mean(null_power, axis=0),
            "p95": np.percentile(null_power, 95, axis=0),
            "p99": np.percentile(null_power, 99, axis=0),
            "p": (1 + exceedances) / (len(kept) + 1), "exceedances": exceedances,
            "background_count": len(kept),
        }

    fig, (ax_time, ax_power, ax_joint) = plt.subplots(3, 1, figsize=(11, 12))
    ax_time.plot(u, on_source["H1"][0], linewidth=1, label="H1")
    ax_time.plot(u, on_source["L1"][center], linewidth=1, alpha=0.8, label="L1 (zero delay)")
    for n, arrival, coordinate in fibonacci_markers(u[0], u[-1], tau, gate):
        ax_time.axvline(coordinate, color="tab:orange", linestyle="--", alpha=0.6)
        ax_time.text(coordinate, 0.98, "F{}={}".format(n, arrival),
                     transform=ax_time.get_xaxis_transform(),
                     rotation=90, va="top", ha="right", fontsize=8)
    ax_time.set_xlabel(r"Exact piecewise Fibonacci coordinate $u_{\rm exact}$")
    ax_time.set_ylabel("Whitened strain")
    ax_time.set_title("GW150914: adaptive gate; F1=F2=1")
    ax_time.legend(loc="lower right")

    for detector in ("H1", "L1"):
        result = results[detector]
        line, = ax_power.plot(frequencies, result["on"] / result["mean"], label=detector)
        ax_power.plot(frequencies, result["p95"] / result["mean"], linestyle="--",
                      color=line.get_color(), alpha=0.8, label=detector + " 95%")
        ax_power.plot(frequencies, result["p99"] / result["mean"], linestyle=":",
                      color=line.get_color(), alpha=0.8, label=detector + " 99%")
    ax_power.set_ylabel("Power / off-source mean")
    ax_power.set_title(
        "Detector spectra ({} clean off-source windows)".format(
            results["H1+L1"]["background_count"]
        )
    )
    result = results["H1+L1"]
    ax_joint.plot(frequencies, result["on"], label="Coincident statistic")
    ax_joint.plot(frequencies, result["mean"], label="Off-source mean")
    ax_joint.plot(frequencies, result["p95"], linestyle="--", label="95th percentile")
    ax_joint.plot(frequencies, result["p99"], linestyle=":", label="99th percentile")
    ax_joint.set_ylabel("Scanned absolute real CSD (z-score)")
    ax_joint.set_title("Delay-scanned H1–L1 background")
    ax_joint.axhline(0, color="gray", linewidth=0.8, alpha=0.7)
    for axis in (ax_power, ax_joint):
        axis.axvline(1.0, color="black", linestyle="-.", label=r"$k_u=1$")
        axis.set_xlim(0, 5)
        axis.set_xlabel(r"Fibonacci frequency $k_u$ (cycles per unit $u$)")
    ax_power.set_yscale("log")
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
              "99th = {:.6g}; empirical p = {:.6f} ({} of {} exceedances)".format(
                  detector, result["on"][index], result["mean"][index], result["p95"][index],
                  result["p99"][index], result["p"], result["exceedances"],
                  result["background_count"]))
    print("H1 and L1 statistics are normalized one-sided PSD; H1+L1 is the "
          "delay-scanned absolute real CSD in off-source standard deviations.")
    print("Empirical p = (1 + off-source values >= on-source) / (clean windows + 1) "
          "at the fixed bin.")
    print("Data-quality checks and glitch veto retained {} of {} paired windows.".format(
        results["H1+L1"]["background_count"], len(offsets)))
    print("GWOSC DATA and NO_CBC_HW_INJ flags are checked for fetched data unless "
          "--skip-dq is used; local files are not queried.")
    print("Tukey alpha = {:.2f}; upsample factor = {}.".format(TUKEY_ALPHA, UPSAMPLE_FACTOR))
    print("The adaptive warp is oversampled and low-pass filtered before "
          "decimation to the uniform-grid Nyquist of {:.3f} cycles/u.".format(0.5 / DU))
    print("Saved comparison plot to {}".format(OUTPUT_PATH))


if __name__ == "__main__":
    main()
