#!/usr/bin/env python3
"""Scan two fixed four-event catalogs with a common Fibonacci-warp pipeline."""

import argparse
import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.constants import G, c
from scipy.stats import chi2
from gwosc.datasets import event_gps

import fibonacci_time_warp as warp


ROOT = Path(__file__).resolve().parents[1]
# GWTC-2.1 source-frame remnant mass multiplied by (1 + median redshift).
# These products are approximations, not detector-frame posterior medians.
EVENTS = {
    "GW150914": (61.5 * 1.10, 0.68, {"H1": 1126259462.4000, "L1": 1126259462.3931}),
    "GW151226": (20.7 * 1.10, 0.75, {"H1": 1135136350.6480, "L1": 1135136350.6469}),
    "GW170104": (47.5 * 1.22, 0.67, {"H1": 1167559936.6000, "L1": 1167559936.5970}),
    "GW170814": (53.2 * 1.13, 0.72, {"H1": 1186741861.5270, "L1": 1186741861.5350}),
}
O3_EVENTS = {
    "GW190521": (147.4 * 1.56, 0.62),
    "GW190519_153544": (100.0 * 1.45, 0.79),
    "GW190706_222641": (107.3 * 1.60, 0.78),
    "GW190828_063405": (54.3 * 1.38, 0.74),
}
DETECTORS = ("H1", "L1")
FIGURE_PATH = ROOT / "analysis" / "catalog_comparison.png"
SUMMARY_PATH = ROOT / "results" / "catalog_summary.csv"


def kerr_timescale(mass, spin):
    """Return G M / c^3 * (1 + sqrt(1 - chi^2)) in seconds."""
    return warp.kerr_timescale(mass, spin)


def analyze_event(name, mass, spin, merger_gps, data_dir=None, skip_dq=False):
    """Apply the ringdown-subtracted coherent test at the fixed Kerr timescale."""
    tau_kerr = kerr_timescale(mass, spin)
    data_start = math.floor(merger_gps["H1"]) - 112
    data_end = data_start + 128
    on_source, background, quality_masks = {}, {}, {}
    gate = warp.adaptive_gate(tau_kerr)
    offsets = warp.background_offsets(gate)
    delays = np.linspace(-warp.DELAY_LIMIT, warp.DELAY_LIMIT,
                         round(2 * warp.DELAY_LIMIT / warp.DELAY_STEP) + 1)
    reference_grid = None
    for detector in DETECTORS:
        path = None if data_dir is None else data_dir / f"{name}_{detector}.hdf5"
        strain, quality_segments = warp.load_strain(
            detector, path, data_start, data_end, skip_dq=skip_dq
        )
        delay_range = (0, 0) if detector == "H1" else (-warp.DELAY_LIMIT, warp.DELAY_LIMIT)
        quality_masks[detector] = warp.quality_window_mask(
            quality_segments, merger_gps[detector], gate, offsets, delay_range,
            warp.ringdown_fit_window(mass, spin)
        )
        whitened = strain.whiten(fftlength=4, overlap=2)
        residual = warp.subtract_ringdown(whitened, merger_gps[detector], mass, spin)
        filtered = residual.bandpass(35, warp.PASSBAND_HIGH)
        scan_delays = [0.0] if detector == "H1" else delays
        u, _, on_source[detector], background[detector] = warp.scan_windows(
            filtered, merger_gps[detector], tau_kerr, offsets, scan_delays
        )
        if reference_grid is not None and not np.array_equal(reference_grid, u):
            raise ValueError(f"{name}: detectors must use the same warped grid")
        reference_grid = u
    frequencies, index, result = warp.scanned_spectrum_comparison(
        on_source["H1"][0], on_source["L1"], background["H1"][0], background["L1"],
        quality_masks["H1"], quality_masks["L1"],
    )
    return {
        "name": name, "mass": mass, "spin": spin, "tau_kerr": tau_kerr, "gps": merger_gps,
        "start": data_start, "end": data_end,
        "frequencies": frequencies, "index": index,
        "coincidence": result,
        "gate": gate, "background_offsets": offsets,
    }


def stack_events(events, catalog_names=None):
    """Interpolate event spectra to the first event's grid and average paired trials."""
    if catalog_names is None:
        catalog_names = tuple(EVENTS)
    if len(events) != len(catalog_names) or [event["name"] for event in events] != list(catalog_names):
        raise ValueError("the stack requires the complete fixed catalog in order")
    upper = min(event["frequencies"][-1] for event in events)
    grid = events[0]["frequencies"]
    grid = grid[grid <= upper]
    if grid.size < 2 or grid[-1] < 1:
        raise ValueError("event spectra must cover the fixed k_u=1 test")
    ons, nulls, trial_indices = [], [], []
    for event in events:
        frequencies = event["frequencies"]
        result = event["coincidence"]
        background = np.asarray(result["background"])
        indices = np.asarray(
            result.get("background_indices", np.arange(background.shape[0])), dtype=int
        )
        if (frequencies[0] > grid[0] or np.any(np.diff(frequencies) <= 0)
                or background.ndim != 2 or background.shape[1] != frequencies.size
                or background.shape[0] < 2 or indices.shape != (background.shape[0],)
                or np.any(np.diff(indices) <= 0)
                or np.asarray(result["on"]).shape != frequencies.shape
                or not np.all(np.isfinite(background))
                or not np.all(np.isfinite(result["on"]))):
            raise ValueError("invalid event spectrum or background")
        ons.append(np.interp(grid, frequencies, result["on"]))
        nulls.append(background)
        trial_indices.append(indices)
    common_indices = trial_indices[0]
    for indices in trial_indices[1:]:
        common_indices = np.intersect1d(common_indices, indices, assume_unique=True)
    if common_indices.size < 2:
        raise ValueError("fewer than two paired clean background trials remain for the stack")
    aligned_nulls = []
    for event, indices, background in zip(events, trial_indices, nulls):
        row_indices = np.searchsorted(indices, common_indices)
        aligned_nulls.append(np.stack([
            np.interp(grid, event["frequencies"], background[row])
            for row in row_indices
        ]))
    on = np.mean(ons, axis=0)
    null = np.mean(aligned_nulls, axis=0)
    index = np.argmin(np.abs(grid - 1.0))
    exceedances = np.count_nonzero(null[:, index] >= on[index])
    p_values = np.array([event["coincidence"]["p"] for event in events])
    if np.any(~np.isfinite(p_values)) or np.any(p_values <= 0) or np.any(p_values > 1):
        raise ValueError("event p-values must be finite and in (0, 1]")
    fisher = -2 * np.sum(np.log(p_values))
    return {
        "frequencies": grid, "index": index, "on": on, "background": null,
        "p95": np.percentile(null, 95, axis=0),
        "p99": np.percentile(null, 99, axis=0),
        "exceedances": exceedances, "p": (1 + exceedances) / (common_indices.size + 1),
        "background_count": int(common_indices.size),
        "background_indices": common_indices,
        "fisher_statistic": fisher, "fisher_p": chi2.sf(fisher, 2 * len(events)),
    }


def save_summary(events, stacks, path=SUMMARY_PATH):
    fields = [
        "event", "detector_frame_mass_solar", "remnant_spin", "tau_kerr_seconds",
        "qnm_frequency_hz", "gate_start_seconds", "gate_end_seconds", "h1_reference_gps",
        "l1_reference_gps", "data_start_gps", "data_end_gps", "k_u_bin",
        "on_source", "background_mean", "background_p95", "background_p99",
        "background_count", "exceedances", "empirical_p", "fisher_statistic", "fisher_p",
    ]
    rows = []
    for event in events:
        result, i = event["coincidence"], event["index"]
        rows.append({
            "event": event["name"], "detector_frame_mass_solar": event["mass"],
            "remnant_spin": event["spin"], "tau_kerr_seconds": event["tau_kerr"],
            "qnm_frequency_hz": warp.qnm_frequency(event["mass"], event["spin"]),
            "gate_start_seconds": event["gate"][0], "gate_end_seconds": event["gate"][1],
            "h1_reference_gps": event["gps"]["H1"],
            "l1_reference_gps": event["gps"]["L1"], "data_start_gps": event["start"],
            "data_end_gps": event["end"], "k_u_bin": event["frequencies"][i],
            "on_source": result["on"][i], "background_mean": result["mean"][i],
            "background_p95": result["p95"][i], "background_p99": result["p99"][i],
            "background_count": result["background_count"],
            "exceedances": result["exceedances"], "empirical_p": result["p"],
        })
    for label, stack in stacks.items():
        i = stack["index"]
        rows.append({
            "event": label, "k_u_bin": stack["frequencies"][i],
            "on_source": stack["on"][i], "background_mean": np.mean(stack["background"][:, i]),
            "background_p95": stack["p95"][i], "background_p99": stack["p99"][i],
            "background_count": stack["background_count"],
            "exceedances": stack["exceedances"], "empirical_p": stack["p"],
            "fisher_statistic": stack["fisher_statistic"], "fisher_p": stack["fisher_p"],
        })
    with path.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def save_figure(events, stacks, path=FIGURE_PATH):
    fig, axes = plt.subplots(4, 3, figsize=(16, 16), constrained_layout=True)
    for axis, event in zip(axes.flat, events):
        result = event["coincidence"]
        plot_spectrum(axis, event["frequencies"], result, event["name"], event["index"])
    for axis, (label, stack) in zip(axes.flat[8:11], stacks.items()):
        plot_spectrum(axis, stack["frequencies"], stack, label, stack["index"])
    axes.flat[11].axis("off")
    handles, labels = axes.flat[8].get_legend_handles_labels()
    axes.flat[11].legend(handles, labels, loc="center")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_spectrum(axis, frequencies, result, title, index):
    axis.plot(frequencies, result["on"], label="On-source")
    axis.plot(frequencies, result["p95"], "--", label="Background 95th")
    axis.plot(frequencies, result["p99"], ":", label="Background 99th")
    axis.axvline(frequencies[index], color="black", linestyle="-.", label="Test bin")
    axis.set_xlim(0, 5)
    axis.set_xlabel(r"$k_u$ (cycles/$u$)")
    axis.set_ylabel("Delay-scanned absolute real CSD (z-score)")
    axis.set_title(f"{title}: k={frequencies[index]:.4f}, p={result['p']:.4f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--data-dir", type=Path,
        help="directory containing EVENT_H1.hdf5 and EVENT_L1.hdf5 GWOSC files",
    )
    parser.add_argument(
        "--skip-dq", action="store_true",
        help="skip GWOSC data-quality and hardware-injection flag checks",
    )
    args = parser.parse_args()
    if set(EVENTS) & set(O3_EVENTS):
        raise ValueError("the out-of-sample catalog overlaps the initial catalog")
    catalog = []
    for name, (mass, spin, gps) in EVENTS.items():
        catalog.append((name, mass, spin, gps["H1"]))
    for name, (mass, spin) in O3_EVENTS.items():
        catalog.append((name, mass, spin, float(event_gps(name))))
    events = [analyze_event(name, mass, spin, {"H1": gps, "L1": gps},
                            args.data_dir, args.skip_dq)
              for name, mass, spin, gps in catalog]
    stacks = {
        "Initial four": stack_events(events[:4], tuple(EVENTS)),
        "O3 four": stack_events(events[4:], tuple(O3_EVENTS)),
        "Combined eight": stack_events(events, tuple(EVENTS) + tuple(O3_EVENTS)),
    }
    save_summary(events, stacks)
    save_figure(events, stacks)
    for event in events:
        result, i = event["coincidence"], event["index"]
        print(f"{event['name']}: chi={event['spin']}, tau_Kerr={event['tau_kerr']:.9g} s, "
              f"k={event['frequencies'][i]:.6f}, on={result['on'][i]:.6g}, "
              f"p={result['p']:.6g} ({result['exceedances']}/"
              f"{result['background_count']} exceedances)")
    for name, stack in stacks.items():
        print(f"{name}: k={stack['frequencies'][stack['index']]:.6f}, "
              f"on={stack['on'][stack['index']]:.6g}, p={stack['p']:.6g} "
              f"({stack['exceedances']}/{stack['background_count']} exceedances); "
              f"Fisher X2={stack['fisher_statistic']:.6g}, p={stack['fisher_p']:.6g}")
    print("H1+L1 statistics scan the absolute real CSD over +/-10 ms.")
    print("GWOSC DATA and NO_CBC_HW_INJ flags are checked for fetched data unless "
          "--skip-dq is used; local files are not queried.")
    print(f"Saved {SUMMARY_PATH} and {FIGURE_PATH}")


if __name__ == "__main__":
    main()
