#!/usr/bin/env python3
"""Test the fixed Fibonacci warp in four binary black hole mergers."""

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

import fibonacci_time_warp as warp


ROOT = Path(__file__).resolve().parents[1]
# name: (remnant mass in solar masses, remnant dimensionless spin, merger GPS times)
EVENTS = {
    "GW150914": (62.0, 0.67, {"H1": 1126259462.4000, "L1": 1126259462.3931}),
    "GW151226": (20.8, 0.74, {"H1": 1135136350.6480, "L1": 1135136350.6469}),
    "GW170104": (48.7, 0.64, {"H1": 1167559936.6000, "L1": 1167559936.5970}),
    "GW170814": (53.2, 0.70, {"H1": 1186741861.5270, "L1": 1186741861.5350}),
}
DETECTORS = ("H1", "L1")
FIGURE_PATH = ROOT / "analysis" / "multi_event_comparison.png"
SUMMARY_PATH = ROOT / "results" / "multi_event_summary.csv"


def kerr_timescale(mass, spin):
    """Return G M / c^3 * (1 + sqrt(1 - chi^2)) in seconds."""
    if not (np.isfinite(mass) and mass > 0):
        raise ValueError("mass must be finite and positive")
    if not (np.isfinite(spin) and 0 <= spin < 1):
        raise ValueError("spin must satisfy 0 <= chi < 1")
    return G * mass * warp.SOLAR_MASS_KG / c**3 * (1 + math.sqrt(1 - spin**2))


def analyze_event(name, mass, spin, merger_gps, data_dir=None, skip_dq=False):
    """Apply the ringdown-subtracted coherent test at the fixed Kerr timescale."""
    tau_kerr = kerr_timescale(mass, spin)
    data_start = math.floor(merger_gps["H1"]) - 112
    data_end = data_start + 128
    on_source, background, quality_masks = {}, {}, {}
    reference_grid = None
    for detector in DETECTORS:
        path = None if data_dir is None else data_dir / f"{name}_{detector}.hdf5"
        strain, quality_segments = warp.load_strain(
            detector, path, data_start, data_end, skip_dq=skip_dq
        )
        quality_masks[detector] = warp.quality_window_mask(
            quality_segments, merger_gps[detector]
        )
        filtered = strain.whiten(fftlength=4, overlap=2).bandpass(35, warp.PASSBAND_HIGH)
        filtered = warp.subtract_ringdown(filtered, merger_gps[detector])
        u, _, on_source[detector], background[detector] = warp.warp_windows(
            filtered, merger_gps[detector], tau_kerr
        )
        if reference_grid is not None and not np.array_equal(reference_grid, u):
            raise ValueError(f"{name}: detectors must use the same warped grid")
        reference_grid = u
    frequencies, index, results = warp.spectrum_comparison(on_source, background, quality_masks)
    return {
        "name": name, "mass": mass, "spin": spin, "tau_kerr": tau_kerr, "gps": merger_gps,
        "start": data_start, "end": data_end,
        "frequencies": frequencies, "index": index,
        "coincidence": results["H1+L1"],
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


def save_summary(events, stack, path=SUMMARY_PATH):
    fields = [
        "event", "remnant_mass_solar", "remnant_spin", "tau_kerr_seconds", "h1_merger_gps",
        "l1_merger_gps", "data_start_gps", "data_end_gps", "k_u_bin",
        "on_source", "background_mean", "background_p95", "background_p99",
        "background_count", "exceedances", "empirical_p", "fisher_statistic", "fisher_p",
    ]
    rows = []
    for event in events:
        result, i = event["coincidence"], event["index"]
        rows.append({
            "event": event["name"], "remnant_mass_solar": event["mass"],
            "remnant_spin": event["spin"], "tau_kerr_seconds": event["tau_kerr"], "h1_merger_gps": event["gps"]["H1"],
            "l1_merger_gps": event["gps"]["L1"], "data_start_gps": event["start"],
            "data_end_gps": event["end"], "k_u_bin": event["frequencies"][i],
            "on_source": result["on"][i], "background_mean": result["mean"][i],
            "background_p95": result["p95"][i], "background_p99": result["p99"][i],
            "background_count": result["background_count"],
            "exceedances": result["exceedances"], "empirical_p": result["p"],
        })
    i = stack["index"]
    rows.append({
        "event": "stack", "k_u_bin": stack["frequencies"][i],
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


def save_figure(events, stack, path=FIGURE_PATH):
    fig, axes = plt.subplots(3, 2, figsize=(13, 12), constrained_layout=True)
    for axis, event in zip(axes.flat, events):
        result = event["coincidence"]
        plot_spectrum(axis, event["frequencies"], result, event["name"], event["index"])
    plot_spectrum(axes.flat[4], stack["frequencies"], stack, "Four-event stack", stack["index"])
    axes.flat[5].axis("off")
    handles, labels = axes.flat[4].get_legend_handles_labels()
    axes.flat[5].legend(handles, labels, loc="center")
    fig.savefig(path, dpi=150)
    plt.close(fig)


def plot_spectrum(axis, frequencies, result, title, index):
    axis.plot(frequencies, result["on"], label="On-source")
    axis.plot(frequencies, result["p95"], "--", label="Background 95th")
    axis.plot(frequencies, result["p99"], ":", label="Background 99th")
    axis.axvline(frequencies[index], color="black", linestyle="-.", label="Test bin")
    axis.set_xlim(0, 5)
    axis.set_xlabel(r"$k_u$ (cycles/$u$)")
    axis.set_ylabel("Coherent CSD (off-source z-score)")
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
    events = [analyze_event(name, mass, spin, gps, args.data_dir, args.skip_dq)
              for name, (mass, spin, gps) in EVENTS.items()]
    stack = stack_events(events)
    save_summary(events, stack)
    save_figure(events, stack)
    for event in events:
        result, i = event["coincidence"], event["index"]
        print(f"{event['name']}: chi={event['spin']}, tau_Kerr={event['tau_kerr']:.9g} s, "
              f"k={event['frequencies'][i]:.6f}, on={result['on'][i]:.6g}, "
              f"p={result['p']:.6g} ({result['exceedances']}/"
              f"{result['background_count']} exceedances)")
    print(f"Stack: k={stack['frequencies'][stack['index']]:.6f}, "
          f"on={stack['on'][stack['index']]:.6g}, p={stack['p']:.6g} "
          f"({stack['exceedances']}/{stack['background_count']} exceedances); "
          f"Fisher X2={stack['fisher_statistic']:.6g}, p={stack['fisher_p']:.6g}")
    print("H1+L1 statistics are sign-corrected coherent CSD z-scores.")
    print("GWOSC DATA and NO_CBC_HW_INJ flags are checked for fetched data unless "
          "--skip-dq is used; local files are not queried.")
    print(f"Saved {SUMMARY_PATH} and {FIGURE_PATH}")


if __name__ == "__main__":
    main()
