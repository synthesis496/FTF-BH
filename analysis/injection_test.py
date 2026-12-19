#!/usr/bin/env python3
"""Monte Carlo null and Fibonacci-echo injections through the fixed warp test."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from gwpy.timeseries import TimeSeries
from scipy.stats import beta

import fibonacci_time_warp as warp
import catalog_scanner as catalog


ROOT = Path(__file__).resolve().parents[1]
FIGURE_PATH = ROOT / "analysis" / "injection_test_results.png"
SUMMARY_PATH = ROOT / "results" / "injection_summary.csv"
TRIALS = 50
SEED = 496
SAMPLE_RATE = 4096
RINGDOWN_AMPLITUDE = 5.0
ECHO_AMPLITUDE = 5.0
GAMMA = 0.7
TAU_KERR = catalog.kerr_timescale(62.0, 0.67)
ECHO_SIGMA = 2 * TAU_KERR


def injection_waveform(relative_times, with_echo):
    """Return a ringdown and optionally the fixed damped Gaussian echo train."""
    times = np.asarray(relative_times)
    signal = np.zeros_like(times)
    post = times >= 0
    t = times[post]
    signal[post] = RINGDOWN_AMPLITUDE * np.exp(-t / 0.004) * np.cos(2 * np.pi * 250 * t)
    if with_echo:
        for n, arrival in enumerate(
                warp.fibonacci_sequence_until(
                    (warp.adaptive_gate(TAU_KERR)[1] + 5 * ECHO_SIGMA) / TAU_KERR
                ),
                start=1):
            delta = t - arrival * TAU_KERR
            signal[post] += (ECHO_AMPLITUDE * GAMMA**n * np.exp(-(delta / ECHO_SIGMA)**2)
                             * np.cos(2 * np.pi * 250 * delta))
    return signal


def run_trial(noise, with_echo):
    """Apply the same filtering, subtraction, warping and statistic as the data."""
    on_source, background = {}, {}
    gps_reference = warp.MERGER_GPS["H1"]
    offsets = warp.background_offsets(warp.adaptive_gate(TAU_KERR))
    delays = np.linspace(-warp.DELAY_LIMIT, warp.DELAY_LIMIT,
                         round(2 * warp.DELAY_LIMIT / warp.DELAY_STEP) + 1)
    for detector in ("H1", "L1"):
        gps = warp.MERGER_GPS[detector]
        relative = warp.DATA_START - gps + np.arange(noise[detector].size) / SAMPLE_RATE
        sign = 1 if detector == "H1" else -1
        values = noise[detector] + sign * injection_waveform(relative, with_echo)
        strain = TimeSeries(values, t0=warp.DATA_START, sample_rate=SAMPLE_RATE)
        residual = warp.subtract_ringdown(strain, gps_reference)
        filtered = residual.bandpass(35, warp.PASSBAND_HIGH)
        _, _, on_source[detector], background[detector] = warp.scan_windows(
            filtered, gps_reference, TAU_KERR, offsets,
            [0.0] if detector == "H1" else delays
        )
    keep = np.ones(len(offsets), dtype=bool)
    return warp.scanned_spectrum_comparison(
        on_source["H1"][0], on_source["L1"], background["H1"][0],
        background["L1"], keep, keep,
    )


def run_suite(trials=TRIALS, seed=SEED):
    """Use independent detector noise and paired realizations across conditions."""
    if trials < 1:
        raise ValueError("trials must be positive")
    rng = np.random.default_rng(seed)
    output = {"null": [], "echo": []}
    for _ in range(trials):
        noise = {detector: rng.normal(size=128 * SAMPLE_RATE) for detector in ("H1", "L1")}
        for condition, with_echo in (("null", False), ("echo", True)):
            frequencies, index, result = run_trial(noise, with_echo)
            output[condition].append({
                "z": float(result["on"][index]), "p": float(result["p"]),
                "spectrum": result["on"], "background_count": result["background_count"],
            })
    return frequencies, index, output


def save_results(frequencies, index, output, figure_path=FIGURE_PATH, summary_path=SUMMARY_PATH,
                 seed=SEED):
    rows = []
    for condition, trials in output.items():
        z = np.array([trial["z"] for trial in trials])
        p = np.array([trial["p"] for trial in trials])
        detections = int(np.count_nonzero(p <= 0.05))
        total = len(trials)
        low = 0.0 if detections == 0 else beta.ppf(0.025, detections, total - detections + 1)
        high = 1.0 if detections == total else beta.ppf(0.975, detections + 1, total - detections)
        rows.append({
            "condition": condition, "seed": seed, "trials": total,
            "k_u_bin": frequencies[index], "mean_z": np.mean(z), "median_z": np.median(z),
            "median_p": np.median(p), "p_le_0_05_count": detections,
            "p_le_0_05_fraction": detections / total,
            "fraction_95_low": low, "fraction_95_high": high,
            "min_background_count": min(trial["background_count"] for trial in trials),
            "sample_rate_hz": SAMPLE_RATE, "tau_kerr_seconds": TAU_KERR,
            "ringdown_frequency_hz": 250.0, "ringdown_damping_seconds": 0.004,
            "ringdown_amplitude": RINGDOWN_AMPLITUDE, "echo_amplitude": ECHO_AMPLITUDE,
            "echo_gamma": GAMMA, "echo_width_seconds": ECHO_SIGMA,
            "gate_start_seconds": warp.adaptive_gate(TAU_KERR)[0],
            "gate_end_seconds": warp.adaptive_gate(TAU_KERR)[1],
            "delay_limit_seconds": warp.DELAY_LIMIT,
            "delay_step_seconds": warp.DELAY_STEP,
        })
    with Path(summary_path).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    fig, (ax_hist, ax_spectrum) = plt.subplots(1, 2, figsize=(12, 4.5))
    edges = np.histogram_bin_edges(
        [trial["z"] for trials in output.values() for trial in trials], bins=15
    )
    for condition, trials in output.items():
        z = [trial["z"] for trial in trials]
        spectra = np.stack([trial["spectrum"] for trial in trials])
        ax_hist.hist(z, bins=edges, alpha=0.5, label=condition)
        ax_spectrum.plot(frequencies, np.mean(spectra, axis=0), label=condition)
    ax_hist.set_xlabel("Delay-scanned absolute real CSD z-score at fixed bin")
    ax_hist.set_ylabel("Trials")
    ax_hist.legend()
    ax_spectrum.axvline(frequencies[index], color="black", linestyle="--", label="Test bin")
    ax_spectrum.set_xlim(0, 5)
    ax_spectrum.set_xlabel(r"$k_u$ (cycles/$u$)")
    ax_spectrum.set_ylabel("Mean delay-scanned CSD z-score")
    ax_spectrum.legend()
    fig.tight_layout()
    fig.savefig(figure_path, dpi=150)
    plt.close(fig)
    return rows


def main():
    frequencies, index, output = run_suite()
    rows = save_results(frequencies, index, output)
    for row in rows:
        print(f"{row['condition']}: mean z={row['mean_z']:.3f}, "
              f"p<=0.05: {row['p_le_0_05_count']}/{row['trials']} "
              f"(95% interval {row['fraction_95_low']:.3f}–{row['fraction_95_high']:.3f})")
    print("A finite simulation estimates error and recovery rates; it cannot prove absence "
          "of bias or generalize beyond this injected waveform and noise model.")
    print(f"Saved {SUMMARY_PATH} and {FIGURE_PATH}")


if __name__ == "__main__":
    main()
