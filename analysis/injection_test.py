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
HARMONICS = (1.0, 2.0, 3.0)
PSD_WINDOWS = 100
KNOWN_DELAY = warp.MERGER_GPS["L1"] - warp.MERGER_GPS["H1"]


def coherent_harmonic_comparison(on_h1, on_l1, background_h1, background_l1,
                                 template, psd_windows=PSD_WINDOWS):
    """Cross-correlate PSD-weighted, template-phased harmonic projections."""
    on_h1 = np.asarray(on_h1, dtype=float)
    on_l1 = np.asarray(on_l1, dtype=float)
    background_h1 = np.asarray(background_h1, dtype=float)
    background_l1 = np.asarray(background_l1, dtype=float)
    template = np.asarray(template, dtype=float)
    if (on_h1.ndim != 1 or on_l1.ndim != 2 or len(on_l1) == 0
            or background_h1.ndim != 2
            or on_l1.shape[1:] != on_h1.shape
            or template.shape != on_h1.shape
            or background_h1.shape[1:] != on_h1.shape
            or background_l1.shape != (len(on_l1), *background_h1.shape)
            or not isinstance(psd_windows, int) or psd_windows < 2
            or len(background_h1) < psd_windows + 2
            or any(not np.all(np.isfinite(a)) for a in
                   (on_h1, on_l1, background_h1, background_l1, template))):
        raise ValueError("invalid signal windows or insufficient PSD/calibration windows")
    # Use one fixed delay for PSD estimation, independent of the trial score.
    psd_delay = len(on_l1) // 2
    frequencies, psd_h1 = warp.power_spectrum(background_h1[:psd_windows])
    _, psd_l1 = warp.power_spectrum(background_l1[psd_delay, :psd_windows])
    psd_h1 = np.mean(psd_h1, axis=0)
    psd_l1 = np.mean(psd_l1, axis=0)
    psd_product = psd_h1 * psd_l1
    indices = np.array([np.argmin(np.abs(frequencies - k)) for k in HARMONICS])
    if (len(set(indices)) != len(indices) or np.any(~np.isfinite(psd_product[indices]))
            or np.any(psd_product[indices] <= 0)):
        raise ValueError("harmonic bins must be distinct and have positive noise PSDs")
    def coefficients(series):
        centered = series - np.mean(series, axis=-1, keepdims=True)
        return np.fft.rfft(centered * np.hanning(series.shape[-1]), axis=-1)[..., indices]

    template_fft = coefficients(template)
    if not np.any(np.abs(template_fft) > 0):
        raise ValueError("the template must have nonzero harmonic coefficients")

    def project(series, psd):
        return np.sum(coefficients(series) * np.conj(template_fft) / psd[indices], axis=-1)

    on_projection = project(on_h1, psd_h1)
    candidates_h1 = background_h1[psd_windows:]
    candidates_l1 = background_l1[:, psd_windows:]
    keep = (warp._background_veto_mask(candidates_h1)
            & warp._background_veto_mask(np.moveaxis(candidates_l1, 0, 1)))
    if np.count_nonzero(keep) < 2:
        raise ValueError("fewer than two background windows survive the glitch veto")
    candidates_h1 = candidates_h1[keep]
    candidates_l1 = candidates_l1[:, keep]
    null_projection = project(candidates_h1, psd_h1)
    on_spectra, null_spectra = [], []
    on_scores, null_scores = [], []
    for on, null in zip(on_l1, candidates_l1):
        _, on_cross = warp._negative_cross_spectrum(on_h1, on)
        _, null_cross = warp._negative_cross_spectrum(candidates_h1, null)
        on_spectra.append(on_cross)
        null_spectra.append(null_cross)
        on_scores.append(-np.real(on_projection * np.conj(project(on, psd_l1))))
        null_scores.append(-np.real(null_projection * np.conj(project(null, psd_l1))))
    on_scores = np.asarray(on_scores)
    null_scores = np.asarray(null_scores)
    on_score = np.max(on_scores)
    null_score = np.max(null_scores, axis=0)
    mean, std = np.mean(null_score), np.std(null_score, ddof=1)
    if not np.isfinite(std) or std <= 0:
        raise ValueError("calibration statistic must have positive finite variance")
    exceedances = np.count_nonzero(null_score >= on_score)
    # This diagnostic spectrum uses the single delay chosen by the stacked score.
    on_spectrum = np.asarray(on_spectra)[np.argmax(on_scores)]
    null_spectra = np.asarray(null_spectra)
    null_spectrum = null_spectra[np.argmax(null_scores, axis=0), np.arange(len(null_score))]
    spectral_std = np.std(null_spectrum, axis=0, ddof=1)
    if np.any(~np.isfinite(spectral_std)) or np.any(spectral_std <= 0):
        raise ValueError("background spectral standard deviation must be positive")
    spectrum = (on_spectrum - np.mean(null_spectrum, axis=0)) / spectral_std
    return frequencies, int(indices[0]), {
        "z": (on_score - mean) / std, "on": spectrum,
        "p": (1 + exceedances) / (len(null_score) + 1),
        "background_count": len(null_score), "harmonic_bins": frequencies[indices],
        "on_score": on_score, "null_scores": null_score,
    }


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


def echo_template():
    """Warp the known injected echo waveform, without detector noise."""
    relative = (warp.DATA_START - warp.MERGER_GPS["H1"]
                + np.arange(128 * SAMPLE_RATE) / SAMPLE_RATE)
    echo = injection_waveform(relative, True) - injection_waveform(relative, False)
    series = TimeSeries(echo, t0=warp.DATA_START, sample_rate=SAMPLE_RATE)
    filtered = series.bandpass(35, warp.PASSBAND_HIGH)
    offsets = warp.background_offsets(warp.adaptive_gate(TAU_KERR))[:2]
    _, _, on, _ = warp.scan_windows(filtered, warp.MERGER_GPS["H1"], TAU_KERR,
                                     offsets, [0.0])
    return on[0]


def run_trial(noise, with_echo, template):
    """Apply the same filtering, subtraction, warping and statistic as the data."""
    on_source, background = {}, {}
    gps_reference = warp.MERGER_GPS["H1"]
    offsets = warp.background_offsets(warp.adaptive_gate(TAU_KERR))
    # This injection study knows the injected detector delay; no delay scan.
    delays = [KNOWN_DELAY]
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
    return coherent_harmonic_comparison(
        on_source["H1"][0], on_source["L1"], background["H1"][0],
        background["L1"], template,
    )


def run_suite(trials=TRIALS, seed=SEED):
    """Use independent detector noise and paired realizations across conditions."""
    if trials < 1:
        raise ValueError("trials must be positive")
    rng = np.random.default_rng(seed)
    template = echo_template()
    output = {"null": [], "echo": []}
    for _ in range(trials):
        noise = {detector: rng.normal(size=128 * SAMPLE_RATE) for detector in ("H1", "L1")}
        for condition, with_echo in (("null", False), ("echo", True)):
            frequencies, index, result = run_trial(noise, with_echo, template)
            output[condition].append({
                "z": float(result["z"]), "p": float(result["p"]),
                "spectrum": result["on"], "background_count": result["background_count"],
                "harmonic_bins": result["harmonic_bins"],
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
            "k_u_bins": ";".join(str(frequencies[np.argmin(np.abs(frequencies - k))])
                                 for k in HARMONICS),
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
            "known_delay_seconds": KNOWN_DELAY,
            "harmonic_targets": "1;2;3",
            "psd_training_windows": PSD_WINDOWS,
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
    ax_hist.set_xlabel("Template-phased coherent statistic z-score")
    ax_hist.set_ylabel("Trials")
    ax_hist.legend()
    for harmonic in HARMONICS:
        ax_spectrum.axvline(harmonic, color="black", linestyle="--", alpha=0.5)
    ax_spectrum.set_xlim(0, 5)
    ax_spectrum.set_xlabel(r"$k_u$ (cycles/$u$)")
    ax_spectrum.set_ylabel("Mean fixed-delay CSD z-score")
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
