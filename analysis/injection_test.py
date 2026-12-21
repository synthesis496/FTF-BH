#!/usr/bin/env python3
"""Monte Carlo calibration of a broadband coherent echo-injection statistic."""

import argparse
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
TRIALS = 200
SEED = 496
SAMPLE_RATE = 4096
RINGDOWN_AMPLITUDE = 5.0
ECHO_AMPLITUDE = 5.0
GAMMA = 0.7
TAU_KERR = catalog.kerr_timescale(62.0, 0.67)
ECHO_SIGMA = 2 * TAU_KERR
BROADBAND_KU = (0.2, 1.5)
PSD_WINDOWS = 100
CALIBRATION_TRIALS = 500
KNOWN_DELAY = warp.MERGER_GPS["L1"] - warp.MERGER_GPS["H1"]


def coherent_harmonic_comparison(on_h1, on_l1, background_h1, background_l1,
                                 template, psd_windows=PSD_WINDOWS,
                                 parity_templates=None):
    """Return a matched-projection score and an off-source rank diagnostic.

    The off-source rank is not an end-to-end p-value when preprocessing
    differs on-source; run_suite calibrates the z-score with simulated nulls.
    """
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
    indices = np.flatnonzero((frequencies >= BROADBAND_KU[0])
                             & (frequencies <= BROADBAND_KU[1]))
    if (indices.size < 2 or np.any(~np.isfinite(psd_product[indices]))
            or np.any(psd_product[indices] <= 0)):
        raise ValueError("broadband bins must have positive finite noise PSDs")

    def fourier(series):
        return np.fft.rfft(
            (series - np.mean(series, axis=-1, keepdims=True))
            * np.hanning(series.shape[-1]), axis=-1
        )[..., indices]

    template_fft = fourier(template)
    template_power = np.abs(template_fft)**2
    if not np.any(template_power > 0):
        raise ValueError("template must have power inside the broadband integration band")
    h1_weights = np.conj(template_fft) / psd_h1[indices]
    l1_weights = np.conj(template_fft) / psd_l1[indices]
    h1_weights /= np.sqrt(np.sum(template_power / psd_h1[indices]))
    l1_weights /= np.sqrt(np.sum(template_power / psd_l1[indices]))
    candidates_h1 = background_h1[psd_windows:]
    candidates_l1 = background_l1[:, psd_windows:]
    keep = warp._paired_veto(
        on_h1, on_l1, candidates_h1, np.moveaxis(candidates_l1, 0, 1),
        reference=(background_h1[:psd_windows],
                   np.moveaxis(background_l1[:, :psd_windows], 0, 1)),
    )
    if np.count_nonzero(keep) < 2:
        raise ValueError("fewer than two background windows survive the glitch veto")
    candidates_h1 = candidates_h1[keep]
    candidates_l1 = candidates_l1[:, keep]
    on_spectra, null_spectra = [], []
    on_scores, null_scores = [], []
    on_h1_projection = fourier(on_h1) @ h1_weights
    null_h1_projection = fourier(candidates_h1) @ h1_weights
    for on, null in zip(on_l1, candidates_l1):
        _, on_cross = warp._negative_cross_spectrum(on_h1, on)
        _, null_cross = warp._negative_cross_spectrum(candidates_h1, null)
        on_spectra.append(on_cross)
        null_spectra.append(null_cross)
        on_scores.append(-np.real(on_h1_projection * np.conj(fourier(on) @ l1_weights)))
        null_scores.append(-np.real(null_h1_projection
                                    * np.conj(fourier(null) @ l1_weights)))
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
    result = {
        "z": (on_score - mean) / std, "on": spectrum,
        "p": (1 + exceedances) / (len(null_score) + 1),
        "background_count": len(null_score), "broadband_bins": len(indices),
        "on_score": on_score, "null_scores": null_score,
    }
    if parity_templates is not None:
        result["parity"] = parity_consistency(
            on_h1, on_l1[np.argmax(on_scores)], *parity_templates
        )
    return frequencies, int(indices[np.argmin(np.abs(frequencies[indices] - 1))]), result


def parity_consistency(h1, l1, odd_template, even_template):
    """Compare odd/even template projections; not a test of negative-index dynamics."""
    arrays = [np.asarray(value, dtype=float)
              for value in (h1, l1, odd_template, even_template)]
    if (arrays[0].ndim != 1 or arrays[0].size < 4
            or any(a.shape != arrays[0].shape or not np.all(np.isfinite(a))
                   for a in arrays)):
        raise ValueError("parity inputs must be equal-length finite series")
    frequencies = np.fft.rfftfreq(arrays[0].size, d=warp.DU)
    band = (frequencies >= BROADBAND_KU[0]) & (frequencies <= BROADBAND_KU[1])
    spectra = [np.fft.rfft((a - np.mean(a)) * np.hanning(a.size))[band] for a in arrays]
    scores = []
    for template_fft in spectra[2:]:
        norm = np.vdot(template_fft, template_fft).real
        if norm <= 0:
            raise ValueError("each parity template must have nonzero band power")
        h1_projection = np.vdot(template_fft, spectra[0]) / np.sqrt(norm)
        l1_projection = np.vdot(template_fft, spectra[1]) / np.sqrt(norm)
        scores.append(float(-np.real(h1_projection * np.conj(l1_projection))))
    scale = abs(scores[0]) + abs(scores[1])
    return {"odd_cross": scores[0], "even_cross": scores[1],
            "contrast": (scores[0] - scores[1]) / scale if scale else 0.0}


def load_dimer_profile(path, coupling=None, initial_phase=None):
    """Load one emergence run as dimensionless time, amplitude and phase arrays."""
    with Path(path).open(newline="", encoding="utf-8") as stream:
        rows = [row for row in csv.DictReader(stream) if row.get("sample_kind") == "event"]
    if coupling is not None:
        rows = [row for row in rows if float(row["nonlinear_coupling"]) == coupling]
    if initial_phase is not None:
        rows = [row for row in rows if float(row["initial_phase_offset_rad"]) == initial_phase]
    if len(rows) < 2:
        raise ValueError("dimer profile needs at least two emergence event rows")
    run_fields = ("nonlinear_coupling", "initial_phase_offset_rad", "damping",
                  "tau_0", "generations", "max_step_tau_0")
    try:
        if any(len({float(row[field]) for row in rows}) != 1 for field in run_fields):
            raise ValueError("dimer profile must contain exactly one emergence run")
        tau = float(rows[0]["tau_0"])
        times = np.array([float(row["arrival_time"]) / tau for row in rows])
        amplitudes = np.array([float(row["mode_1_amplitude"]) for row in rows])
        phases = np.array([float(row["phase_lock_residual_rad"]) for row in rows])
    except (KeyError, TypeError, ZeroDivisionError) as exc:
        raise ValueError("invalid emergence profile columns or tau_0") from exc
    if (not np.isfinite(tau) or tau <= 0 or not np.all(np.isfinite(times))
            or not np.all(np.isfinite(amplitudes)) or np.any(amplitudes < 0)
            or not np.all(np.isfinite(phases)) or np.any(np.diff(times) <= 0)):
        raise ValueError("invalid or unordered emergence profile")
    return times, amplitudes, np.unwrap(phases)


def injection_waveform(relative_times, with_echo, dimer_profile=None, parity=None):
    """Return a ringdown and optionally the fixed damped Gaussian echo train."""
    if parity not in (None, 0, 1):
        raise ValueError("parity must be None, 0 (even), or 1 (odd)")
    times = np.asarray(relative_times, dtype=float)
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
            if parity is not None and n % 2 != parity:
                continue
            amplitude, phase = 1.0, 0.0
            if dimer_profile is not None:
                profile_times, amplitudes, phases = dimer_profile
                if arrival < profile_times[0] or arrival > profile_times[-1]:
                    raise ValueError("dimer profile does not cover all echo arrivals")
                amplitude = np.interp(arrival, profile_times, amplitudes)
                phase = np.interp(arrival, profile_times, phases)
            delta = t - arrival * TAU_KERR
            signal[post] += (ECHO_AMPLITUDE * GAMMA**n * amplitude
                             * np.exp(-(delta / ECHO_SIGMA)**2)
                             * np.cos(2 * np.pi * 250 * delta + phase))
    return signal


def echo_template(dimer_profile=None, parity=None):
    """Warp the known injected echo waveform, without detector noise."""
    relative = (warp.DATA_START - warp.MERGER_GPS["H1"]
                + np.arange(128 * SAMPLE_RATE) / SAMPLE_RATE)
    echo = (injection_waveform(relative, True, dimer_profile, parity)
            - injection_waveform(relative, False))
    series = TimeSeries(echo, t0=warp.DATA_START, sample_rate=SAMPLE_RATE)
    filtered = series.bandpass(35, warp.PASSBAND_HIGH)
    offsets = warp.background_offsets(warp.adaptive_gate(TAU_KERR))[:2]
    _, _, on, _ = warp.scan_windows(filtered, warp.MERGER_GPS["H1"], TAU_KERR,
                                     offsets, [0.0])
    return on[0]


def run_trial(noise, with_echo, template, dimer_profile=None, parity_templates=None):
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
        values = noise[detector] + sign * injection_waveform(
            relative, with_echo, dimer_profile
        )
        strain = TimeSeries(values, t0=warp.DATA_START, sample_rate=SAMPLE_RATE)
        residual = warp.subtract_ringdown(strain, gps_reference)
        filtered = residual.bandpass(35, warp.PASSBAND_HIGH)
        _, _, on_source[detector], background[detector] = warp.scan_windows(
            filtered, gps_reference, TAU_KERR, offsets,
            [0.0] if detector == "H1" else delays
        )
    return coherent_harmonic_comparison(
        on_source["H1"][0], on_source["L1"], background["H1"][0],
        background["L1"], template, parity_templates=parity_templates,
    )


def run_suite(trials=TRIALS, seed=SEED, dimer_profile=None, parity_diagnostic=False,
              calibration_trials=CALIBRATION_TRIALS):
    """Use independent detector noise and paired realizations across conditions."""
    if trials < 1 or calibration_trials < 2:
        raise ValueError("trials must be positive and calibration_trials at least two")
    rng = np.random.default_rng(seed)
    calibration_rng = np.random.default_rng(np.random.SeedSequence([seed, 496001]))
    template = echo_template(dimer_profile)
    parity_templates = ((echo_template(dimer_profile, parity=1),
                         echo_template(dimer_profile, parity=0))
                        if parity_diagnostic else None)
    # Independent end-to-end nulls reproduce the on-source ringdown fit.
    calibration = []
    for _ in range(calibration_trials):
        noise = {detector: calibration_rng.normal(size=128 * SAMPLE_RATE)
                 for detector in ("H1", "L1")}
        try:
            _, _, result = run_trial(noise, False, template, dimer_profile)
        except warp.GlitchVetoError:
            continue
        calibration.append(result["z"])
    calibration = np.asarray(calibration)
    if calibration.size < 2:
        raise ValueError("fewer than two end-to-end null calibration trials survived veto")
    output = {"null": [], "echo": []}
    for _ in range(trials):
        noise = {detector: rng.normal(size=128 * SAMPLE_RATE) for detector in ("H1", "L1")}
        for condition, with_echo in (("null", False), ("echo", True)):
            try:
                frequencies, index, result = run_trial(
                    noise, with_echo, template, dimer_profile, parity_templates
                )
            except warp.GlitchVetoError:
                output[condition].append({
                    "z": np.nan, "p": 1.0, "spectrum": None,
                    "background_count": 0, "broadband_bins": 0,
                    "vetoed": True,
                })
                continue
            output[condition].append({
                "z": float(result["z"]),
                "p": float((1 + np.count_nonzero(calibration >= result["z"]))
                           / (len(calibration) + 1)),
                "spectrum": result["on"], "background_count": result["background_count"],
                "broadband_bins": result["broadband_bins"],
                "vetoed": False,
                "parity": result.get("parity"),
                "calibration_count": len(calibration),
            })
    if any(not any(not trial["vetoed"] for trial in group) for group in output.values()):
        raise ValueError("all injection trials in a condition failed the glitch veto")
    for group in output.values():
        for trial in group:
            if trial["vetoed"]:
                trial["spectrum"] = np.full_like(frequencies, np.nan)
                trial["broadband_bins"] = int(np.count_nonzero(
                    (frequencies >= BROADBAND_KU[0]) & (frequencies <= BROADBAND_KU[1])))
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
            "reference_k_u_bin": frequencies[index],
            "mean_z": np.nanmean(z), "median_z": np.nanmedian(z),
            "k_u_band_low": BROADBAND_KU[0], "k_u_band_high": BROADBAND_KU[1],
            "broadband_bins": trials[0]["broadband_bins"],
            "median_p": np.median(p), "p_le_0_05_count": detections,
            "p_le_0_05_fraction": detections / total,
            "fraction_95_low": low, "fraction_95_high": high,
            "min_background_count": min(trial["background_count"] for trial in trials
                                        if not trial.get("vetoed", False)),
            "sample_rate_hz": SAMPLE_RATE, "tau_kerr_seconds": TAU_KERR,
            "ringdown_frequency_hz": 250.0, "ringdown_damping_seconds": 0.004,
            "ringdown_amplitude": RINGDOWN_AMPLITUDE, "echo_amplitude": ECHO_AMPLITUDE,
            "echo_gamma": GAMMA, "echo_width_seconds": ECHO_SIGMA,
            "gate_start_seconds": warp.adaptive_gate(TAU_KERR)[0],
            "gate_end_seconds": warp.adaptive_gate(TAU_KERR)[1],
            "known_delay_seconds": KNOWN_DELAY,
            "psd_training_windows": PSD_WINDOWS,
        })
    with Path(summary_path).open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    fig, (ax_hist, ax_spectrum) = plt.subplots(1, 2, figsize=(12, 4.5))
    edges = np.histogram_bin_edges(
        [trial["z"] for trials in output.values() for trial in trials
         if np.isfinite(trial["z"])], bins=15
    )
    for condition, trials in output.items():
        z = [trial["z"] for trial in trials if np.isfinite(trial["z"])]
        spectra = np.stack([trial["spectrum"] for trial in trials])
        ax_hist.hist(z, bins=edges, alpha=0.5, label=condition)
        ax_spectrum.plot(frequencies, np.nanmean(spectra, axis=0), label=condition)
    ax_hist.set_xlabel("Template-phased coherent statistic z-score")
    ax_hist.set_ylabel("Trials")
    ax_hist.legend()
    ax_spectrum.axvspan(*BROADBAND_KU, color="black", alpha=0.1, label="$k_u$ integration band")
    ax_spectrum.set_xlim(0, 3)
    ax_spectrum.set_xlabel(r"$k_u$ (cycles/$u$)")
    ax_spectrum.set_ylabel("Mean fixed-delay CSD z-score")
    ax_spectrum.legend()
    fig.tight_layout()
    fig.savefig(figure_path, dpi=150)
    plt.close(fig)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dimer-profile", type=Path,
                        help="CSV for one emergence run covering every echo arrival")
    parser.add_argument("--dimer-coupling", type=float,
                        help="select a coupling from a multi-run emergence CSV")
    parser.add_argument("--dimer-phase", type=float,
                        help="select an initial phase from a multi-run emergence CSV")
    parser.add_argument("--parity-diagnostic", action="store_true",
                        help="report the exploratory odd/even template contrast")
    args = parser.parse_args()
    if not args.dimer_profile and (args.dimer_coupling is not None
                                   or args.dimer_phase is not None):
        parser.error("--dimer-coupling and --dimer-phase require --dimer-profile")
    profile = (load_dimer_profile(args.dimer_profile, args.dimer_coupling, args.dimer_phase)
               if args.dimer_profile else None)
    frequencies, index, output = run_suite(dimer_profile=profile,
                                           parity_diagnostic=args.parity_diagnostic)
    summary = SUMMARY_PATH if profile is None else ROOT / "results" / "injection_dimer_summary.csv"
    figure = FIGURE_PATH if profile is None else ROOT / "analysis" / "injection_dimer_results.png"
    rows = save_results(frequencies, index, output, figure, summary)
    for row in rows:
        print(f"{row['condition']}: mean z={row['mean_z']:.3f}, "
              f"p<=0.05: {row['p_le_0_05_count']}/{row['trials']} "
              f"(95% interval {row['fraction_95_low']:.3f}–{row['fraction_95_high']:.3f})")
    for condition, trials in output.items():
        print(f"{condition}: {sum(trial['vetoed'] for trial in trials)} vetoed trials "
              "(counted as non-detections)")
        if args.parity_diagnostic:
            contrasts = [trial["parity"]["contrast"] for trial in trials
                         if not trial["vetoed"]]
            print(f"{condition}: mean exploratory parity contrast={np.mean(contrasts):.3f}")
    accepted = next(trial for group in output.values() for trial in group
                    if not trial["vetoed"])
    print(f"End-to-end null calibration: {accepted['calibration_count']}/"
          f"{CALIBRATION_TRIALS} survived the veto")
    print("A finite simulation estimates error and recovery rates; it cannot prove absence "
          "of bias or generalize beyond this injected waveform and noise model.")
    print(f"Saved {summary} and {figure}")


if __name__ == "__main__":
    main()
