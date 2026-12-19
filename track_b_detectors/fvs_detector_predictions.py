"""Illustrative detector spectra and sidereal/solar timing, not data fits."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.signal import find_peaks, lombscargle

ROOT = Path(__file__).resolve().parents[1]
PHI = (1 + np.sqrt(5)) / 2
ELECTRON_REST_KEV = 510.999
SIDEREAL_HOURS = 23.9344
SOLAR_HOURS = 24.0
F_SIDEREAL = 24 / SIDEREAL_HOURS
F_SOLAR = 1.0
TARGETS = {"Argon-40": 40, "Germanium-74": 74, "Xenon-131": 131}
RESOLUTION_KEV = 5.0


def recoil_energy(mass_number):
    """Return the phenomenological nuclear recoil energy in keV."""
    if mass_number <= 0:
        raise ValueError("mass_number must be positive")
    return ELECTRON_REST_KEV / PHI**1.5 * mass_number / 131


def gaussian_peak(energy, center, sigma):
    """A unit-area Gaussian detector response in inverse keV."""
    if sigma <= 0:
        raise ValueError("sigma must be positive")
    return np.exp(-0.5 * ((energy - center) / sigma) ** 2) / (
        sigma * np.sqrt(2 * np.pi)
    )


def exponential_background(energy, scale=80.0):
    """Illustrative exponential shape, not a calibrated WIMP prediction."""
    if scale <= 0:
        raise ValueError("scale must be positive")
    return np.exp(-np.asarray(energy) / scale) / scale


def synthetic_rates(days, cadence_hours=6):
    """Noiseless combined modulations at uniformly sampled elapsed days."""
    if days <= 0 or cadence_hours <= 0:
        raise ValueError("duration and cadence must be positive")
    t = np.arange(0, days, cadence_hours / 24)
    rates = 1 + 0.12 * np.cos(2 * np.pi * F_SIDEREAL * t + 0.3)
    rates += 0.10 * np.cos(2 * np.pi * F_SOLAR * t - 0.4)
    return t, rates


def joint_periodogram(t, rates, frequencies):
    """Single-frequency Lomb-Scargle scan of a combined two-tone signal."""
    return lombscargle(
        t, rates - np.mean(rates), 2 * np.pi * frequencies, normalize=True
    )


def resolved_peak_frequencies(frequencies, power):
    """Return local maxima, not an assertion that any pair is significant."""
    indices, _ = find_peaks(power)
    return frequencies[indices]


def main():
    results = ROOT / "results"
    results.mkdir(parents=True, exist_ok=True)
    energy = np.linspace(0, 320, 3201)
    frequencies = np.linspace(0.99, 1.013, 3000)
    short_t, short_rates = synthetic_rates(30)
    long_t, long_rates = synthetic_rates(3 * 365.25)
    short_power = joint_periodogram(short_t, short_rates, frequencies)
    long_power = joint_periodogram(long_t, long_rates, frequencies)

    with (results / "track_b_detector_summary.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            ["target", "mass_number", "recoil_energy_keVnr", "gaussian_sigma_keV",
             "solar_cycles_per_day", "sidereal_cycles_per_day",
             "frequency_separation_cycles_per_day", "30day_rayleigh_cycles_per_day",
             "long_baseline_days"]
        )
        for target, mass in TARGETS.items():
            writer.writerow(
                [target, mass, f"{recoil_energy(mass):.9f}", RESOLUTION_KEV,
                 F_SOLAR, F_SIDEREAL, F_SIDEREAL - F_SOLAR, 1 / 30, 3 * 365.25]
            )

    fig, axes = plt.subplots(2, 2, figsize=(12, 8), constrained_layout=True)
    for target, mass in TARGETS.items():
        axes[0, 0].plot(
            energy, gaussian_peak(energy, recoil_energy(mass), RESOLUTION_KEV),
            label=target,
        )
    axes[0, 0].plot(energy, exponential_background(energy), "k--", label="Exponential toy")
    axes[0, 0].set(xlabel="Recoil energy (keVnr)", ylabel="Illustrative density (1/keV)",
                   title="Unit-area response; arbitrary amplitudes")
    axes[0, 0].legend()
    axes[0, 1].plot(short_t, short_rates, lw=0.8, label="Combined")
    axes[0, 1].plot(short_t, 1 + 0.12 * np.cos(2 * np.pi * F_SIDEREAL * short_t + 0.3),
                    lw=0.6, alpha=0.6, label="Sidereal")
    axes[0, 1].plot(short_t, 1 + 0.10 * np.cos(2 * np.pi * F_SOLAR * short_t - 0.4),
                    lw=0.6, alpha=0.6, label="Solar")
    axes[0, 1].set(xlabel="Elapsed time (days)", ylabel="Relative rate",
                   title="30-day noiseless combined modulation")
    axes[0, 1].legend(fontsize="small")
    for ax, power, title in (
        (axes[1, 0], short_power, "30 days: periods unresolved"),
        (axes[1, 1], long_power, "3 years: resolved synthetic peaks"),
    ):
        ax.plot(frequencies, power)
        ax.axvline(F_SOLAR, color="tab:orange", linestyle="--", label="Solar")
        ax.axvline(F_SIDEREAL, color="tab:green", linestyle=":", label="Sidereal")
        ax.set(xlabel="Frequency (cycles/day)", ylabel="Normalized power", title=title)
        ax.legend()
    fig.suptitle("Track B: illustrative templates, not experimental data")
    fig.savefig(ROOT / "track_b_detectors" / "fvs_detector_predictions.png", dpi=150)
    plt.close(fig)
    print(f"Wrote {results / 'track_b_detector_summary.csv'} and Track B plot")


if __name__ == "__main__":
    main()
