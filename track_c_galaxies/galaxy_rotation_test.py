"""Synthetic rotation-curve comparisons; not fits to observed galaxies."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
G = 4.30091e-6  # kpc (km/s)^2 / solar mass
PHI = (1 + np.sqrt(5)) / 2
ETA_GEOM = 212 / (248 * PHI)
GALAXIES = (
    {"name": "Synthetic z=6", "redshift": 6, "mass": 4e10, "disk_kpc": 2.0,
     "core_kpc": 2.0, "halo_mass": 8e11, "halo_r200_kpc": 85.0,
     "concentration": 4.0},
    {"name": "Synthetic z=11", "redshift": 11, "mass": 1e10, "disk_kpc": 1.0,
     "core_kpc": 1.0, "halo_mass": 2e11, "halo_r200_kpc": 40.0,
     "concentration": 3.5},
)


def enclosed_disk_mass(radius, mass, disk_scale):
    """Mass within radius of a thin exponential surface-density disk."""
    radius = np.asarray(radius, dtype=float)
    if np.any(radius < 0) or mass <= 0 or disk_scale <= 0:
        raise ValueError("radius must be nonnegative and mass and scale positive")
    x = radius / disk_scale
    return mass * (-np.expm1(-x) - x * np.exp(-x))


def circular_velocity(radius, enclosed_mass, factor=1.0):
    """Spherical enclosed-mass approximation, in km/s."""
    radius = np.asarray(radius, dtype=float)
    enclosed_mass = np.asarray(enclosed_mass, dtype=float)
    if np.any(radius <= 0) or np.any(enclosed_mass < 0) or factor < 0:
        raise ValueError("radius must be positive and mass and factor nonnegative")
    return np.sqrt(G * factor * enclosed_mass / radius)


def nfw_enclosed_mass(radius, halo_mass, r200, concentration):
    """NFW mass normalized to halo_mass at r200."""
    radius = np.asarray(radius, dtype=float)
    if np.any(radius < 0) or min(halo_mass, r200, concentration) <= 0:
        raise ValueError("radius must be nonnegative and halo parameters positive")
    x = concentration * radius / r200
    norm = np.log1p(concentration) - concentration / (1 + concentration)
    return halo_mass * (np.log1p(x) - x / (1 + x)) / norm


def soliton_velocity_squared(radius, mass, disk_scale, core_scale, ripple=0.0):
    """Cored-isothermal toy contribution, optionally modulated in log radius."""
    radius = np.asarray(radius, dtype=float)
    if (np.any(~np.isfinite(radius)) or np.any(radius <= 0)
            or not np.isfinite(mass) or mass <= 0
            or not np.isfinite(disk_scale) or disk_scale <= 0
            or not np.isfinite(core_scale) or core_scale <= 0
            or not np.isfinite(ripple) or abs(ripple) >= 1):
        raise ValueError("radii and scales must be finite and positive; |ripple| < 1")
    x = radius / core_scale
    # Avoid cancellation in 1 - arctan(x)/x near the center.
    small = x < 1e-2
    safe_x = np.where(small, 1.0, x)
    profile = np.where(
        small, x**2 * (1 / 3 - x**2 / 5 + x**4 / 7),
        1 - np.arctan(safe_x) / safe_x,
    )
    modulation = 1 + ripple * np.sin(2 * np.pi * np.log(x) / np.log(PHI))
    return ETA_GEOM * G * mass / disk_scale * profile * modulation


def rotation_curves(radius, galaxy, ripple=0.0):
    mass = enclosed_disk_mass(radius, galaxy["mass"], galaxy["disk_kpc"])
    newton = circular_velocity(radius, mass)
    soliton_v2 = soliton_velocity_squared(
        radius, galaxy["mass"], galaxy["disk_kpc"], galaxy["core_kpc"], ripple
    )
    fvs = np.sqrt(newton**2 + soliton_v2)
    halo_mass = nfw_enclosed_mass(
        radius, galaxy["halo_mass"], galaxy["halo_r200_kpc"], galaxy["concentration"]
    )
    halo = circular_velocity(radius, halo_mass)
    return mass, newton, fvs, np.hypot(newton, halo)


def main():
    results = ROOT / "results"
    results.mkdir(parents=True, exist_ok=True)
    fig, axes = plt.subplots(1, len(GALAXIES), figsize=(12, 4.5), constrained_layout=True)
    with (results / "track_c_galaxy_summary.csv").open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(
            ["synthetic_galaxy", "redshift", "radius_kpc", "baryon_enclosed_msun",
             "newton_km_s", "fvs_km_s", "fvs_ripple_km_s", "newton_plus_nfw_km_s",
             "eta_geom", "core_kpc", "soliton_asymptote_km_s", "ripple_amplitude"]
        )
        for ax, galaxy in zip(axes, GALAXIES):
            radii = np.geomspace(0.1, 200 * galaxy["disk_kpc"], 400)
            mass, newton, fvs, combined = rotation_curves(radii, galaxy)
            ripple = 0.03
            _, _, fvs_ripple, _ = rotation_curves(radii, galaxy, ripple=ripple)
            plateau = np.sqrt(ETA_GEOM * G * galaxy["mass"] / galaxy["disk_kpc"])
            writer.writerows(
                [galaxy["name"], galaxy["redshift"], f"{r:.6f}", f"{m:.6f}",
                 f"{v:.9f}", f"{vf:.9f}", f"{vr:.9f}", f"{vn:.9f}",
                 f"{ETA_GEOM:.12f}", galaxy["core_kpc"], f"{plateau:.9f}", ripple]
                for r, m, v, vf, vr, vn in zip(radii, mass, newton, fvs, fvs_ripple, combined)
            )
            ax.plot(radii, newton, label="Baryons (spherical approximation)")
            ax.plot(radii, fvs, label="Baryons + smooth soliton")
            ax.plot(radii, fvs_ripple, alpha=0.65, lw=0.8, label="Soliton + 3% ripple in $v^2$")
            ax.plot(radii, combined, label="Baryons + NFW")
            ax.axhline(plateau, color="grey", linestyle=":", label="Soliton asymptote")
            ax.axvline(galaxy["halo_r200_kpc"], color="grey", linestyle="--", alpha=0.6)
            ax.set(xscale="log", xlabel="Radius (kpc)", ylabel="Circular speed (km/s)",
                   title=galaxy["name"])
            ax.legend(fontsize="small")
    fig.suptitle("Synthetic curves; dashed vertical: NFW $r_{200}$ (extrapolated beyond)")
    fig.savefig(ROOT / "track_c_galaxies" / "galaxy_rotation_comparison.png", dpi=150)
    plt.close(fig)
    print(f"Wrote {results / 'track_c_galaxy_summary.csv'} and Track C plot")


if __name__ == "__main__":
    main()
