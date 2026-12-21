"""Exploratory fits to local SPARC curves or deterministic synthetic benchmarks."""

import argparse
import csv
from pathlib import Path
import warnings

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.optimize import differential_evolution, least_squares, minimize_scalar
from scipy.sparse import lil_matrix
from scipy.special import i0e, i1e, k0e, k1e

if __package__:
    from .sparc_loader import RotationCurve, load_sparc_directory
else:
    from sparc_loader import RotationCurve, load_sparc_directory

ROOT = Path(__file__).resolve().parents[1]
G = 4.30091e-6  # kpc (km/s)^2 / solar mass
PHI = (1 + np.sqrt(5)) / 2
ETA_GEOM = 212 / (248 * PHI)
C_KM_S = 299792.458
VACUUM_MODE_INDEX = 17
MIN_BARYON_SPEED2 = 1e-12  # (km/s)^2, used only in the logarithmic phase index
DISK_MASS_TO_LIGHT = 0.5
BULGE_MASS_TO_LIGHT = 0.7
MODELS = ("fvs_uncut", "fvs_cut", "nfw")
RIPPLE_BOUND = 0.499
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


def exponential_disk_velocity(radius, mass, disk_scale):
    """Mid-plane circular speed of an infinitesimally thin exponential disk."""
    radius = np.asarray(radius, dtype=float)
    if (np.any(~np.isfinite(radius)) or np.any(radius < 0)
            or not np.isfinite(mass) or mass <= 0
            or not np.isfinite(disk_scale) or disk_scale <= 0):
        raise ValueError("radii must be finite and nonnegative; mass and scale positive")
    y = radius / (2 * disk_scale)
    flat = y.ravel()
    speed2 = np.zeros_like(flat)
    ordinary = (flat > 0) & (flat <= 1000)
    z = flat[ordinary]
    speed2[ordinary] = (
        2 * G * mass / disk_scale * z**2
        * (i0e(z) * k0e(z) - i1e(z) * k1e(z))
    )
    # Avoid cancellation in the Bessel difference at very large radii.
    large = flat > 1000
    z = flat[large]
    speed2[large] = G * mass / (2 * disk_scale * z) * (1 + 9 / (8 * z**2))
    return np.sqrt(speed2.reshape(y.shape))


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


def rotation_curves(radius, galaxy, ripple=0.0, baryon_model="disk"):
    mass = enclosed_disk_mass(radius, galaxy["mass"], galaxy["disk_kpc"])
    if baryon_model == "disk":
        newton = exponential_disk_velocity(radius, galaxy["mass"], galaxy["disk_kpc"])
    elif baryon_model == "spherical":
        newton = circular_velocity(radius, mass)
    else:
        raise ValueError(f"unknown baryon model: {baryon_model}")
    soliton_v2 = soliton_velocity_squared(
        radius, galaxy["mass"], galaxy["disk_kpc"], galaxy["core_kpc"], ripple
    )
    fvs = np.sqrt(newton**2 + soliton_v2)
    halo_mass = nfw_enclosed_mass(
        radius, galaxy["halo_mass"], galaxy["halo_r200_kpc"], galaxy["concentration"]
    )
    halo = circular_velocity(radius, halo_mass)
    return mass, newton, fvs, np.hypot(newton, halo)


def cut_soliton_velocity_squared(radius, amplitude, core, cutoff):
    """Velocity squared for the finite-mass density in THEORY.md section 5."""
    r = np.asarray(radius, dtype=float)
    amplitude, core, cutoff = np.broadcast_arrays(
        np.asarray(amplitude, dtype=float), np.asarray(core, dtype=float),
        np.asarray(cutoff, dtype=float))
    if (np.any(~np.isfinite(r)) or np.any(r <= 0)
            or any(np.any(~np.isfinite(v) | (v <= 0)) for v in (amplitude, core, cutoff))):
        raise ValueError("radii and halo parameters must be finite and positive")
    small = r / np.minimum(core, cutoff) < 1e-3
    x = r / core
    near = np.abs(cutoff - core) / np.maximum(cutoff, core) < 1e-5
    a = (cutoff + core) / 2
    t = r / a
    equal_profile = (cutoff / a)**2 * a / (2 * r) * (np.arctan(t) - t / (1 + t**2))
    denominator = np.where(near, 1.0, cutoff**2 - core**2)
    unequal_profile = cutoff**2 / denominator * (
        cutoff * np.arctan(r / cutoff) - core * np.arctan(x)
    ) / r
    profile = np.where(near, equal_profile, unequal_profile)
    series = x**2 / 3 - r**4 / 5 * (core**-4 + core**-2 * cutoff**-2)
    return amplitude**2 * np.where(small, series, profile)


def signed_square(velocity):
    """SPARC encodes outward contributions using negative component velocities."""
    return velocity * np.abs(velocity)


def sparc_baryon_squared(curve):
    return (signed_square(curve.gas)
            + DISK_MASS_TO_LIGHT * signed_square(curve.disk)
            + BULGE_MASS_TO_LIGHT * signed_square(curve.bulge))


class InvalidZeroParameterPrediction(ValueError):
    """The zero-parameter model predicts an unphysical velocity."""


def quantized_plateau_weight(detuning):
    """Golden-ratio asymmetric Hill coupling between adjacent velocity modes."""
    detuning = np.asarray(detuning, dtype=float)
    if (np.any(~np.isfinite(detuning)) or np.any(detuning < 0)
            or np.any(detuning > 1)):
        raise ValueError("detuning must be finite and in [0, 1]")
    left = detuning**PHI
    right = (1 - detuning)**PHI / PHI
    denominator = left + right
    return np.divide(left, denominator, out=np.zeros_like(left), where=denominator != 0)


def quantized_plateau_scale(baryon_peak):
    """Return the two-mode velocity-squared scale and baryon-coupled amplitude."""
    baryon_peak = float(baryon_peak)
    if not np.isfinite(baryon_peak) or baryon_peak < 0:
        raise ValueError("baryon peak must be finite and nonnegative")
    safe_peak = max(baryon_peak, MIN_BARYON_SPEED2)
    baryonic_index = np.log(C_KM_S / np.sqrt(safe_peak)) / np.log(PHI)
    phase_index = (VACUUM_MODE_INDEX + baryonic_index) / 2
    mode_index = np.floor(phase_index)
    detuning = phase_index - mode_index
    weight = float(quantized_plateau_weight(detuning))
    mode_n_squared = (C_KM_S * PHI**-mode_index)**2
    mode_n1_squared = (C_KM_S * PHI**-(mode_index + 1))**2
    mode_squared = mode_n_squared * (1 - weight) + mode_n1_squared * weight
    if not np.isfinite(mode_squared):
        raise ValueError("zero-parameter quantized mode velocity squared is not finite")
    # Scale both terms to avoid overflow in B + eta_geom * v_mode^2.
    scale = max(baryon_peak, mode_squared)
    soliton_squared = ((baryon_peak / scale) * mode_squared
                       / (baryon_peak / scale + ETA_GEOM * (mode_squared / scale)))
    return mode_squared, soliton_squared


def zero_param_prediction(curve, baryon_squared):
    """Predict a V6 two-mode Fibonacci-time spiral halo with no fitted parameters."""
    baryon_squared = np.asarray(baryon_squared, dtype=float)
    radius = np.asarray(curve.radius, dtype=float)
    if (baryon_squared.shape != radius.shape or baryon_squared.size == 0
            or not np.all(np.isfinite(baryon_squared))):
        raise ValueError(f"{curve.name}: invalid baryonic velocity-squared template")
    if not np.all(np.isfinite(radius)) or np.any(radius < 0):
        raise ValueError(f"{curve.name}: radii must be finite and nonnegative")
    magnitude = np.abs(baryon_squared)
    peak_index = np.argmax(magnitude)
    peak = magnitude[peak_index]
    r_char = radius[peak_index]
    if r_char <= 0:
        positive_radii = radius[radius > 0]
        r_char = np.min(positive_radii) if positive_radii.size else 1.0
    _, soliton_squared = quantized_plateau_scale(peak)
    theta = np.log1p(radius / r_char) / np.log(PHI)
    small_theta = np.abs(theta) < 1e-3
    safe_theta = np.where(small_theta, 1.0, theta)
    spiral_profile = np.where(
        small_theta,
        theta**2 * (1 / 6 - theta**2 / 120 + theta**4 / 5040),
        1 - np.sin(safe_theta) / safe_theta,
    )
    halo_squared = ETA_GEOM * magnitude + soliton_squared * spiral_profile
    halo_squared = np.maximum(halo_squared, -baryon_squared)
    total = baryon_squared + halo_squared
    if np.any(~np.isfinite(total)):
        raise ValueError(f"{curve.name}: zero-parameter total velocity squared is not finite")
    if np.any(total < 0):
        raise InvalidZeroParameterPrediction(
            f"{curve.name}: zero-parameter prediction has invalid total velocity squared")
    predicted = np.sqrt(total)
    chi2 = float(np.sum(((predicted - curve.observed) / curve.error)**2))
    if not np.isfinite(chi2):
        raise ValueError(f"{curve.name}: zero-parameter chi-squared is not finite")
    return [], chi2, predicted


def halo_velocity_squared(radius, model, parameters, ripple=0.0, ripple_base=PHI):
    amplitude, scale = parameters[:2]
    if not np.isfinite(ripple) or abs(ripple) >= 0.5:
        raise ValueError("ripple must be finite and have magnitude below 0.5")
    if not np.isfinite(ripple_base) or ripple_base <= 1:
        raise ValueError("ripple base must be finite and greater than 1")
    if model == "fvs_uncut":
        x = radius / scale
        safe_x = np.where(x < 1e-2, 1.0, x)
        profile = np.where(x < 1e-2, x**2 * (1 / 3 - x**2 / 5 + x**4 / 7),
                           1 - np.arctan(safe_x) / safe_x)
        result = amplitude**2 * profile
    elif model == "fvs_spiral":
        theta = np.log1p(radius / scale) / np.log(PHI)
        # Extend the requested central limit slightly to avoid sinc cancellation.
        small = theta < 1e-3
        safe_theta = np.where(small, 1.0, theta)
        profile = np.where(
            small, theta**2 * (1 / 6 - theta**2 / 120 + theta**4 / 5040),
            1 - np.sinc(safe_theta / np.pi),
        )
        result = amplitude**2 * profile
    elif model == "fvs_cut":
        result = cut_soliton_velocity_squared(radius, amplitude, scale, parameters[2])
    elif model == "nfw":
        if ripple:
            raise ValueError("ripple is not supported for NFW")
        x = radius / scale
        profile = (np.log1p(x) - x / (1 + x)) / x
        return amplitude**2 * profile
    else:
        raise ValueError(f"unknown halo model: {model}")
    return result * (1 + ripple * np.sin(
        2 * np.pi * np.log(radius / scale) / np.log(ripple_base)))


def fit_curve(curve, baryon_squared, model, fit_ripple=False):
    """Globally search bounded per-galaxy parameters and refine weighted residuals."""
    r, observed, error = curve.radius, curve.observed, curve.error
    if len(r) <= 3:
        raise ValueError(f"{curve.name}: at least four points are required")
    speed_limit = max(float(np.max(observed)), float(np.sqrt(np.max(np.abs(baryon_squared)))), 1.0)
    bounds = [(np.log(speed_limit * 1e-3), np.log(speed_limit * 100)),
              (np.log(np.min(r) * 1e-3), np.log(np.max(r) * 1e3))]
    if model == "fvs_cut":
        bounds.append(bounds[1])
    if fit_ripple:
        if model == "nfw":
            raise ValueError("ripple is not supported for NFW")
        bounds.append((-RIPPLE_BOUND, RIPPLE_BOUND))

    def unpack(parameters):
        return (np.exp(parameters[:-1]), parameters[-1]) if fit_ripple else (np.exp(parameters), 0.0)

    def residual(parameters):
        halo_params, ripple = unpack(parameters)
        total = baryon_squared + halo_velocity_squared(r, model, halo_params, ripple)
        # A negative total v^2 is unphysical and is penalized, not treated as a fit.
        return np.where(total >= 0, (np.sqrt(np.maximum(total, 0)) - observed) / error,
                        (np.sqrt(-np.minimum(total, 0)) + observed + speed_limit) / error)

    def objective(parameters):
        values = residual(parameters)
        return float(values @ values)

    # Ripple phase creates multiple core-radius minima; search from two populations.
    seeds = (42, 44) if fit_ripple else (42,)
    searches = [differential_evolution(objective, bounds, seed=seed,
                                       popsize=16 if fit_ripple else 8,
                                       maxiter=700 if fit_ripple else 300,
                                       tol=1e-7, polish=False)
                for seed in seeds]
    result = min(searches, key=lambda search: search.fun)
    if not result.success:
        warnings.warn(f"{curve.name} {model}: global search did not converge: {result.message}",
                      RuntimeWarning)
    local = least_squares(residual, result.x, bounds=np.asarray(bounds).T,
                          ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=5000)
    if not local.success:
        raise RuntimeError(f"{curve.name} {model}: optimization failed: {local.message}")
    parameters, ripple = unpack(local.x)
    total = baryon_squared + halo_velocity_squared(r, model, parameters, ripple)
    if np.any(total < 0):
        raise ValueError(f"{curve.name} {model}: best fit has negative total velocity squared")
    return (np.append(parameters, ripple) if fit_ripple else parameters,
            objective(local.x), np.sqrt(total))


def _physical_shared_core(curve, baryon, model, density, ratio, ripple, bounds):
    """Find a physical core at fixed shared parameters after a bounded joint fit."""
    def evaluate(log_core):
        core = np.exp(log_core)
        amplitude = np.sqrt(4 * np.pi * G * density * core)
        parameters = [amplitude, core] + ([ratio * core] if ratio is not None else [])
        total = baryon + halo_velocity_squared(curve.radius, model, parameters, ripple)
        if np.any(total < 0):
            return np.inf
        return float(np.sum(((np.sqrt(total) - curve.observed) / curve.error)**2))

    grid = np.linspace(*bounds, 300)
    scores = np.array([evaluate(value) for value in grid])
    index = int(np.argmin(scores))
    if not np.isfinite(scores[index]):
        raise ValueError(f"{curve.name} {model}: no physical core found at shared parameters")
    left, right = grid[max(0, index - 1)], grid[min(len(grid) - 1, index + 1)]
    local = minimize_scalar(evaluate, bounds=(left, right), method="bounded")
    return np.exp(local.x if local.fun < scores[index] else grid[index])


def fit_shared(curves, model, fit_ripple=False):
    """Jointly fit one surface density and one core radius per galaxy."""
    if model not in ("fvs_uncut", "fvs_cut"):
        raise ValueError("shared surface density applies only to FVS models")
    if not curves:
        raise ValueError("at least one galaxy is required")
    limits = []
    for curve, baryon in curves:
        if len(curve.radius) <= 3:
            raise ValueError(f"{curve.name}: at least four points are required")
        speed = max(float(np.max(curve.observed)), float(np.sqrt(np.max(np.abs(baryon)))), 1.0)
        limits.append((speed, float(np.min(curve.radius)), float(np.max(curve.radius))))
    # Sigma0 = v_infinity^2 / (4 pi G r_c), in solar masses per kpc^2.
    sigma_min = min((speed * 1e-3)**2 / (4 * np.pi * G * rmax * 1e3)
                    for speed, _, rmax in limits)
    sigma_max = max((speed * 100)**2 / (4 * np.pi * G * rmin * 1e-3)
                    for speed, rmin, _ in limits)
    bounds = [(np.log(sigma_min), np.log(sigma_max))]
    bounds.extend((np.log(rmin * 1e-3), np.log(rmax * 1e3))
                  for _, rmin, rmax in limits)
    if model == "fvs_cut":
        bounds.append((np.log(1e-3), np.log(1e3)))  # shared R / r_c
    if fit_ripple:
        bounds.append((-RIPPLE_BOUND, RIPPLE_BOUND))

    def unpack(values):
        density = np.exp(values[0])
        cores = np.exp(values[1:1 + len(curves)])
        ratio = np.exp(values[1 + len(curves)]) if model == "fvs_cut" else None
        ripple = values[-1] if fit_ripple else 0.0
        return density, cores, ratio, ripple

    radii = np.concatenate([curve.radius for curve, _ in curves])
    observed = np.concatenate([curve.observed for curve, _ in curves])
    errors = np.concatenate([curve.error for curve, _ in curves])
    baryons = np.concatenate([baryon for _, baryon in curves])
    galaxy_index = np.repeat(np.arange(len(curves)), [len(curve.radius) for curve, _ in curves])
    speeds = np.asarray([speed for speed, _, _ in limits])[galaxy_index]

    def residual(values):
        density, cores, ratio, ripple = unpack(values)
        core = cores[galaxy_index]
        amplitude = np.sqrt(4 * np.pi * G * density * core)
        parameters = [amplitude, core] + ([ratio * core] if ratio is not None else [])
        total = baryons + halo_velocity_squared(radii, model, parameters, ripple)
        return np.where(total >= 0, (np.sqrt(np.maximum(total, 0)) - observed) / errors,
                        (np.sqrt(-np.minimum(total, 0)) + observed + speeds) / errors)

    def objective(values):
        errors = residual(values)
        return float(errors @ errors)

    result = differential_evolution(objective, bounds, seed=42, popsize=4, maxiter=40,
                                    tol=1e-7, polish=False)
    if not result.success:
        warnings.warn(f"shared {model}: global search did not converge: {result.message}",
                      RuntimeWarning)
    sparsity = lil_matrix((len(radii), len(bounds)), dtype=bool)
    sparsity[:, 0] = True
    sparsity[np.arange(len(radii)), 1 + galaxy_index] = True
    sparsity[:, 1 + len(curves):] = True
    local = least_squares(residual, result.x, bounds=np.asarray(bounds).T,
                          jac_sparsity=sparsity.tocsr(),
                          ftol=1e-11, xtol=1e-11, gtol=1e-11,
                          max_nfev=200 if len(curves) > 20 else 5000)
    if local.status == 0:
        warnings.warn(f"shared {model}: local refinement reached its evaluation limit",
                      RuntimeWarning)
    elif not local.success:
        raise RuntimeError(f"shared {model}: optimization failed: {local.message}")
    density, cores, ratio, ripple = unpack(local.x)
    fits = []
    for index, ((curve, baryon), core) in enumerate(zip(curves, cores)):
        amplitude = np.sqrt(4 * np.pi * G * density * core)
        parameters = [amplitude, core] + ([ratio * core] if ratio is not None else [])
        total = baryon + halo_velocity_squared(curve.radius, model, parameters, ripple)
        if np.any(total < 0):
            core = _physical_shared_core(curve, baryon, model, density, ratio, ripple,
                                         bounds[1 + index])
            amplitude = np.sqrt(4 * np.pi * G * density * core)
            parameters = [amplitude, core] + ([ratio * core] if ratio is not None else [])
            total = baryon + halo_velocity_squared(curve.radius, model, parameters, ripple)
            warnings.warn(f"{curve.name} {model}: adjusted core to obtain a physical prediction",
                          RuntimeWarning)
        predicted = np.sqrt(total)
        chi2 = float(np.sum(((predicted - curve.observed) / curve.error)**2))
        fits.append((parameters, chi2, predicted))
    return density, ratio, ripple, fits


def synthetic_curves(baryon_model):
    curves = []
    for galaxy in GALAXIES:
        radius = np.geomspace(0.1 * galaxy["disk_kpc"], 10 * galaxy["disk_kpc"], 30)
        _, _, _, observed = rotation_curves(radius, galaxy, baryon_model="disk")
        _, baryon, _, _ = rotation_curves(radius, galaxy, baryon_model=baryon_model)
        curve = RotationCurve(galaxy["name"], radius, observed,
                              np.full_like(radius, 5.0), np.zeros_like(radius),
                              baryon, np.zeros_like(radius))
        curves.append((curve, baryon**2))
    return curves


def metric_row(name, source, model, n, k, chi2, parameters=None, baryon_model="",
               fit_mode="per-galaxy", ripple=0.0, shared_density=None, shared_ratio=None):
    parameters = parameters if parameters is not None else []
    return {
        "galaxy": name, "source": source, "baryon_model": baryon_model,
        "fit_mode": fit_mode,
        "model": model, "n_points": n,
        "n_fitted": k if k is not None else "", "chi2": chi2 if chi2 is not None else "",
        "chi2_red": chi2 / (n - k) if chi2 is not None and k is not None and n > k else "",
        "aic": chi2 + 2 * k if chi2 is not None and k is not None else "",
        "bic": chi2 + k * np.log(n) if chi2 is not None and k is not None else "",
        "amplitude_km_s": parameters[0] if len(parameters) else "",
        "scale_kpc": parameters[1] if len(parameters) else "",
        "cutoff_kpc": parameters[2] if len(parameters) > 2 else "",
        "ripple_amplitude": ripple if model.startswith("fvs") else "",
        "shared_surface_density_msun_kpc2": shared_density if shared_density is not None else "",
        "shared_cutoff_core_ratio": shared_ratio if shared_ratio is not None else "",
    }


def main(argv=None, _cache=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baryon-model", choices=("disk", "spherical"), default="disk",
                        help="synthetic baryons only; SPARC uses its tabulated components")
    parser.add_argument("--data-dir", type=Path, default=ROOT / "data" / "sparc")
    parser.add_argument("--fit-mode", choices=("per-galaxy", "global", "zero-param"),
                        default="per-galaxy",
                        help="independent fits, shared density, or zero-parameter Version 6")
    parser.add_argument("--fit-ripple", action="store_true",
                        help="also fit and compare ripple variants against smooth models")
    parser.add_argument("--all-modes", action="store_true",
                        help="generate all five comparisons, reusing identical fits")
    parser.add_argument("--fast-modes", action="store_true",
                        help="generate per-galaxy, ripple and zero-parameter comparisons")
    args = parser.parse_args(argv)
    if args.all_modes or args.fast_modes:
        if args.all_modes and args.fast_modes:
            parser.error("--all-modes and --fast-modes cannot be combined")
        if args.fit_mode != "per-galaxy" or args.fit_ripple:
            parser.error("combined modes cannot be combined with a non-default mode or --fit-ripple")
        if args.baryon_model != "disk":
            parser.error("combined modes include zero-param, which requires the disk baryonic template")
        common = ["--data-dir", str(args.data_dir), "--baryon-model", args.baryon_model]
        cache = {}
        modes = [[], ["--fit-ripple"]]
        if args.all_modes:
            modes.extend([["--fit-mode", "global"],
                          ["--fit-mode", "global", "--fit-ripple"]])
        modes.append(["--fit-mode", "zero-param"])
        for mode in modes:
            main(common + mode, cache)
        return
    if args.fit_mode == "zero-param" and args.fit_ripple:
        parser.error("--fit-ripple is not supported with --fit-mode zero-param")
    if args.fit_mode == "zero-param" and args.baryon_model != "disk":
        parser.error("--fit-mode zero-param supports the disk baryonic template")
    sparc = load_sparc_directory(args.data_dir)
    if sparc and args.baryon_model != "disk":
        parser.error("--baryon-model spherical requires synthetic profiles; SPARC "
                     "provides velocity templates, not disk mass and scale")
    source = "sparc" if sparc else "synthetic"
    baryon_model = "sparc_templates" if sparc else args.baryon_model
    curves = ([(curve, sparc_baryon_squared(curve)) for curve in sparc]
              if sparc else synthetic_curves(args.baryon_model))
    if args.fit_mode == "global" and len(curves) < 2:
        parser.error("--fit-mode global requires at least two galaxies")
    results = ROOT / "results"
    results.mkdir(parents=True, exist_ok=True)
    rows = []
    variants = [(model, False) for model in MODELS]
    if args.fit_mode == "per-galaxy":
        variants.insert(1, ("fvs_spiral", False))
    if args.fit_mode == "zero-param":
        variants.insert(0, ("fvs_zero_param", False))
    if args.fit_ripple:
        ripple_models = ("fvs_uncut", "fvs_cut")
        if args.fit_mode == "per-galaxy":
            ripple_models += ("fvs_spiral",)
        variants.extend((model, True) for model in ripple_models)
    fit_results = {}
    cache = _cache if _cache is not None else {}
    for model, ripple_enabled in variants:
        label = model + ("_ripple" if ripple_enabled else "")
        if model == "fvs_zero_param":
            density = ratio = epsilon = None
            fits = []
            for curve, baryon in curves:
                try:
                    params, chi2, predicted = zero_param_prediction(curve, baryon)
                except InvalidZeroParameterPrediction as error:
                    warnings.warn(f"{error}; prediction and aggregate metrics unavailable",
                                  RuntimeWarning)
                    params, chi2 = [], None
                    predicted = np.full_like(curve.radius, np.nan)
                rows.append(metric_row(curve.name, source, label, len(curve.radius), 0,
                                       chi2, params, baryon_model, args.fit_mode))
                fits.append((params, chi2, predicted))
            k_total = 0
        elif args.fit_mode == "global" and model != "nfw":
            key = ("shared", model, ripple_enabled)
            if key not in cache:
                cache[key] = fit_shared(curves, model, ripple_enabled)
            density, ratio, epsilon, fits = cache[key]
            shared = 1 + (model == "fvs_cut") + ripple_enabled
            k_total = len(curves) + shared
            for (curve, _), (params, chi2, _) in zip(curves, fits):
                rows.append(metric_row(curve.name, source, label, len(curve.radius), None,
                                       chi2, params, baryon_model, args.fit_mode,
                                       epsilon, density, ratio))
        else:
            density = ratio = None
            fits = []
            for index, (curve, baryon) in enumerate(curves):
                key = ("curve", index, model, ripple_enabled)
                if key not in cache:
                    cache[key] = fit_curve(curve, baryon, model, ripple_enabled)
                params, chi2, predicted = cache[key]
                epsilon = params[-1] if ripple_enabled else 0.0
                physical = params[:-1] if ripple_enabled else params
                rows.append(metric_row(curve.name, source, label, len(curve.radius),
                                       len(params), chi2, physical, baryon_model,
                                       args.fit_mode, epsilon))
                fits.append((physical, chi2, predicted))
            k_total = len(curves) * (2 + (model == "fvs_cut") + ripple_enabled)
            epsilon = None
        n_total = sum(len(curve.radius) for curve, _ in curves)
        total_chi2 = (sum(fit[1] for fit in fits)
                      if all(fit[1] is not None for fit in fits) else None)
        rows.append(metric_row("ALL", source, label, n_total, k_total, total_chi2,
                               baryon_model=baryon_model, fit_mode=args.fit_mode,
                               ripple=epsilon, shared_density=density, shared_ratio=ratio))
        fit_results[label] = fits
    shown = min(len(curves), 4)
    fig, axes = plt.subplots(1, shown, figsize=(6 * shown, 4.5), squeeze=False,
                             constrained_layout=True)
    for index, (curve, baryon_squared) in enumerate(curves):
        ax = axes[0, index] if index < shown else None
        if ax is not None:
            ax.errorbar(curve.radius, curve.observed, yerr=curve.error, fmt=".", color="black",
                        label="Observed" if sparc else "Synthetic NFW benchmark")
            baryon_plot = np.where(baryon_squared >= 0,
                                   np.sqrt(np.maximum(baryon_squared, 0)), np.nan)
            ax.plot(curve.radius, baryon_plot, label="Baryons")
        if ax is not None:
            for label, fits in fit_results.items():
                order = np.argsort(curve.radius)
                ax.plot(curve.radius[order], fits[index][2][order], label=label,
                        linestyle="--" if label.endswith("_ripple") else "-")
        if ax is not None:
            ax.set(xlabel="Radius (kpc)", ylabel="Circular speed (km/s)", title=curve.name)
            ax.legend(fontsize="small")
    suffix = {"per-galaxy": "", "global": "_global", "zero-param": "_zero_param"}[args.fit_mode]
    suffix += "_ripple" if args.fit_ripple else ""
    path = results / f"track_c_galaxy_summary{suffix}.csv"
    with path.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    fig.suptitle(f"{source.upper()} {args.fit_mode} exploratory fits (showing {shown} of {len(curves)} galaxies)")
    fig.savefig(ROOT / "track_c_galaxies" / f"galaxy_rotation_comparison{suffix}.png", dpi=150)
    plt.close(fig)
    print(f"Wrote {path} and Track C plot ({source}; {len(curves)} galaxies)")


if __name__ == "__main__":
    main()
