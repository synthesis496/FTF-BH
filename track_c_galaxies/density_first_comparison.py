#!/usr/bin/env python3
"""Fit the density-first log-periodic halo without changing legacy Track C outputs."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import json
import os
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_simpson
from scipy.interpolate import PchipInterpolator
from scipy.optimize import least_squares
from scipy.sparse import lil_matrix
from scipy.special import expit

if __package__:
    from . import galaxy_rotation_test as legacy
    from .sparc_loader import load_sparc_directory
else:
    import galaxy_rotation_test as legacy
    from sparc_loader import load_sparc_directory


FIXED_BASES = {
    "rho_mod_phi": legacy.PHI,
    "rho_mod_sqrt2": float(np.sqrt(2.0)),
    "rho_mod_two": 2.0,
}
MODEL_NAMES = ("rho_cut", *FIXED_BASES, "rho_mod_continuous", "nfw")
EPSILON_FIT_BOUND = 0.999
CONTINUOUS_BASE_BOUNDS = (1.25, 4.0)
HOLDOUT_STRIDE = 5
HOLDOUT_OFFSET = 2
INFLUENTIAL_GALAXIES = ("UGC06787", "UGC09133", "UGC02953")


def _validate_density_parameters(amplitude, core, cutoff, epsilon, base):
    values = np.asarray([amplitude, core, cutoff, epsilon, base], dtype=float)
    if not np.all(np.isfinite(values)):
        raise ValueError("density parameters must be finite")
    if amplitude < 0 or core <= 0 or cutoff <= 0:
        raise ValueError("amplitude must be nonnegative and core and cutoff positive")
    if abs(epsilon) >= 1:
        raise ValueError("density modulation requires |epsilon| < 1")
    if base <= 1:
        raise ValueError("log-periodic base must be greater than 1")


def rho_cut(radius, amplitude, core, cutoff):
    """Finite-mass density rho_cut in solar masses per cubic kpc."""
    radius = np.asarray(radius, dtype=float)
    if (np.any(~np.isfinite(radius)) or np.any(radius < 0)
            or not np.isfinite(amplitude) or amplitude < 0
            or not np.isfinite(core) or core <= 0
            or not np.isfinite(cutoff) or cutoff <= 0):
        raise ValueError("radii must be finite/nonnegative; amplitude >= 0 and scales > 0")
    return amplitude**2 / (
        4 * np.pi * legacy.G * (radius**2 + core**2) * (1 + (radius / cutoff)**2)
    )


def rho_mod(radius, amplitude, core, cutoff, epsilon, base):
    """Positive log-periodically modulated density for strictly positive radii."""
    radius = np.asarray(radius, dtype=float)
    _validate_density_parameters(amplitude, core, cutoff, epsilon, base)
    if np.any(~np.isfinite(radius)) or np.any(radius <= 0):
        raise ValueError("modulated density is defined for finite radii r > 0")
    modulation = 1 + epsilon * np.sin(2 * np.pi * np.log(radius / core) / np.log(base))
    return rho_cut(radius, amplitude, core, cutoff) * modulation


def mass_cut(radius, amplitude, core, cutoff):
    """Analytic enclosed mass of rho_cut, including its finite total mass."""
    radius = np.asarray(radius, dtype=float)
    if (np.any(~np.isfinite(radius)) or np.any(radius < 0)
            or not np.isfinite(amplitude) or amplitude < 0
            or not np.isfinite(core) or core <= 0
            or not np.isfinite(cutoff) or cutoff <= 0):
        raise ValueError("radii must be finite/nonnegative; amplitude >= 0 and scales > 0")
    if np.isclose(core, cutoff, rtol=1e-10, atol=0):
        x = radius / core
        integral = core / 2 * (np.arctan(x) - x / (1 + x**2))
    else:
        integral = cutoff**2 / (cutoff**2 - core**2) * (
            cutoff * np.arctan(radius / cutoff) - core * np.arctan(radius / core)
        )
    return amplitude**2 / legacy.G * integral


def mass_cut_total(amplitude, core, cutoff):
    """Analytic M_cut(infinity)."""
    if (not np.isfinite(amplitude) or amplitude < 0
            or not np.isfinite(core) or core <= 0
            or not np.isfinite(cutoff) or cutoff <= 0):
        raise ValueError("amplitude must be nonnegative and scales positive")
    return np.pi * amplitude**2 * cutoff**2 / (2 * legacy.G * (cutoff + core))


def _log_radius_mass_integrand(log_radius_over_core, core, cutoff, amplitude,
                               epsilon, base):
    """dM/dlog(r/core), evaluated stably in the logarithmic radial coordinate."""
    log_cut_core = np.log(cutoff / core)
    radial_factor = (
        core * np.exp(log_radius_over_core)
        * expit(2 * log_radius_over_core)
        * expit(2 * (log_cut_core - log_radius_over_core))
    )
    phase = 2 * np.pi * log_radius_over_core / np.log(base)
    return (amplitude**2 / legacy.G * radial_factor
            * (1 + epsilon * np.sin(phase)))


def mass_mod(radius, amplitude, core, cutoff, epsilon, base,
             samples_per_period=48, tail_log_span=12.0):
    """Numerically integrate M_mod(r) on a log-radius grid.

    Composite Simpson integration resolves each modulation period with at least
    ``samples_per_period`` intervals; monotone cubic interpolation evaluates the
    cumulative integral at requested radii. The omitted central tail is bounded
    by the r^3 core asymptote.
    """
    radius = np.asarray(radius, dtype=float)
    _validate_density_parameters(amplitude, core, cutoff, epsilon, base)
    if (np.any(~np.isfinite(radius)) or np.any(radius <= 0)
            or not isinstance(samples_per_period, int) or samples_per_period < 8
            or not np.isfinite(tail_log_span) or tail_log_span < 8):
        raise ValueError("radii must be positive; integration resolution/tail is invalid")
    target_x = np.log(radius / core)
    period = np.log(base)
    step = min(0.02, period / samples_per_period)
    x_min = float(np.min(target_x) - tail_log_span)
    x_max = float(np.max(target_x))
    count = max(2, int(np.ceil((x_max - x_min) / step)))
    grid = np.linspace(x_min, x_max, count + 1)
    integrand = _log_radius_mass_integrand(grid, core, cutoff, amplitude, epsilon, base)
    cumulative = cumulative_simpson(integrand, x=grid, initial=0.0)
    interpolator = PchipInterpolator(grid, cumulative, extrapolate=False)
    numerical = interpolator(target_x)
    return numerical


def mass_mod_total(amplitude, core, cutoff, epsilon, base,
                   samples_per_period=48, tail_log_span=12.0):
    """Numerically integrate the full modulated mass with explicit tail control."""
    _validate_density_parameters(amplitude, core, cutoff, epsilon, base)
    if not isinstance(samples_per_period, int) or samples_per_period < 8:
        raise ValueError("samples_per_period must be an integer of at least 8")
    if not np.isfinite(tail_log_span) or tail_log_span < 8:
        raise ValueError("tail_log_span must be finite and at least 8")
    period = np.log(base)
    step = min(0.02, period / samples_per_period)
    x_min = -tail_log_span
    x_max = max(0.0, np.log(cutoff / core)) + tail_log_span
    count = max(2, int(np.ceil((x_max - x_min) / step)))
    grid = np.linspace(x_min, x_max, count + 1)
    integrand = _log_radius_mass_integrand(grid, core, cutoff, amplitude, epsilon, base)
    integral = float(cumulative_simpson(integrand, x=grid, initial=0.0)[-1])
    return integral


def modulated_velocity_squared(radius, amplitude, core, cutoff, epsilon, base):
    """Compute G M_mod(r)/r directly; no velocity-squared clipping is applied."""
    radius = np.asarray(radius, dtype=float)
    return legacy.G * mass_mod(
        radius, amplitude, core, cutoff, epsilon, base
    ) / radius


def _holdout_mask(radius):
    """Deterministic radial-stratified point split, independent of model values."""
    radius = np.asarray(radius, dtype=float)
    if radius.size < 4:
        raise ValueError("each curve needs at least four points")
    if radius.size == 4:
        return np.zeros(radius.size, dtype=bool)
    order = np.argsort(radius, kind="stable")
    mask = np.zeros(radius.size, dtype=bool)
    mask[order[HOLDOUT_OFFSET::HOLDOUT_STRIDE]] = True
    if np.count_nonzero(mask) == 0 or np.count_nonzero(~mask) < 4:
        raise ValueError("each curve needs at least four training points and one holdout")
    return mask


def _local_parameter_layout(model, speed_limit, radius):
    low_amp, high_amp = speed_limit * 1e-3, speed_limit * 100
    low_scale, high_scale = np.min(radius) * 1e-3, np.max(radius) * 1e3
    if model == "nfw":
        initial = [np.log(speed_limit), np.log(np.sqrt(low_scale * high_scale))]
        lower = [np.log(low_amp), np.log(low_scale)]
        upper = [np.log(high_amp), np.log(high_scale)]
    else:
        initial = [np.log(speed_limit), np.log(np.sqrt(low_scale * high_scale)),
                   np.log(max(np.max(radius) * 2, low_scale))]
        lower = [np.log(low_amp), np.log(low_scale), np.log(low_scale)]
        upper = [np.log(high_amp), np.log(high_scale), np.log(high_scale)]
        if model != "rho_cut":
            initial.append(0.0)
            lower.append(-4.0)
            upper.append(4.0)
    return np.asarray(initial), np.asarray(lower), np.asarray(upper)


def _decode_local(values, model, base):
    if model == "nfw":
        return {"amplitude": np.exp(values[0]), "scale": np.exp(values[1])}
    result = {
        "amplitude": np.exp(values[0]),
        "core": np.exp(values[1]),
        "cutoff": np.exp(values[2]),
        "epsilon": 0.0 if model == "rho_cut" else EPSILON_FIT_BOUND * np.tanh(values[3] / 4),
        "base": None if model == "rho_cut" else (
            legacy.PHI if base is None else base
        ),
    }
    return result


def _model_velocity_squared(radius, model, parameters):
    if model == "nfw":
        return legacy.halo_velocity_squared(
            radius, "nfw", [parameters["amplitude"], parameters["scale"]]
        )
    if model == "rho_cut":
        return legacy.G * mass_cut(
            radius, parameters["amplitude"], parameters["core"], parameters["cutoff"]
        ) / radius
    return modulated_velocity_squared(
        radius, parameters["amplitude"], parameters["core"], parameters["cutoff"],
        parameters["epsilon"], parameters["base"],
    )


def _curve_speed_limit(curve, baryon_squared, mask=None):
    observed = curve.observed if mask is None else curve.observed[mask]
    baryon = baryon_squared if mask is None else baryon_squared[mask]
    return max(float(np.max(observed)),
               float(np.sqrt(np.max(np.abs(baryon)))), 1.0)


def _encode_local(parameters, model):
    if model == "nfw":
        return np.log([parameters["amplitude"], parameters["scale"]])
    values = [
        np.log(parameters["amplitude"]),
        np.log(parameters["core"]),
        np.log(parameters["cutoff"]),
    ]
    if model != "rho_cut":
        epsilon = np.clip(
            parameters["epsilon"] / EPSILON_FIT_BOUND, -0.999999, 0.999999
        )
        values.append(4 * np.arctanh(epsilon))
    return np.asarray(values)


def _near_parameter_boundary(vector, lower, upper):
    scale = np.maximum(1.0, np.maximum(np.abs(lower), np.abs(upper)))
    tolerance = 1e-7 * scale
    return bool(np.any(vector - lower <= tolerance)
                or np.any(upper - vector <= tolerance))


def fit_models(curves, masks, model, base=None, max_nfev=500, initial_fit=None):
    """Jointly fit per-galaxy nuisance parameters with a shared fixed/fit base."""
    if len(curves) != len(masks) or not curves:
        raise ValueError("curves and masks must have the same nonzero length")
    if model not in (*MODEL_NAMES, "rho_mod_frozen"):
        raise ValueError(f"unknown model: {model}")
    if model in FIXED_BASES:
        base = FIXED_BASES[model]
    if model == "rho_mod_continuous":
        if base is not None and (not np.isfinite(base) or base <= 1):
            raise ValueError("continuous base initial value must exceed 1")
        base = legacy.PHI if base is None else float(base)
    elif model == "rho_cut":
        base = None
    elif model == "nfw":
        base = None
    elif model == "rho_mod_frozen":
        if base is None or not np.isfinite(base) or base <= 1:
            raise ValueError("frozen base must exceed 1")
    elif model not in FIXED_BASES:
        raise ValueError(f"invalid model/base combination: {model}/{base}")

    layouts = []
    for (curve, baryon), mask in zip(curves, masks):
        mask = np.asarray(mask, dtype=bool)
        if mask.shape != curve.radius.shape or np.count_nonzero(mask) < 4:
            raise ValueError(f"{curve.name}: invalid training mask")
        layouts.append(_local_parameter_layout(
            model, _curve_speed_limit(curve, baryon, mask), curve.radius
        ))

    local_size = len(layouts[0][0])
    if any(len(initial) != local_size for initial, _, _ in layouts):
        raise ValueError("inconsistent model parameter layout")
    has_shared_base = model == "rho_mod_continuous"
    n_parameters = local_size * len(curves) + has_shared_base
    initial = np.concatenate([layout[0] for layout in layouts]
                             + ([np.array([np.log(base)])] if has_shared_base else []))
    lower = np.concatenate([layout[1] for layout in layouts]
                           + ([np.array([np.log(CONTINUOUS_BASE_BOUNDS[0])])]
                              if has_shared_base else []))
    upper = np.concatenate([layout[2] for layout in layouts]
                           + ([np.array([np.log(CONTINUOUS_BASE_BOUNDS[1])])]
                              if has_shared_base else []))
    row_count = sum(np.count_nonzero(mask) for mask in masks)
    sparsity = lil_matrix((row_count, n_parameters), dtype=bool)
    row = 0
    for index, ((curve, _), mask) in enumerate(zip(curves, masks)):
        count = np.count_nonzero(mask)
        start = index * local_size
        sparsity[row:row + count, start:start + local_size] = True
        if has_shared_base:
            sparsity[row:row + count, -1] = True
        row += count

    def residual(vector):
        shared_base = float(np.exp(vector[-1])) if has_shared_base else base
        chunks = []
        for index, ((curve, baryon), mask) in enumerate(zip(curves, masks)):
            local = vector[index * local_size:(index + 1) * local_size]
            params = _decode_local(local, model, shared_base)
            total = baryon[mask] + _model_velocity_squared(
                curve.radius[mask], model, params
            )
            scale = _curve_speed_limit(curve, baryon, mask)
            residual_values = np.empty_like(total)
            physical = total >= 0
            residual_values[physical] = (
                np.sqrt(total[physical]) - curve.observed[mask][physical]
            ) / curve.error[mask][physical]
            residual_values[~physical] = (
                np.sqrt(-total[~physical]) + curve.observed[mask][~physical] + scale
            ) / curve.error[mask][~physical]
            chunks.append(residual_values)
        return np.concatenate(chunks)

    warm_start = None
    if initial_fit is not None:
        fitted_by_name = {
            curve.name: parameters
            for (curve, _), parameters in zip(
                initial_fit["_curves"], initial_fit["parameters"]
            )
        }
        try:
            warm_locals = [
                _encode_local(fitted_by_name[curve.name], model)
                for curve, _ in curves
            ]
        except KeyError as error:
            raise ValueError(f"warm-start fit is missing {error.args[0]}") from error
        warm_start = np.concatenate(
            warm_locals + ([np.array([np.log(initial_fit["base"])])]
                           if has_shared_base else [])
        )
        margin = 1e-8 * np.maximum(1.0, upper - lower)
        warm_start = np.maximum(lower + margin, np.minimum(upper - margin, warm_start))

    def optimize(start):
        return least_squares(
            residual, start, bounds=(lower, upper), jac_sparsity=sparsity.tocsr(),
            x_scale="jac", ftol=2e-8, xtol=2e-8, gtol=2e-8, max_nfev=max_nfev,
        )

    fits = []
    warm_start_used = False
    global_fallback = False
    if warm_start is not None:
        candidate = optimize(warm_start)
        if (candidate.success and np.all(np.isfinite(candidate.fun))
                and not _near_parameter_boundary(candidate.x, lower, upper)):
            fits.append(candidate)
            warm_start_used = True
        else:
            global_fallback = True

    start_candidates = [] if fits else [initial]
    if not fits and model != "nfw":
        for epsilon_start in (-1.0, 1.0):
            candidate = initial.copy()
            for index in range(len(curves)):
                if model != "rho_cut":
                    candidate[index * local_size + 3] = epsilon_start
            start_candidates.append(candidate)
    for start in start_candidates:
        result = optimize(start)
        if result.success and np.all(np.isfinite(result.fun)):
            fits.append(result)
    if not fits:
        raise RuntimeError(f"{model}: no locally converged physical parameter fit")
    result = min(fits, key=lambda fit: float(fit.fun @ fit.fun))
    shared_base = float(np.exp(result.x[-1])) if has_shared_base else base
    parameters = [
        _decode_local(result.x[i * local_size:(i + 1) * local_size], model, shared_base)
        for i in range(len(curves))
    ]
    return {
        "parameters": parameters,
        "base": shared_base,
        "chi2": float(result.fun @ result.fun),
        "optimizer_success": bool(result.success),
        "nfev": int(result.nfev),
        "jacobian": result.jac,
        "vector": result.x,
        "model": model,
        "local_size": local_size,
        "_curves": curves,
        "warm_start_used": warm_start_used,
        "global_fallback": global_fallback,
    }


def score_holdout(curves, masks, model, fit):
    """Evaluate the disjoint radial holdout without refitting parameters."""
    rows = []
    total = 0.0
    points = 0
    for (curve, baryon), train_mask, params in zip(curves, masks, fit["parameters"]):
        test = ~np.asarray(train_mask, dtype=bool)
        if not np.any(test):
            rows.append({"galaxy": curve.name, "n_holdout": 0, "chi2": None,
                         "physical_predictions": 0, "total_predictions": 0})
            continue
        total_v2 = baryon[test] + _model_velocity_squared(curve.radius[test], model, params)
        physical = total_v2 >= 0
        residual = np.empty_like(total_v2)
        residual[physical] = (
            np.sqrt(total_v2[physical]) - curve.observed[test][physical]
        ) / curve.error[test][physical]
        residual[~physical] = (
            np.sqrt(-total_v2[~physical]) + curve.observed[test][~physical]
            + _curve_speed_limit(curve, baryon, train_mask)
        ) / curve.error[test][~physical]
        chi2 = float(residual @ residual)
        rows.append({"galaxy": curve.name, "n_holdout": int(np.count_nonzero(test)),
                     "chi2": chi2, "physical_predictions": int(np.count_nonzero(physical)),
                     "total_predictions": int(len(total_v2))})
        total += chi2
        points += len(total_v2)
    return {"chi2": total, "n_points": points, "by_galaxy": rows}


def _base_interval(fit, model, curves, masks):
    """Approximate shared-base 95% Wald interval from the sparse least-squares Jacobian."""
    if model != "rho_mod_continuous":
        return None
    jacobian = fit["jacobian"].tocsr()
    local_size = fit["local_size"]
    row_start = 0
    profile_information = 0.0
    for index, ((curve, _), mask) in enumerate(zip(curves, masks)):
        count = int(np.count_nonzero(mask))
        rows = jacobian[row_start:row_start + count]
        local_jacobian = rows[:, index * local_size:(index + 1) * local_size].toarray()
        base_jacobian = rows[:, -1].toarray().ravel()
        information_local = local_jacobian.T @ local_jacobian
        cross = local_jacobian.T @ base_jacobian
        information_base = float(base_jacobian @ base_jacobian)
        profile_information += information_base - float(
            cross @ np.linalg.pinv(information_local, hermitian=True) @ cross
        )
        row_start += count
    if not np.isfinite(profile_information) or profile_information <= 0:
        return {
            "lower": CONTINUOUS_BASE_BOUNDS[0],
            "upper": CONTINUOUS_BASE_BOUNDS[1],
            "method": "unidentified profile; full search bounds reported",
            "overlaps_base_2": True,
        }
    variance_log_base = 1.0 / profile_information
    standard_error = np.sqrt(variance_log_base)
    log_base = np.log(fit["base"])
    lower = max(CONTINUOUS_BASE_BOUNDS[0], float(np.exp(log_base - 1.96 * standard_error)))
    upper = min(CONTINUOUS_BASE_BOUNDS[1], float(np.exp(log_base + 1.96 * standard_error)))
    return {
        "lower": lower, "upper": upper,
        "method": "approximate 95% likelihood-based Wald interval; not Bayesian credible interval",
        "overlaps_base_2": lower <= 2.0 <= upper,
    }


def _parameter_count(model, galaxy_count):
    per_galaxy = {
        "rho_cut": 3,
        "rho_mod_phi": 4,
        "rho_mod_sqrt2": 4,
        "rho_mod_two": 4,
        "rho_mod_continuous": 4,
        "nfw": 2,
    }[model]
    return per_galaxy * galaxy_count + (1 if model == "rho_mod_continuous" else 0)


def run_comparison(curves, max_nfev=500):
    """Run full-sample fits and deterministic within-galaxy radial holdout checks."""
    if not curves:
        raise ValueError("at least one galaxy is required")
    names = [curve.name for curve, _ in curves]
    if len(set(names)) != len(names):
        raise ValueError("duplicate galaxy names")
    masks = [~_holdout_mask(curve.radius) for curve, _ in curves]
    results = {}
    for model in MODEL_NAMES:
        base = FIXED_BASES.get(model, legacy.PHI if model == "rho_mod_continuous" else None)
        full_masks = [np.ones_like(mask, dtype=bool) for mask in masks]
        full = fit_models(curves, full_masks, model, base, max_nfev)
        train = fit_models(curves, masks, model, base, max_nfev)
        holdout = score_holdout(curves, masks, model, train)
        full_count = sum(len(curve.radius) for curve, _ in curves)
        parameter_count = _parameter_count(model, len(curves))
        full["aic"] = full["chi2"] + 2 * parameter_count
        full["bic"] = full["chi2"] + parameter_count * np.log(full_count)
        results[model] = {
            "full_sample": {
                "chi2": full["chi2"], "n_points": full_count,
                "n_parameters": parameter_count, "aic": full["aic"], "bic": full["bic"],
                "base": full["base"],
                "optimizer_success": full["optimizer_success"],
                "optimizer_function_evaluations": full["nfev"],
                "per_galaxy_parameters": full["parameters"],
            },
            "radial_holdout": holdout,
            "radial_holdout_training_parameters": train["parameters"],
            "radial_holdout_optimizer_success": train["optimizer_success"],
            "continuous_base_interval": _base_interval(train, model, curves, masks),
            "_full_fit": full,
            "_train_fit": train,
        }

    target_comparisons = {
        "nfw": results["nfw"]["radial_holdout"]["chi2"],
        "rho_cut": results["rho_cut"]["radial_holdout"]["chi2"],
    }
    continuous_score = results["rho_mod_continuous"]["radial_holdout"]["chi2"]
    beats = {name: continuous_score < score for name, score in target_comparisons.items()}
    interval = results["rho_mod_continuous"]["continuous_base_interval"]
    overlap_two = None if interval is None else interval.get("overlaps_base_2")
    results["held_out_falsification"] = {
        "rule": "Reject base-phi claim if the continuous-base interval overlaps 2 or the continuous-base model fails to beat either NFW or unmodulated rho_cut on held-out points.",
        "continuous_base_interval_overlaps_2": overlap_two,
        "continuous_beats_holdout_baselines": beats,
        "continuous_beats_both_holdout_baselines": all(beats.values()),
        "reject_base_phi_claim": bool(overlap_two is True or not all(beats.values())),
    }

    full_scores = {
        model: entry["full_sample"]["chi2"]
        for model, entry in results.items() if model in MODEL_NAMES
    }
    galaxy_influence = {}
    per_galaxy_scores = {}
    for model in MODEL_NAMES:
        fit = results[model]["_full_fit"]
        model_scores = []
        physical_counts = []
        for (curve, baryon), params in zip(curves, fit["parameters"]):
            total_v2 = baryon + _model_velocity_squared(curve.radius, model, params)
            physical = total_v2 >= 0
            physical_counts.append(int(np.count_nonzero(physical)))
            residual = np.empty_like(total_v2)
            residual[physical] = (
                np.sqrt(total_v2[physical]) - curve.observed[physical]
            ) / curve.error[physical]
            residual[~physical] = (
                np.sqrt(-total_v2[~physical]) + curve.observed[~physical]
                + _curve_speed_limit(curve, baryon)
            ) / curve.error[~physical]
            model_scores.append(float(residual @ residual))
        results[model]["full_sample"]["physical_predictions"] = sum(physical_counts)
        results[model]["full_sample"]["total_predictions"] = sum(
            len(curve.radius) for curve, _ in curves
        )
        results[model]["full_sample"]["per_galaxy_chi2"] = {
            curve.name: score for (curve, _), score in zip(curves, model_scores)
        }
        per_galaxy_scores[model] = {
            curve.name: score for (curve, _), score in zip(curves, model_scores)
        }
        galaxy_influence[model] = {
            "leave_one_galaxy_out_total_chi2": [
                {"galaxy": name, "chi2_without_galaxy": full_scores[model] - score,
                 "delta_from_full_chi2": -score}
                for name, score in per_galaxy_scores[model].items()
            ],
            "largest_contributors": sorted(
                [{"galaxy": name, "chi2_contribution": score}
                 for name, score in per_galaxy_scores[model].items()],
                key=lambda row: (-row["chi2_contribution"], row["galaxy"]),
            )[:10],
            "requested_galaxies": [
                {"galaxy": name, "present": name in per_galaxy_scores[model],
                 "chi2_contribution": per_galaxy_scores[model].get(name)}
                for name in INFLUENTIAL_GALAXIES
            ],
            "method": "remove each galaxy's full-fit chi-squared contribution; parameters are not refit for each omission",
        }
    for model in MODEL_NAMES:
        del results[model]["_full_fit"]
        del results[model]["_train_fit"]
    return results, galaxy_influence


def _stable_galaxy_seed(seed, name):
    """Derive a process-independent seed for any galaxy-scoped stochastic work."""
    words = np.frombuffer(name.encode("utf-8"), dtype=np.uint8).astype(np.uint32)
    return int(np.random.SeedSequence([seed, *words.tolist()]).generate_state(1)[0])


def _fit_leave_one_galaxy_out(task):
    index, ordered, full_fit, max_nfev, seed = task
    curve = ordered[index][0]
    subset = ordered[:index] + ordered[index + 1:]
    masks = [np.ones_like(item.radius, dtype=bool) for item, _ in subset]
    # The per-galaxy seed is stable across process counts; current least-squares
    # fitting is deterministic and does not consume random numbers.
    _stable_galaxy_seed(seed, curve.name)
    omitted_fit = fit_models(
        subset, masks, "rho_mod_continuous", max_nfev=max_nfev,
        initial_fit=full_fit,
    )
    return {
        "galaxy": curve.name,
        "rng_seed": _stable_galaxy_seed(seed, curve.name),
        "base_without_galaxy": omitted_fit["base"],
        "base_delta": omitted_fit["base"] - full_fit["base"],
        "warm_start_used": omitted_fit["warm_start_used"],
        "global_fallback": omitted_fit["global_fallback"],
        "optimizer_function_evaluations": omitted_fit["nfev"],
    }


_LOO_WORKER_CONTEXT = None


def _initialize_loo_worker(ordered, full_fit, max_nfev, seed):
    global _LOO_WORKER_CONTEXT
    _LOO_WORKER_CONTEXT = (ordered, full_fit, max_nfev, seed)


def _fit_leave_one_galaxy_out_worker(index):
    ordered, full_fit, max_nfev, seed = _LOO_WORKER_CONTEXT
    return _fit_leave_one_galaxy_out(
        (index, ordered, full_fit, max_nfev, seed)
    )


def galaxy_holdout_comparison(curves, max_nfev=500, seed=496, workers=1):
    """Fit the shared base on training galaxies and score new galaxies' held-out radii."""
    if not isinstance(workers, int) or workers < 1:
        raise ValueError("workers must be a positive integer")
    if len(curves) < 3:
        raise ValueError("galaxy-level holdout requires at least three galaxies")
    ordered = sorted(curves, key=lambda item: item[0].name)
    if len({curve.name for curve, _ in ordered}) != len(ordered):
        raise ValueError("duplicate galaxy names")
    for curve, _ in ordered:
        _holdout_mask(curve.radius)
    eligible = [i for i, (curve, _) in enumerate(ordered)
                if np.any(_holdout_mask(curve.radius))]
    if len(eligible) < 2:
        raise ValueError("galaxy holdout requires at least two curves with five or more points")
    permutation = np.random.default_rng(seed).permutation(eligible)
    count = max(1, len(eligible) // 5)
    heldout_indices = set(permutation[:count])
    train = [curve for i, curve in enumerate(ordered) if i not in heldout_indices]
    heldout = [curve for i, curve in enumerate(ordered) if i in heldout_indices]
    train_masks = [np.ones_like(curve.radius, dtype=bool) for curve, _ in train]
    full_masks = [np.ones_like(curve.radius, dtype=bool) for curve, _ in ordered]
    frozen_fit = fit_models(train, train_masks, "rho_mod_continuous", max_nfev=max_nfev)
    interval = _base_interval(frozen_fit, "rho_mod_continuous", train, train_masks)
    calibration_masks = [~_holdout_mask(curve.radius) for curve, _ in heldout]
    scores = {}
    for model in MODEL_NAMES:
        actual_model = "rho_mod_frozen" if model == "rho_mod_continuous" else model
        base = frozen_fit["base"] if model == "rho_mod_continuous" else None
        fit = fit_models(heldout, calibration_masks, actual_model, base, max_nfev)
        scores[model] = score_holdout(heldout, calibration_masks, actual_model, fit)

    all_fit = fit_models(
        ordered, full_masks, "rho_mod_continuous", max_nfev=max_nfev
    )
    warm_fit = {
        "parameters": all_fit["parameters"],
        "base": all_fit["base"],
        "_curves": ordered,
    }
    if workers == 1:
        influence = [
            _fit_leave_one_galaxy_out(
                (index, ordered, warm_fit, max_nfev, seed)
            )
            for index in range(len(ordered))
        ]
    else:
        with ProcessPoolExecutor(
                max_workers=workers,
                initializer=_initialize_loo_worker,
                initargs=(ordered, warm_fit, max_nfev, seed)) as executor:
            influence = list(executor.map(
                _fit_leave_one_galaxy_out_worker, range(len(ordered))
            ))
    for index, item in enumerate(influence):
        item["heldout_galaxy"] = index in heldout_indices
    control_scores = {name: scores[name]["chi2"] for name in ("nfw", "rho_cut")}
    target = scores["rho_mod_continuous"]["chi2"]
    beats = {name: target < value for name, value in control_scores.items()}
    return {
        "seed": seed,
        "training_galaxies": [curve.name for curve, _ in train],
        "heldout_galaxies": [curve.name for curve, _ in heldout],
        "radial_holdout_ineligible": [curve.name for curve, _ in ordered
                                     if not np.any(_holdout_mask(curve.radius))],
        "workers": workers,
        "method": "Fit shared base on disjoint training galaxies; calibrate nuisance parameters on 80% of each held-out galaxy's radii and score remaining radii.",
        "shared_base": frozen_fit["base"], "base_interval": interval,
        "scores": scores,
        "falsification": {
            "interval_overlaps_2": interval["overlaps_base_2"],
            "beats_baselines": beats,
            "exploratory_raw_reject": bool(interval["overlaps_base_2"] or not all(beats.values())),
            "formal_result": "inconclusive",
            "limitation": "Exploratory raw-score rule, without preregistration or trials correction; Wald interval is not a Bayesian credible interval.",
        },
        "leave_one_galaxy_out": {
            "full_base": all_fit["base"], "refitted_base_deltas": influence,
            "requested": [
                ({"present": True, **item} if item is not None
                 else {"galaxy": name, "present": False})
                for name in INFLUENTIAL_GALAXIES
                for item in [next((row for row in influence if row["galaxy"] == name), None)]
            ],
            "method": "Warm-start from the full-sample shared base and per-galaxy parameters; locally refine each omission, falling back to the existing global multi-start search on convergence or boundary failure. Delta is omitted-fit minus full-fit base.",
        },
    }


def load_curves(data_dir, baryon_model="disk"):
    """Use local SPARC data when present; otherwise deterministic offline benchmarks."""
    curves = load_sparc_directory(data_dir)
    if curves:
        if baryon_model != "disk":
            raise ValueError("SPARC supplies baryonic templates; synthetic baryon options only")
        return [(curve, legacy.sparc_baryon_squared(curve)) for curve in curves], "sparc"
    return legacy.synthetic_curves(baryon_model), "synthetic"


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=legacy.ROOT / "data" / "sparc")
    parser.add_argument("--baryon-model", choices=("disk", "spherical"), default="disk")
    parser.add_argument("--output-prefix", type=Path,
                        default=legacy.ROOT / "results" / "track_c_density_base_v2")
    parser.add_argument("--max-nfev", type=int, default=500)
    parser.add_argument("--workers", type=int,
                        default=min(os.cpu_count() or 1, 8),
                        help="leave-one-galaxy-out worker processes (default: CPU count capped at 8)")
    parser.add_argument("--galaxy-holdout", action="store_true",
                        help="also fit a galaxy-level holdout and refitted leave-one-galaxy-out base influence")
    args = parser.parse_args(argv)
    if args.max_nfev < 1:
        parser.error("--max-nfev must be positive")
    if args.workers < 1:
        parser.error("--workers must be positive")
    curves, source = load_curves(args.data_dir, args.baryon_model)
    try:
        results, influence = run_comparison(curves, max_nfev=args.max_nfev)
        galaxy_holdout = (galaxy_holdout_comparison(
            curves, max_nfev=args.max_nfev, workers=args.workers
        )
                          if args.galaxy_holdout else None)
    except (ValueError, RuntimeError) as error:
        parser.error(str(error))
    output_prefix = args.output_prefix
    output_prefix.parent.mkdir(parents=True, exist_ok=True)
    csv_path = output_prefix.with_name(output_prefix.name + "_per_galaxy.csv")
    json_path = output_prefix.with_name(output_prefix.name + "_summary.json")
    galaxy_csv_path = output_prefix.with_name(output_prefix.name + "_galaxy_holdout.csv")
    if csv_path.exists() or json_path.exists() or (args.galaxy_holdout and galaxy_csv_path.exists()):
        parser.error("versioned output already exists; choose a new --output-prefix")
    rows = []
    for model in MODEL_NAMES:
        entry = results[model]
        for index, (curve, _) in enumerate(curves):
            full = entry["full_sample"]
            holdout = entry["radial_holdout"]["by_galaxy"][index]
            full_parameters = full["per_galaxy_parameters"][index]
            train_parameters = entry["radial_holdout_training_parameters"][index]
            rows.append({
                "galaxy": curve.name, "source": source, "model": model,
                "base": full["base"] if model != "nfw" else "",
                "n_points": len(curve.radius), "train_points": int(len(curve.radius) - holdout["n_holdout"]),
                "holdout_points": holdout["n_holdout"],
                "full_sample_chi2": full["per_galaxy_chi2"][curve.name],
                "holdout_chi2": holdout["chi2"],
                "n_parameters_total": full["n_parameters"],
                "full_amplitude_km_s": full_parameters["amplitude"],
                "full_core_kpc": full_parameters.get("core", full_parameters.get("scale", "")),
                "full_cutoff_kpc": full_parameters.get("cutoff", ""),
                "full_epsilon": full_parameters.get("epsilon", ""),
                "train_amplitude_km_s": train_parameters["amplitude"],
                "train_core_kpc": train_parameters.get("core", train_parameters.get("scale", "")),
                "train_cutoff_kpc": train_parameters.get("cutoff", ""),
                "train_epsilon": train_parameters.get("epsilon", ""),
            })
    summary = {
        "schema_version": 1,
        "source": source,
        "galaxies": len(curves),
        "points": sum(len(curve.radius) for curve, _ in curves),
        "split": {
            "method": "deterministic radial rank split within each galaxy",
            "holdout_stride": HOLDOUT_STRIDE, "holdout_offset": HOLDOUT_OFFSET,
            "holdout_fraction_approx": 1 / HOLDOUT_STRIDE,
        },
        "parameter_bounds": {
            "amplitude_km_s": "0.001 to 100 times per-galaxy speed limit",
            "core_cutoff_kpc": "0.001 times minimum to 1000 times maximum training radius",
            "epsilon": f"strictly within (-{EPSILON_FIT_BOUND}, {EPSILON_FIT_BOUND}) numerical search bounds; theory permits |epsilon|<1",
            "continuous_base": list(CONTINUOUS_BASE_BOUNDS),
            "nfw": "same per-galaxy amplitude and scale bounds as density families",
        },
        "mass_integration": {
            "coordinate": "x=ln(r/r_c)",
            "quadrature": "composite cumulative Simpson integration with monotone PCHIP interpolation",
            "samples_per_log_period": 48,
            "maximum_log_grid_step": 0.02,
            "omitted_central_log_span": 12,
            "omitted_outer_log_span": 12,
            "tail_bounds": "central O(r^3) and outer O(r^-1) mass-integrand tails",
        },
        "models": results,
        "leave_one_galaxy_out_influence": influence,
        "galaxy_holdout": galaxy_holdout,
        "limitations": [
            "Synthetic fallback contains two deterministic NFW-generated benchmark galaxies and is not observational validation.",
            "The radial holdout split tests withheld points within the same galaxies, not generalization to an independent galaxy population.",
            "Four-point galaxies have no radial holdout and cannot be selected as held-out galaxies; they remain in training and full fits.",
            "The continuous-base interval is a local linearized Wald interval from the training-fit Jacobian, not a Bayesian credible interval.",
            "The independent per-galaxy full-sample parameter fits are exploratory and do not establish a shared physical field solution.",
            "The strict density-derived model uses no velocity clipping; held-out unphysical total-speed predictions are penalized in the common score.",
        ],
    }
    with csv_path.open("x", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with json_path.open("x", encoding="utf-8") as output:
        json.dump(summary, output, indent=2, allow_nan=False)
        output.write("\n")
    if galaxy_holdout is not None:
        influence_by_name = {
            entry["galaxy"]: entry
            for entry in galaxy_holdout["leave_one_galaxy_out"]["refitted_base_deltas"]
        }
        galaxy_rows = []
        for model, result in galaxy_holdout["scores"].items():
            heldout_by_name = {item["galaxy"]: item for item in result["by_galaxy"]}
            for name in sorted(influence_by_name):
                item = heldout_by_name.get(name)
                galaxy_rows.append({
                    "galaxy": name, "model": model,
                    "split": "heldout" if item is not None else "training",
                    "heldout_points": item["n_holdout"] if item else "",
                    "holdout_chi2": item["chi2"] if item else "",
                    "physical_predictions": item["physical_predictions"] if item else "",
                    "base_delta_on_refit": influence_by_name[name]["base_delta"],
                })
        with galaxy_csv_path.open("x", encoding="utf-8", newline="") as output:
            writer = csv.DictWriter(output, fieldnames=list(galaxy_rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(galaxy_rows)
    print(json.dumps({
        "source": source, "galaxies": len(curves),
        "points": summary["points"], "csv": str(csv_path), "summary": str(json_path),
        "models": {
            model: {
                "full_chi2": results[model]["full_sample"]["chi2"],
                "holdout_chi2": results[model]["radial_holdout"]["chi2"],
                "holdout_n": results[model]["radial_holdout"]["n_points"],
                "base": results[model]["full_sample"]["base"],
            }
            for model in MODEL_NAMES
        },
        "held_out_falsification": results["held_out_falsification"],
    }, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
