"""Exploratory SPARC ripple-period controls with constrained nuisance parameters."""

import argparse
import csv
import re
import warnings
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution, least_squares

if __package__:
    from .galaxy_rotation_test import PHI, RIPPLE_BOUND, halo_velocity_squared, signed_square
    from .sparc_loader import load_sparc_directory
else:
    from galaxy_rotation_test import PHI, RIPPLE_BOUND, halo_velocity_squared, signed_square
    from sparc_loader import load_sparc_directory


CONTROLS = (("smooth", None), ("phi", PHI), ("sqrt2", np.sqrt(2)), ("two", 2.0))
# Illustrative Gaussian constraints, not measured per-galaxy uncertainties.
DISK_PRIOR = (0.5, 0.1)
BULGE_PRIOR = (0.7, 0.14)


def load_metadata(path):
    """Read the SPARC 2016 table's name, distance, inclination, and errors."""
    metadata = {}
    with Path(path).open(encoding="utf-8") as source:
        for line in source:
            parts = line.split()
            if len(parts) < 7 or not re.fullmatch(r"[A-Za-z][A-Za-z0-9-]*", parts[0]):
                continue
            try:
                kind = int(parts[1])
                distance, distance_error = float(parts[2]), float(parts[3])
                inclination, inclination_error = float(parts[5]), float(parts[6])
            except ValueError:
                continue
            if not 0 <= kind <= 11:
                continue
            values = np.array([distance, distance_error, inclination, inclination_error])
            if (not np.all(np.isfinite(values)) or min(values) <= 0
                    or inclination > 90):
                raise ValueError(f"{parts[0]}: invalid distance or inclination metadata")
            if parts[0] in metadata:
                raise ValueError(f"{parts[0]}: duplicate metadata")
            metadata[parts[0]] = tuple(values)
    if not metadata:
        raise ValueError(f"{path}: no SPARC metadata rows found")
    return metadata


def validate_distances(curves, metadata, data_dir):
    """Reject missing metadata or inconsistent nominal catalog distances."""
    for curve in curves:
        if curve.name not in metadata:
            raise ValueError(f"{curve.name}: missing SPARC metadata")
        path = Path(data_dir) / f"{curve.name}_rotmod.dat"
        match = re.search(r"Distance\s*=\s*([0-9.]+)", path.read_text(encoding="utf-8"),
                          re.IGNORECASE)
        if match is None or abs(float(match.group(1)) - metadata[curve.name][0]) > 0.015:
            raise ValueError(f"{curve.name}: missing or inconsistent nominal distance")


def objective_residual(parameters, curve, meta, ripple_base):
    """Velocity residuals plus Gaussian nuisance constraints, all in sigma units."""
    excess, core = np.exp(parameters[:2])
    distance, inclination, disk, bulge = parameters[2:6]
    ripple = parameters[6] if ripple_base is not None else 0.0
    nominal_distance, distance_error, nominal_inclination, inclination_error = meta
    ratio = distance / nominal_distance
    baryon = ratio * (signed_square(curve.gas) + disk * signed_square(curve.disk)
                      + bulge * signed_square(curve.bulge))
    unit_halo = halo_velocity_squared(curve.radius * ratio, "fvs_spiral", [1.0, core],
                                      ripple, PHI if ripple_base is None else ripple_base)
    if np.any(unit_halo <= 0):
        raise ValueError(f"{curve.name}: nonpositive unit halo profile")
    # The amplitude floor enforces physical total v² without clipping the curve.
    floor = float(np.max(np.maximum(-baryon, 0) / unit_halo))
    amplitude = np.sqrt(floor * (1 + 1e-10) + excess**2)
    total = baryon + amplitude**2 * unit_halo
    projection = np.sin(np.deg2rad(inclination)) / np.sin(np.deg2rad(nominal_inclination))
    speed_limit = max(float(np.max(curve.observed)), 1.0)
    velocity = np.where(
        total >= 0, (projection * np.sqrt(np.maximum(total, 0)) - curve.observed) / curve.error,
        (projection * np.sqrt(-np.minimum(total, 0)) + curve.observed + speed_limit) / curve.error,
    )
    constraints = [(distance - nominal_distance) / distance_error,
                   (inclination - nominal_inclination) / inclination_error,
                   (disk - DISK_PRIOR[0]) / DISK_PRIOR[1],
                   (bulge - BULGE_PRIOR[0]) / BULGE_PRIOR[1]]
    return np.concatenate((velocity, constraints)), total, amplitude


def fit_control(curve, meta, ripple_base, smooth_fit=None, maxiter=240, popsize=8):
    """Fit one control using identical bounded searches and local refinement."""
    if len(curve.radius) <= 3:
        raise ValueError(f"{curve.name}: at least four points are required")
    d0, de, i0, ie = meta
    speed = max(float(np.max(curve.observed)),
                float(np.max(np.abs(curve.gas))), float(np.max(np.abs(curve.disk))),
                float(np.max(np.abs(curve.bulge))), 1.0)
    bounds = [(np.log(speed * 1e-3), np.log(speed * 100)),
              (np.log(np.min(curve.radius) * 1e-3), np.log(np.max(curve.radius) * 3e3)),
              (max(d0 - 5 * de, d0 * 0.05), d0 + 5 * de),
              (max(0.1, i0 - 5 * ie), min(90.0, i0 + 5 * ie)),
              (0.01, 1.0), (0.01, 1.4)]
    if ripple_base is not None:
        bounds.append((-RIPPLE_BOUND, RIPPLE_BOUND))

    def residual(parameters):
        return objective_residual(parameters, curve, meta, ripple_base)[0]

    def objective(parameters):
        values = residual(parameters)
        return float(values @ values)

    searches = [differential_evolution(objective, bounds, seed=seed, maxiter=maxiter,
                                       popsize=popsize, tol=1e-7, polish=False)
                for seed in (42, 44)]
    starts = [search.x for search in searches]
    if smooth_fit is not None and ripple_base is not None:
        starts.append(np.append(smooth_fit["parameters"], 0.0))
    candidates = []
    if smooth_fit is not None and ripple_base is not None:
        nested = starts[-1]
        residuals, total, _ = objective_residual(nested, curve, meta, ripple_base)
        if np.all(total >= 0):
            candidates.append((float(residuals @ residuals), nested, residuals))
    for start in starts:
        result = least_squares(residual, start, bounds=np.asarray(bounds).T,
                               ftol=1e-10, xtol=1e-10, gtol=1e-10, max_nfev=3000)
        if result.success:
            residuals, total, _ = objective_residual(result.x, curve, meta, ripple_base)
            if np.all(total >= 0):
                candidates.append((float(residuals @ residuals), result.x, residuals))
    if not candidates:
        raise RuntimeError(f"{curve.name}: no physical locally converged fit")
    score, parameters, residuals = min(candidates, key=lambda item: item[0])
    names = ("log_excess_amplitude", "log_core", "distance", "inclination", "disk", "bulge",
             "ripple")
    at_bound = [name for name, value, (lower, upper) in zip(names, parameters, bounds)
                if min(value - lower, upper - value) <= 1e-4 * (upper - lower)]
    return {"parameters": parameters, "score": score,
            "chi2_velocity": float(residuals[:-4] @ residuals[:-4]),
            "prior_penalty": float(residuals[-4:] @ residuals[-4:]),
            "global_converged": any(search.success for search in searches),
            "at_bound": ";".join(at_bound)}


def run(curves, metadata, maxiter=240, popsize=8):
    rows = []
    for curve in curves:
        smooth = None
        for label, base in CONTROLS:
            result = fit_control(curve, metadata[curve.name], base, smooth, maxiter, popsize)
            if label == "smooth":
                smooth = result
            p = result["parameters"]
            _, _, amplitude = objective_residual(p, curve, metadata[curve.name], base)
            rows.append({"galaxy": curve.name, "control": label,
                         "ripple_base": "" if base is None else base,
                         "n_points": len(curve.radius),
                         "velocity_chi2": result["chi2_velocity"],
                         "prior_penalty": result["prior_penalty"], "score": result["score"],
                         "amplitude_km_s": amplitude, "core_kpc": np.exp(p[1]),
                         "distance_mpc": p[2], "inclination_deg": p[3],
                         "disk_mass_to_light": p[4], "bulge_mass_to_light": p[5],
                         "ripple": "" if base is None else p[6],
                         "global_converged": result["global_converged"],
                         "parameters_at_bound": result["at_bound"]})
        print(f"Processed {curve.name}", flush=True)
    return rows


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--metadata", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args(argv)
    curves = load_sparc_directory(args.data_dir)
    if not curves:
        parser.error("data directory must contain SPARC .dat files")
    metadata = load_metadata(args.metadata)
    validate_distances(curves, metadata, args.data_dir)
    rows = run(curves, metadata)
    if not all(row["global_converged"] for row in rows):
        warnings.warn("Some global searches hit their iteration budget; see output",
                      RuntimeWarning)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {args.output} ({len(curves)} SPARC galaxies)")


if __name__ == "__main__":
    main()
