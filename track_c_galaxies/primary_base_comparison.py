#!/usr/bin/env python3
"""Compare primary spiral bases on fixed SPARC baryonic templates, without ripple."""

import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import scipy
from scipy.optimize import differential_evolution, least_squares
from scipy.stats import trim_mean, wilcoxon

if __package__:
    from .galaxy_rotation_test import PHI, sparc_baryon_squared
    from .sparc_loader import load_sparc_directory
else:
    from galaxy_rotation_test import PHI, sparc_baryon_squared
    from sparc_loader import load_sparc_directory


BASES = (("phi", PHI), ("sqrt2", np.sqrt(2.0)), ("two", 2.0))
TRIM_FRACTION = 0.1
BOUND_FRACTION = 1e-4
TIE_RTOL = 1e-8
SEEDS = (42, 44, 46, 48, 50, 52)


def spiral_squared(radius, amplitude, core, base):
    """Evaluate the primary spiral with a stable central limit."""
    theta = np.log1p(radius / core) / np.log(base)
    small = np.abs(theta) < 1e-3
    return amplitude**2 * np.where(
        small, theta**2 * (1 / 6 - theta**2 / 120 + theta**4 / 5040),
        1 - np.sinc(theta / np.pi),
    )


def fit_curve(curve, base):
    """Use the existing smooth-fit bounds and optimizer settings for each base."""
    r, observed, error = curve.radius, curve.observed, curve.error
    if len(r) <= 3:
        raise ValueError(f"{curve.name}: at least four points are required")
    baryon = sparc_baryon_squared(curve)
    speed = max(float(np.max(observed)), float(np.sqrt(np.max(np.abs(baryon)))), 1.0)
    bounds = [(np.log(speed * 1e-3), np.log(speed * 100)),
              (np.log(np.min(r) * 1e-3), np.log(np.max(r) * 1e3))]

    def residual(parameters):
        amplitude, core = np.exp(parameters)
        total = baryon + spiral_squared(r, amplitude, core, base)
        return np.where(total >= 0, (np.sqrt(np.maximum(total, 0)) - observed) / error,
                        (np.sqrt(-np.minimum(total, 0)) + observed + speed) / error)

    def objective(parameters):
        values = residual(parameters)
        return float(values @ values)

    candidates = []
    global_failures = 0
    local_failures = 0
    for seed in SEEDS:
        search = differential_evolution(objective, bounds, seed=seed, popsize=8,
                                        maxiter=300, tol=1e-7, polish=False)
        global_failures += not search.success
        local = least_squares(residual, search.x, bounds=np.asarray(bounds).T,
                              ftol=1e-11, xtol=1e-11, gtol=1e-11, max_nfev=5000)
        if not local.success:
            local_failures += 1
            continue
        amplitude, core = np.exp(local.x)
        total = baryon + spiral_squared(r, amplitude, core, base)
        if np.all(np.isfinite(total)) and np.all(total >= 0):
            candidates.append((objective(local.x), seed, search, local))
    if not candidates:
        raise RuntimeError(f"{curve.name}, base {base}: no physical locally converged fit")
    chi2, selected_seed, search, local = min(candidates, key=lambda result: result[0])
    amplitude, core = np.exp(local.x)
    at_bound = [
        name for name, value, (lower, upper) in zip(("amplitude", "core"), local.x, bounds)
        if min(value - lower, upper - value) <= BOUND_FRACTION * (upper - lower)
    ]
    return {
        "chi2": chi2, "amplitude_km_s": float(amplitude),
        "core_kpc": float(core), "global_converged": bool(search.success),
        "selected_seed": selected_seed, "global_failures": global_failures,
        "local_failures": local_failures, "parameters_at_bound": ";".join(at_bound),
    }


def summarize(rows):
    """Summarize paired galaxy chi-squared values and leave-one-out totals."""
    grouped = {label: {} for label, _ in BASES}
    for row in rows:
        label, name = row["base"], row["galaxy"]
        if label not in grouped or name in grouped[label]:
            raise ValueError(f"unknown or duplicate base/galaxy: {label}/{name}")
        grouped[label][name] = row
    names = sorted(grouped["phi"])
    if not names or any(set(group) != set(names) for group in grouped.values()):
        raise ValueError("all bases must have the same nonempty galaxy set")
    summaries = {}
    for label, _ in BASES:
        sample = list(grouped[label].values())
        values = np.asarray([row["chi2"] for row in sample], dtype=float)
        if not np.all(np.isfinite(values)):
            raise ValueError(f"{label}: chi-squared values must be finite")
        summaries[label] = {
            "total_chi2": float(np.sum(values)),
            "median_chi2": float(np.median(values)),
            "trimmed_mean_chi2_10_percent_each_tail": float(trim_mean(values, TRIM_FRACTION)),
            "selected_global_tolerance_failures": sum(not row["global_converged"] for row in sample),
            "fits_with_global_tolerance_failures": sum(row["global_failures"] > 0 for row in sample),
            "global_searches_failing_tolerance": sum(row["global_failures"] for row in sample),
            "fits_with_local_tolerance_failures": sum(row["local_failures"] > 0 for row in sample),
            "local_searches_failing_tolerance": sum(row["local_failures"] for row in sample),
            "fits_at_bound": sum(bool(row["parameters_at_bound"]) for row in sample),
        }
    pairs = {}
    for label in ("sqrt2", "two"):
        phi = np.array([grouped["phi"][name]["chi2"] for name in names])
        control = np.array([grouped[label][name]["chi2"] for name in names])
        delta = phi - control
        tied = np.abs(delta) <= TIE_RTOL * np.maximum(1, np.maximum(np.abs(phi), np.abs(control)))
        ranked_delta = np.where(tied, 0.0, delta)
        if np.all(tied):
            statistic, pvalue = 0.0, 1.0
        else:
            result = wilcoxon(ranked_delta, alternative="two-sided", zero_method="wilcox",
                              correction=False, method="auto")
            statistic, pvalue = float(result.statistic), float(result.pvalue)
        total_delta = float(np.sum(delta))
        loo = [{"galaxy": name, "phi_minus_control_chi2": float(value),
                "leave_one_out_delta": float(total_delta - value)}
               for name, value in zip(names, delta)]
        ranked = sorted(loo, key=lambda row: (-abs(row["phi_minus_control_chi2"]), row["galaxy"]))
        pairs[label] = {
            "phi_wins": int(np.count_nonzero(ranked_delta < 0)),
            "control_wins": int(np.count_nonzero(ranked_delta > 0)),
            "ties": int(np.count_nonzero(tied)),
            "wilcoxon_statistic": statistic, "wilcoxon_p_two_sided": pvalue,
            "phi_minus_control_total": total_delta,
            "leave_one_out_min": min(row["leave_one_out_delta"] for row in loo),
            "leave_one_out_max": max(row["leave_one_out_delta"] for row in loo),
            "top_influential": ranked[:10],
            "requested_galaxies": [row for row in loo
                                   if row["galaxy"] in ("UGC06787", "UGC09133")],
        }
    return {"by_base": summaries, "paired": pairs}


def data_fingerprint(directory):
    """Hash sorted filenames and contents so the input catalog is identifiable."""
    digest = hashlib.sha256()
    for path in sorted(Path(directory).glob("*.dat")):
        digest.update(path.name.encode("utf-8") + b"\0")
        digest.update(path.read_bytes())
    return digest.hexdigest()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, required=True)
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="new directory for per-galaxy CSV and summary JSON")
    args = parser.parse_args(argv)
    curves = load_sparc_directory(args.data_dir)
    if len(curves) != 175 or sum(len(curve.radius) for curve in curves) != 3391:
        parser.error("expected the complete 175-galaxy, 3,391-point SPARC catalog")
    if len({curve.name for curve in curves}) != len(curves):
        parser.error("catalog contains duplicate galaxy names")
    args.output_dir.mkdir(parents=True, exist_ok=False)
    rows = []
    for curve in curves:
        for label, base in BASES:
            result = fit_curve(curve, base)
            rows.append({"galaxy": curve.name, "base": label, "base_value": float(base),
                         "n_points": len(curve.radius), **result})
        print(f"Processed {curve.name}", flush=True)
    summary = summarize(rows)
    summary["catalog"] = {"galaxies": len(curves),
                          "points": sum(len(curve.radius) for curve in curves),
                          "sha256_filenames_and_contents": data_fingerprint(args.data_dir),
                          "numpy_version": np.__version__, "scipy_version": scipy.__version__}
    with (args.output_dir / "per_galaxy.csv").open("x", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    with (args.output_dir / "summary.json").open("x", encoding="utf-8") as out:
        json.dump(summary, out, indent=2, allow_nan=False)
        out.write("\n")
    print(json.dumps(summary, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
