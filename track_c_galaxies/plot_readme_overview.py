"""Plot the checked-in SPARC comparisons for the README."""

import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as source:
        return list(csv.DictReader(source))


def paired_model(rows, model):
    selected = [row for row in rows if row["model"] == model]
    overall = [row for row in selected if row["galaxy"] == "ALL"]
    galaxies = [row for row in selected if row["galaxy"] != "ALL"]
    individual = {row["galaxy"]: row for row in galaxies}
    if len(overall) != 1 or len(galaxies) != len(individual) or not galaxies:
        raise ValueError(f"{model}: missing aggregate or duplicate galaxy")
    if {row["source"] for row in selected} != {"sparc"}:
        raise ValueError(f"{model}: expected SPARC data")
    return overall[0], individual


def overview_data(results_dir):
    default = read_rows(results_dir / "track_c_galaxy_summary.csv")
    ripple = read_rows(results_dir / "track_c_galaxy_summary_ripple.csv")
    models = [
        ("NFW", *paired_model(default, "nfw")),
        ("Uncut FVS", *paired_model(default, "fvs_uncut")),
        ("Spiral FVS", *paired_model(default, "fvs_spiral")),
        ("Spiral + ripple", *paired_model(ripple, "fvs_spiral_ripple")),
    ]
    nfw = models[0][2]
    n_points = int(models[0][1]["n_points"])
    model_data = []
    for label, overall, galaxies in models:
        if galaxies.keys() != nfw.keys() or int(overall["n_points"]) != n_points:
            raise ValueError(f"{label}: different galaxy sample or point count")
        chi2 = float(overall["chi2"])
        if not np.isfinite(chi2) or not np.isclose(
                sum(float(row["chi2"]) for row in galaxies.values()), chi2):
            raise ValueError(f"{label}: invalid aggregate chi-squared")
        wins = sum(float(row["chi2"]) < float(nfw[name]["chi2"])
                   for name, row in galaxies.items())
        fitted = int(overall["n_fitted"])
        if fitted % len(galaxies):
            raise ValueError(f"{label}: unexpected parameter count")
        model_data.append((label, chi2, fitted // len(galaxies), wins))

    controls = read_rows(results_dir / "track_c_ripple_controls.csv")
    control_data = []
    for key, label in (("smooth", "No ripple"), ("phi", r"$\varphi$"),
                       ("sqrt2", r"$\sqrt{2}$"), ("two", "2")):
        group = [row for row in controls if row["control"] == key]
        galaxies = {row["galaxy"] for row in group}
        if galaxies != nfw.keys() or len(group) != len(galaxies):
            raise ValueError(f"{key}: different galaxy sample or duplicate row")
        if sum(int(row["n_points"]) for row in group) != n_points:
            raise ValueError(f"{key}: different point count")
        score = sum(float(row["score"]) for row in group)
        if not np.isfinite(score):
            raise ValueError(f"{key}: invalid score")
        control_data.append((label, score))
    return len(nfw), n_points, model_data, control_data


def main():
    count, points, models, controls = overview_data(ROOT / "results")
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 11,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(13.6, 6), facecolor="#f5f8fc")
    fig.subplots_adjust(left=0.16, right=0.96, top=0.72, bottom=0.23, wspace=0.58)
    fig.text(0.06, 0.93, "SPARC  /  EXPLORATORY COMPARISONS", fontsize=12,
             color="#167d97", weight="bold")
    fig.text(0.06, 0.86, f"{count} galaxies  |  {points:,} velocity measurements",
             fontsize=21, color="#152e4a", weight="bold")
    fig.text(0.06, 0.79, "A snapshot of checked-in results, not independent validation",
             fontsize=11, color="#52677a")

    ax = axes[0]
    ax.set_facecolor("#f5f8fc")
    positions = np.arange(len(models))
    values = [item[1] for item in models]
    ax.barh(positions, values, height=0.62,
            color=["#8392a5", "#19778e", "#6eaabc", "#334c75"])
    ax.set_yticks(positions, [f"{label}\n{parameters} params/galaxy"
                              for label, _, parameters, _ in models])
    ax.invert_yaxis()
    ax.set_xlim(0, max(values) * 1.30)
    ax.set_xlabel(r"Total $\chi^2$  |  lower is better", color="#3b536b")
    ax.set_title("Rotation-curve fits", loc="left", weight="bold", color="#152e4a", pad=12)
    for y, (_, value, _, wins) in enumerate(models):
        ax.text(value + max(values) * 0.025, y, f"{value:,.0f}" +
                (f"\n{wins}/{count} vs NFW" if y else ""),
                va="center", fontsize=9, color="#21384e")

    ax = axes[1]
    ax.set_facecolor("#f5f8fc")
    positions = np.arange(len(controls))
    values = [item[1] for item in controls]
    ax.barh(positions, values, height=0.62,
            color=["#abb6c3", "#19778e", "#6eaabc", "#334c75"])
    ax.set_yticks(positions, [label for label, _ in controls])
    ax.invert_yaxis()
    ax.set_xlim(0, max(values) * 1.25)
    ax.set_xlabel("Constrained score  |  lower is better", color="#3b536b")
    ax.set_title("Ripple-period controls", loc="left", weight="bold", color="#152e4a", pad=12)
    for y, (_, value) in enumerate(controls):
        ax.text(value + max(values) * 0.025, y, f"{value:,.0f}",
                va="center", fontsize=10, color="#21384e")

    for ax in axes:
        ax.grid(axis="x", color="#dbe4ed", linewidth=0.8)
        ax.set_axisbelow(True)
        ax.spines["left"].set_visible(False)
        ax.spines["bottom"].set_color("#bccbd8")
        ax.tick_params(axis="both", length=0, colors="#3b536b", pad=8)
    fig.text(0.06, 0.115,
             "Two separate analyses: fixed baryons (left) vs profiled nuisance constraints (right).",
             fontsize=10, color="#384f65")
    fig.text(0.06, 0.07,
             "Ripple fits add parameters; scores are not comparable across panels. "
             "Control bases retain phi in the underlying spiral.",
             fontsize=9.5, color="#52677a")
    fig.savefig(ROOT / "track_c_galaxies" / "sparc_results_overview.png",
                dpi=160, facecolor=fig.get_facecolor())
    plt.close(fig)


if __name__ == "__main__":
    main()
