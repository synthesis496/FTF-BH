"""Read local SPARC rotation-curve files without network access."""

from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class RotationCurve:
    name: str
    radius: np.ndarray
    observed: np.ndarray
    error: np.ndarray
    gas: np.ndarray
    disk: np.ndarray
    bulge: np.ndarray


def load_sparc_file(path):
    """Read the first six columns of one SPARC Rotmod-style .dat file."""
    path = Path(path)
    rows = []
    for line_number, line in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = line.partition("#")[0].strip()
        if not line:
            continue
        columns = line.split()
        if columns[0].lower() == "rad":
            continue
        if len(columns) < 6:
            raise ValueError(f"{path}:{line_number}: expected at least six columns")
        try:
            rows.append([float(value) for value in columns[:6]])
        except ValueError as exc:
            raise ValueError(f"{path}:{line_number}: invalid numeric data") from exc
    if not rows:
        raise ValueError(f"{path}: no rotation-curve data")
    values = np.asarray(rows)
    if (not np.all(np.isfinite(values)) or np.any(values[:, 0] <= 0)
            or np.any(values[:, 1] < 0) or np.any(values[:, 2] <= 0)):
        raise ValueError(f"{path}: radii and errors must be positive, velocities finite")
    name = path.stem
    if name.lower().endswith("_rotmod"):
        name = name[:-7]
    return RotationCurve(name, *values.T)


def load_sparc_directory(directory):
    """Return all local curves in deterministic filename order, or an empty list."""
    directory = Path(directory)
    if not directory.exists():
        return []
    if not directory.is_dir():
        raise ValueError(f"{directory} is not a directory")
    return [load_sparc_file(path) for path in sorted(directory.glob("*.dat"))]
