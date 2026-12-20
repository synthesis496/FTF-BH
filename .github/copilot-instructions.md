# Copilot Instructions

Apply these standards to all changes in this repository.

## Scientific rigor

- Do not claim that this work confirms a replacement for dark matter, resolves a black-hole interior, or provides calibrated gravitational-wave detections.
- Describe results in these areas as exploratory hypotheses, model-dependent interpretations, or phenomenological benchmarks. State assumptions and limitations, and distinguish simulations or comparisons from observational evidence.

## Dependency isolation

- `simulation.py` and `test_simulation.py` must use only the Python standard library. Do not import or add dependencies on `numpy`, `scipy`, `gwpy`, or other third-party packages in either file.
- External scientific libraries may be used only within `analysis/`, `track_b_detectors/`, and `track_c_galaxies/`. Keep scientific-library imports and their usage inside those directories.

## Offline CI safety

- All unit tests and default script executions must work completely offline and must not require live GWOSC access.
- Keep tests deterministic and use local data or fixtures. Network access, including GWOSC queries, must be explicitly opt-in and must not run as part of the default test or script path.

## Notation consistency

- Preserve the defined notation consistently across `THEORY.md`, `README.md`, and code: `\\varphi`, `F_n`, `\\tau_0`, `\\tau_{\\text{Kerr}}`, `u_{\\text{exact}}`, and `k_u`.
- Do not silently rename, redefine, or substitute these symbols. When referring to the same quantities in prose, equations, documentation, tests, and code, retain their established meaning and notation.
