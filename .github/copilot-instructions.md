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

- Preserve the defined notation consistently across `THEORY.md`, `README.md`, and code: `\varphi`, `F_n`, `\tau_0`, `\tau_{\text{Kerr}}`, `u_{\text{exact}}`, and `k_u`.
- Do not silently rename, redefine, or substitute these symbols. When referring to the same quantities in prose, equations, documentation, tests, and code, retain their established meaning and notation.

## Cross-section reuse

- Before adding coordinates, rulers, or metrics in code, check the relevant definitions in Sections 1–6 of `THEORY.md` and reuse them where applicable (including `u_{\text{exact}}(t)` and `\tau_{\text{Kerr}}`) rather than introducing a competing approximation such as a linear-time surrogate.

## Full-document limitation sync

- Whenever a change resolves a limitation or adds a diagnostic, audit every section of `THEORY.md` and `README.md` for stale implementation claims. Replace resolved "not implemented" statements with behavior and numerical results verified against the relevant `results/*.csv` files.
- Preserve valid unresolved limitations and scientific disclaimers; do not imply that implementing a diagnostic validates its physical interpretation, calibration, or empirical significance.
