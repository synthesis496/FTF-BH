# FTF-BH: Fibonacci-Time Black Hole Proposal

This repository contains a speculative proposal that describes black-hole horizons and interiors using Fibonacci-spaced time, a reflection operator, and a “folded” time coordinate. The proposal is not an established physical theory. The equations in the original description do not yet define a complete model from which black-hole observables can be calculated.

## What the equations do and do not establish

The expressions below are useful as hypotheses, but need definitions and derivations before they can support physical conclusions:

- The horizon formula `T_Fib_fold(t) = T_Fib({phi * t})` does not define `T_Fib`, its units, or how the fractional-part map relates to a spacetime metric. In general relativity, an event horizon is a causal boundary, not a material wall; the experience of crossing it is not the same as the distant-observer description.
- The evolution equation `i dPsi/dt = T_Fib M Psi` is underspecified: the state space, operator `T_Fib`, operator ordering, and units are not given. In particular, a time grid alone does not establish phase synchronization or energy conservation.
- If `M^2 = I` and `M Psi = -Psi`, then `(I + M)Psi = 0`. This cancellation holds for that specific `-1` eigenstate; it does not hold for a general state. Consequently, the proposed Fibonacci sum is not shown to vanish for general states.
- The identity `F_{-n} = (-1)^(n+1) F_n` is valid for Fibonacci numbers extended to negative integer indices. It does not by itself make a sum over positive indices cancel.
- A conservation equation of the form `dX/dt = 0` says that `X` is constant, not that it is zero. It does not prove that curvature or density remains finite, resolve a singularity, or settle the black-hole information problem.

These are mathematical consistency checks, not a substitute for a derivation from general relativity or quantum field theory. The proposal's claims about eliminating singularities, conserving information, and describing black-hole interiors remain unverified.

## Toy simulation

`simulation.py` is a small, reproducible numerical illustration of a limited operator model. It is intentionally **not** a black-hole simulation and does not test the proposal against observations.

To make the ambiguous expressions executable, the script chooses:

1. A two-component state `Psi = (psi_plus, psi_minus)` in the eigenbasis of `M = diag(1, -1)`, so `M^2 = I`.
2. The explicitly selected evolution equation `i dPsi/dt = M Psi`. Each state is advanced exactly over a time interval `dt = F_n * dt_unit`; this unitary evolution conserves the state norm.
3. A folded-time proxy `{phi * t}`, where `{x}` means the fractional part of `x`.
4. The symmetric projection `(I + M)Psi = (2 * psi_plus, 0)`. The program reports its magnitude and the partial sum of its Fibonacci-weighted values.

This setup demonstrates the algebraic limitation above: the projection and weighted sum vanish for the `-1` eigenstate, but need not vanish for a general state. The Fibonacci intervals and folded-time coordinate are modeling choices for illustration; neither is derived here as a physical law.

### Run

Requires Python 3.7+ and uses only the standard library.

```sh
python3 simulation.py
python3 simulation.py --steps 20 --dt-unit 0.1 --csv results.csv
python3 -m unittest -v
```

By default, the script writes a CSV table to standard output. Columns include the Fibonacci interval, elapsed toy time, folded-time proxy, state norm, symmetric-component magnitude, and magnitude of the weighted partial sum. `--csv PATH` writes the table to a file.
