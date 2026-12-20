# Exploratory Notes

This file collects prototype derivations and toy diagnostics that are not part of the core phenomenological theory or validation metrics in [THEORY.md](./THEORY.md). Equations and numerical results below are preserved as exploratory material; they should not be interpreted as established predictions.

## 1. Mirror Symmetry & Anti-Cascade Condition

To address horizon reflection without requiring states to trivially vanish, the mirror operator $M$ is defined with a symmetry baseline constant $C$:

$$M S(x) = C - S(-x)$$

* **Parameters:**
  * $S(x)$: Field or wave state profile across the horizon coordinate $x$.
  * $S(-x)$: Parity-inverted (reflected) state.
  * $C$: Baseline offset for the reflected state; its physical value and role must be specified by a model.

**Physical interpretation (hypothesis):** In a horizonless non-linear gravitational soliton, the interior field profile is regular at the center and transitions smoothly to an exterior scattering region; there is no event-horizon boundary imposing perfect absorption. The mirror operator can be treated as an effective relation between perturbations on opposite sides of this smooth core region, with $C$ encoding a background offset rather than requiring the field to vanish. In a particular soliton model, the combination of wave-dispersion (gradient) pressure, self-gravity, and non-linear self-interaction can support a finite core and resist singular collapse. The resulting spatially varying effective potential may act as a **soft** scattering barrier: incoming gravitational perturbations can be partly reflected and partly transmitted or absorbed, with a frequency- and model-dependent response. This reflection arises from propagation through the soliton profile, not an imposed hard wall. Soliton existence, stability, and nonzero reflection are model-dependent and are not consequences of the mirror operator alone; no Fibonacci-spaced echo sequence follows from this boundary/scattering picture.

**Binet parity-cancellation hypothesis:** Binet's negative-index identity
$F_{-n}=(-1)^{n+1}F_n$ gives negative-index Fibonacci terms opposite parity
at successive $n$. As a proposed phase-stabilization mechanism, temporal
parity inversion could pair positive and negative recurrence amplitudes,

$$
F_{-n}\,\Psi_{-n}=(-1)^{n+1}F_n\,\Psi_n .
$$

For a parity-symmetric soliton state, the finite partial sum of the mirrored
contributions is tested using

$$
\mathcal C_N=\sum_{n=1}^{N}F_n\tau_0\,(I+M)\Psi_n .
$$

The exploratory cancellation claim is
\[
\lim_{N\to\infty}\sum_{n=1}^{N}F_n\tau_0\,(I+M)\Psi_n=0
\]
when the states obey the parity relation and the series is
normalized/convergent. This would be a proposed mechanism
for suppressing accumulated high-frequency phase, not a consequence of
Binet's identity alone. The cancellation is model-dependent and must be
demonstrated from the dynamical equations; it does not establish a stable
soliton or Fibonacci echo spacing.

### Centered mirror condition and the limits of cancellation

The affine operator $M$ is not linear, so its action on perturbations must
be distinguished from its action on the full field. For constant $C$, let
$s(x)=S(x)-C/2$ and define the induced linear operator $m s(x)=-s(-x)$.
Then $M S-C/2=m s$ and

$$
(I+m)s(x)=s(x)-s(-x).
$$

Thus an even perturbation $s(x)=s(-x)$ gives pointwise cancellation; this is
a sufficient symmetry condition, not a consequence of Fibonacci indices.
Conversely, an integral of $(I+m)s$ over a symmetric interval vanishes
for any integrable $s$, even when $s$ is not even, so the integral alone
cannot establish pointwise cancellation. The earlier uncentered expression
$\int_{\mathbb R}[S+MS]\,dx$ generally diverges when $C\ne0$: symmetric
cutoffs give $2LC$ on $[-L,L]$ if $S$ is integrable there.

To turn the cancellation hypothesis above into a result, specify whether
$\Psi_n$ is a full field or a centered perturbation, its function space,
the dynamics preserving the proposed parity, and a convergent sequence of
partial sums. A vanishing mirror integral is not itself a flux-conservation
law; a physical flux must be derived from the chosen dynamics and boundary
conditions.

The optional `simulation.py --mode operator --boundary periodic` diagnostic
implements a **centered toy model**, not a soliton or a negative-index
evolution. On a 64-point circle let $\theta_j=2\pi j/64$ and evolve

$$
s_n(\theta_j)=a_+e^{-it_n}\cos\theta_j+a_-e^{it_n}\sin\theta_j,
\qquad t_n=\tau_0\sum_{m=1}^n F_m,\qquad
(ms_n)(\theta_j)=-s_n(-\theta_j).
$$

The mirror wraps indices modulo 64. Here `dt_unit` is the operator's
$\tau_0$; the separate `--tau-0` flag retains its waveform meaning.
The code computes $\mathcal C_N=\sum F_n\tau_0(I+m)s_n$ at every
point, and reports its spatial RMS, the RMS of the latest weighted
increment, the ratio of the partial-sum RMS to the sum of increment RMS
values, and the RMS wrapped phase difference between reflected field values
(excluding values below $10^{-14}$; zero if none remain). The ratio is a
cancellation diagnostic, not proof of convergence. For the default mixture
the tenth-step increment RMS is 5.5 and the partial-sum RMS is about 7.748:
there is no demonstrated cancellation or convergence. A purely even state
cancels pointwise by construction. The circle identifies spatial endpoints
and does not impose temporal periodicity. Without `--binet-pairing`, this
calculation has no
negative-index terms; the optional flag adds the proposed pairing to the
toy model. The pairing remains a hypothesis rather than a consequence of
the unpaired test. The flag imposes
$\Psi_{-n}=\Psi_n$ on this toy field, where here
$\Psi_n=(I+m)s_n$, and adds each negative-index term to its
positive-index partner:

$$
F_n\tau_0\Psi_n+F_{-n}\tau_0\Psi_{-n}
=\left[1+(-1)^{n+1}\right]F_n\tau_0\Psi_n.
$$

Thus even-index pairs cancel exactly by construction and odd-index pairs
double. The CSV reports paired and unpaired partial-sum norms divided by
their respective cumulative increment norms. A smaller ratio is only a
finite-sequence cancellation diagnostic: it is not evidence that the sum
converges, nor a dynamical derivation of $\Psi_{-n}$ or its phase relation.
For the default ten-step mixture, the paired RMS is about 8.545 and its
ratio is 0.777, versus the unpaired RMS 7.748 and ratio 0.542. In this
example pairing does not improve the normalized partial-sum diagnostic.

---

## 2. Emergence toy diagnostics

`simulation.py --mode emergence` tests a prescribed two-mode surrogate,
not a derived physical model. For a periodic
complex field $S(x)=z_1e^{2\pi ix}+z_2e^{-2\pi ix}$ it forms

$$
(M_{\rm fold}S)(x)=S(\{\varphi x\}),\quad
(MS)(x)=C-S(-x),\quad
E(x)=(I+M)S(\{\varphi x\})=S(u)+C-S(-u),
\quad u=\{\varphi x\}.
$$

The implementation takes $C=0$ and samples the fixed probe $x=1/4$.
It uses the proposed exponential map $T(z)=e^{(a+i\beta)z}$ with
$\beta=2\pi/\varphi$, $a\leq0$, only at the **real nonnegative**
step $z=s=\Delta t/\tau_0$. Its modulus $d=e^{as}$ supplies radial
relaxation while its phase rotates the first mode. A nonlinear completion
with $z_j=r_je^{i\theta_j}$ is

$$
r_j' = 1+(r_j-1)e^{as},\qquad
\theta_1'=\theta_1+\beta s,\qquad
\theta_2'=\theta_2+(\beta/\varphi)s.
$$

For $a<0$ the two radii approach one; $a=0$ is neutrally stable.
This imposed radial relaxation does not demonstrate a physical mechanism
for filtering non-resonant modes. Nor is the complex map generally bounded
under iteration: $|T(z)|=e^{a\Re z-\beta\Im z}$, so $a\leq0$ alone
does not guarantee an attractor for complex $z$.

The explicitly imposed substitution $A\to AB$, $B\to A$, starting from
$A$, sets intervals $\Delta t_A=\tau_0$, $\Delta t_B=\varphi\tau_0$.
The original uncoupled case has relative phase drift
$\Delta\theta=\beta(1-1/\varphi)t/\tau_0$ and continuous beat period
$\varphi^3\tau_0\approx4.236\tau_0$. Radial relaxation equalizes the
amplitudes but does not lock their phases; the fixed folded probe merely
rescales their interference. With the original event-only detector, 37
of 144 events are candidates and **0/37** match the 11 distinct in-window
$F_n\tau_0$ targets to within $0.25\tau_0$. In fact, the only event in
that tolerance of any target is the first event at $\tau_0$, which cannot
be a strict local maximum because the event-only rule excludes endpoints.
The next closest eligible event is $0.2918\tau_0$ from a target. Thus
this sampling geometry alone makes a match impossible for *any* dynamics
using those events and that detector; the result does not diagnose
suppressed coherent interference or prove that phase drift caused failure.

The optional nonlinear test uses a dimensionless two-site Kerr-type dimer
with $s=t/\tau_0$:

$$
\frac{dz_j}{ds}=
a\left(1-\frac1{|z_j|}\right)z_j+
i\left[(\omega_j+g|z_j|^2)z_j+J_{A/B}z_{3-j}\right],
\quad(\omega_1,\omega_2)=(\beta,\beta/\varphi),
$$
$$
J_{A/B}=\frac g4\sin^2(2\pi\{\varphi x_{A/B}\}),\quad
(x_A,x_B)=(1/4,1/2),\quad g\ge0.
$$

The cubic term can shift frequencies with amplitude, while the
fold-modulated linear exchange transfers amplitude between modes. The
model is motivated by nonlinear dimers, but neither self-trapping nor
locking is assumed or established. The radial term is singular at zero
amplitude; the calculation stops if it encounters that point. With $g=0$
it recovers the original uncoupled evolution. A split-step method exactly
integrates the radial, onsite and exchange substeps; a maximum dimensionless
step of 0.02 samples both uncoupled and coupled runs. In addition to the
original event-only detector, the same normalized threshold 0.8 and strict
adjacent-sample maximum rule are applied to dense samples for **all** runs.
These are peak candidates, not solved outgoing-wave flux. Only after peak
selection are they compared to the nearest distinct in-window target;
$F_1=F_2=1$ counts once.

The fixed sweep uses $g=(0,0.25,0.5,1,2)$ and initial relative offsets
$(0,\pi/2,\pi,3\pi/2)$, with no random seeds or target-dependent tuning.
Event-only matches remain zero throughout. Dense-sampled matched/total
candidate counts, in that phase order, are:

| $g$ | $0$ | $\pi/2$ | $\pi$ | $3\pi/2$ |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 5/42 | 1/42 | 1/42 | 1/42 |
| 0.25 | 0/41 | 3/42 | 3/42 | 0/41 |
| 0.5 | 0/40 | 0/41 | 0/41 | 0/40 |
| 1 | 2/45 | 4/54 | 0/48 | 1/45 |
| 2 | 1/61 | 2/105 | 1/92 | 1/93 |

The same selected peaks are also scored **after detection** with the
piecewise $u_{\text{exact}}$ ruler of Section 2. A peak matches if
$|u_{\text{exact}}-\operatorname{round}(u_{\text{exact}})|\le0.25$.
Peaks before $\tau_0$ are outside the ruler's domain and excluded from
the warped denominator; no extrapolation below the first knot is used.
The ruler extends to the next knot beyond the observation window if
necessary, unlike the linear metric, which searches in-window targets
only. The CSV also records the signed coordinate residual, successive
peak spacing $\Delta u_{\text{exact}}$, the residual from unit spacing,
and whether both adjacent peaks match successive integers. The latter
requires both individual tolerances and an integer advance of one; it
does not itself require $|\Delta u_{\text{exact}}-1|\le0.25$, which is
reported separately.

The dense-sampled warped matches / scored peaks are listed below, with
the number of adjacent matched pairs advancing exactly one integer in
parentheses, in the same phase order:

| $g$ | $0$ | $\pi/2$ | $\pi$ | $3\pi/2$ |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 22/42 (1) | 23/42 (0) | 22/42 (1) | 23/42 (0) |
| 0.25 | 21/41 (0) | 22/42 (0) | 24/42 (1) | 20/41 (0) |
| 0.5 | 22/40 (2) | 21/41 (1) | 21/41 (1) | 19/40 (0) |
| 1 | 25/45 (3) | 29/54 (1) | 23/48 (0) | 24/45 (0) |
| 2 | 31/61 (1) | 56/105 (1) | 49/92 (1) | 48/92 (1) |

The final entry excludes one peak before $\tau_0$. For the uncoupled
zero-offset control, 22/42 peaks match in $u_{\text{exact}}$ but cover
only seven distinct integer knots, and only 1/41 adjacent pairs both
match successive integers. This contrasts with 5/42 linear-time matches.
The broader physical window at later times and multiple peaks near the
same knot make an increased match count expected from the changed ruler,
not evidence of an emergent sequence. A uniform coordinate-phase
reference would put half its points within 0.25 of an integer, but is not
a calibrated null for these nonuniformly warped, correlated peaks.

For the baseline phase, the five dense matches occur near $21,34,55,89,144$
but are accompanied by 37 unmatched peaks. The imposed beat period
$\varphi^3\tau_0$ is itself related to the Fibonacci recurrence, so these
coincidences are not independent validation or proof of a Fibonacci-only
sequence. At $g=0.25$ and $0.5$ all peak and match counts above are unchanged
when the maximum step is halved to 0.01; several $g=1$ and $g=2$ runs
change counts at that resolution. For example, at zero offset the warped
counts change from 25/45 to 26/44 at $g=1$, and from 31/61 to 37/66 at
$g=2$. The checked-in results are the step-0.02 values, not converged
strong-coupling estimates. No Lyapunov test establishes chaos. Neither the
prescribed substitution, frequency ratio and threshold nor the dimer
is derived from physical dynamics; the Fibonacci word has combinatorial
Fibonacci structure by construction. Controls, convergence and an
independently derived physical escape process remain necessary.

