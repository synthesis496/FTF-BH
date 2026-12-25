# FTF-BH: Toward a Unified Scale-Covariant Fibonacci-Time Theory

This document outlines the core mathematical framework selected and refined for the **Fibonacci-Time Black Hole (FTF-BH)** proposal. These equations are structured to bridge theoretical postulates with observable astrophysical signals (such as Gravitational Wave Echoes and Quasi-Periodic Oscillations).

> **Note:** This formulation is a work in progress. It isolates the spacetime and spectral dynamics from the broader algebraic notes to establish testable physical definitions.

Prototype derivations and toy diagnostics, including mirror/operator experiments and emergence sweeps, are collected in [EXPLORATORY_NOTES.md](./EXPLORATORY_NOTES.md).

---

## 1. Fundamental Constants & Units

Unless stated otherwise, equations use natural units ($\hbar = c = G = 1$) or are scaled to a characteristic black-hole timescale $\tau_0$:

* **Golden Ratio ($\varphi$):**
  $$\varphi = \frac{1 + \sqrt{5}}{2} \approx 1.6180339887$$
* **Fibonacci Sequence ($F_n$):**
  $$F_n = \frac{\varphi^n - (1 - \varphi)^n}{\sqrt{5}}, \quad n = 1, 2, 3, \dots$$
  Thus $F_n = 1, 1, 2, 3, 5, 8, 13, \dots$.
* **Characteristic Timescale ($\tau_0$):** The fundamental time interval proportional to the black hole mass $M_{\text{BH}}$ (e.g., $\tau_0 \propto \frac{G M_{\text{BH}}}{c^3}$ in SI units).
* **Kerr Characteristic Timescale ($\tau_{\text{Kerr}}$):** For a remnant of mass $M$ and dimensionless spin $\chi=cJ/(GM^2)$,
  $$\tau_{\text{Kerr}}(M, \chi) = \frac{GM}{c^3} \left( 1 + \sqrt{1 - \chi^2} \right).$$
  The choice $\tau_0 = GM/c^3$ models a non-rotating Schwarzschild black hole ($\chi = 0$; here $\tau_{\text{Kerr}}=2GM/c^3$, so the two conventions differ by a fixed factor of 2). Astrophysical merger remnants have $\chi \in [0, 1)$, which shifts the horizon scale ($r_+ = \frac{GM}{c^2}(1+\sqrt{1-\chi^2})$) and the frame-dragging period. The multi-event analysis uses $\tau_{\text{Kerr}}$ with published remnant masses and spins, without tuning; $\tau_0$ in later sections may be replaced by $\tau_{\text{Kerr}}$.

### Core postulate: Fibonacci time as a scale-covariant ruler

The single core postulate is that recurrence or arrival times are organized
by

$$t_n = F_n \tau_0,$$

for $n\geq1$, rather than by a uniformly spaced sequence $t_n=n\tau_0$, with
discrete scale covariance in the following asymptotic sense. For clarity,
write $t_n(\tau)=F_n\tau$. Let
$\beta=1-\varphi=-\varphi^{-1}$ and take an integer $k$ with $n+k\geq1$.
Binet's formula gives the exact identity

$$
F_{n+k}-\varphi^kF_n
=\frac{\beta^n(\varphi^k-\beta^k)}{\sqrt5},
\qquad
t_n(\varphi^k\tau_0)
=t_{n+k}(\tau_0)
-\frac{\tau_0\beta^n(\varphi^k-\beta^k)}{\sqrt5}.
$$

Consequently, for $\tau_0>0$,

$$
\left|t_n(\varphi^k\tau_0)-t_{n+k}(\tau_0)\right|
\leq\frac{\tau_0}{\sqrt5}\varphi^{-n}
(\varphi^k+\varphi^{-k})\longrightarrow0
\quad(n\to\infty),
$$

for each fixed $k$. Here $\tau_0$ is the system's characteristic timescale.
The identity states an asymptotic shift of the hierarchy by $k$ levels, not
continuous scale invariance or a replacement for coordinate time in
established dynamical laws.

### Phenomenological parameters (unverified)

| Parameter | Value | Units | Role |
| --- | ---: | --- | --- |
| $\eta_{\rm geom}$ | $\dfrac{212}{248\varphi}\approx0.5283$ | dimensionless | Proposed geometric baryon coupling used in Track C and $v_{\rm old}$ |
| $v_{\rm floor}$ | $c\varphi^{-17}\simeq83.952$ | ${\rm km\,s^{-1}}$ | Proposed universal velocity scale in the Version 5 prescription |

These fixed numerical inputs have not been derived from a field equation.
They are testable phenomenological parameters, not derived laws.

If a response inherits this hierarchy, its spectral features could be
self-affine and form a quasi-periodic, staircase-like sequence of resonance
plateaus. This is a proposed analogy to fractal spectra and devil's-staircase
structures in some quasiperiodic condensed-matter systems, not a result
established for spacetime dynamics.

The stronger physical conjecture is that coherent wave propagation on such
a time hierarchy could reinforce amplitudes at selected $\varphi$-related
scales and, with suitable nonlinear field dynamics, help localize stable
wave structures (effective solitons). Fibonacci timing alone does not imply
constructive interference, localization, nonlinear self-trapping, or
stability: those require a specified evolution equation, boundary
conditions, and a stability analysis. In particular, this proposal does not
show that time-domain geometry generates solitons. These are hypotheses to
test against competing dynamical models, not established consequences of
the Fibonacci sequence.

---

## 2. Fibonacci Time & Smooth Envelope (Time Domain)

### Primary finite-area time-domain core

For $\tau_0,\sigma>0$ and $0<q<1$, the primary damped envelope is

$$
T_q(t)=\sum_{n=1}^{\infty}q^n
\exp\left[-\frac{(t-F_n\tau_0)^2}{\sigma^2}\right].
$$

For example, $q=\varphi^{-1}$ is a golden-ratio choice, not a derived
damping law. The terms are nonnegative and bounded by $q^n$, so the series
converges uniformly and $0\le T_q(t)\le q/(1-q)$. Termwise integration gives

$$
\int_{-\infty}^{\infty}T_q(t)\,dt
=\sqrt{\pi}\sigma\frac{q}{1-q}<\infty,\qquad
\sup_t|T_q(t)-T_{q,N}(t)|\le\frac{q^{N+1}}{1-q}.
$$

Here $T_{q,N}$ is the sum through $N$, and the bound also makes the finite-$N$
truncation error explicit. Finite area is a mathematical property, not a
gravitational-energy calculation.

In the baseline template, identify the envelope weight with the per-echo
amplitude damping factor by setting $q=\gamma$, and define

$$
T_\gamma(t)=T_q(t)\big|_{q=\gamma}
=\sum_{n=1}^{\infty}\gamma^n
\exp\left[-\frac{(t-F_n\tau_0)^2}{\sigma^2}\right].
$$

Then

$$
\int_{-\infty}^{\infty}T_\gamma(t)\,dt
=\sqrt{\pi}\sigma\frac{\gamma}{1-\gamma},
\qquad
\sup_t|T_\gamma(t)-T_{\gamma,N}(t)|\le
\frac{\gamma^{N+1}}{1-\gamma}.
$$

Independent choices $q\neq\gamma$ remain possible when envelope weighting and
echo amplitude damping are modeled as separate parameters.

For rigor, write

$$
g_n(t)=\gamma^n\exp\left[-\frac{(t-F_n\tau_0)^2}{\sigma^2}\right].
$$

Then
$\|g_n\|_{L^1(\mathbb R)}=\sqrt{\pi}\sigma\gamma^n$, so
$\sum_n\|g_n\|_1<\infty$. Tonelli's theorem gives the integral of the
nonnegative series as the sum of its integrals, and the same summability
gives convergence in $L^1$. The pointwise bound
$|g_n(t)|\leq\gamma^n$ also gives uniform convergence by the Weierstrass
M-test. In particular,

$$
\|T_\gamma-T_{\gamma,N}\|_{L^1}
\leq\sqrt{\pi}\sigma\frac{\gamma^{N+1}}{1-\gamma}.
$$

### Legacy / diagnostic ansatzes

The following undamped and folded envelopes are legacy diagnostics, not the
primary finite-area pair. To model physical signals rather than idealized
impulses, the discrete comb can be regularized by a Gaussian smooth envelope:

$$T_{\text{Fib}}(t) = \sum_{n=1}^{\infty} \exp\left( - \frac{(t - F_n \tau_0)^2}{\sigma^2} \right)$$

* **Physical Interpretation:** Represents a proposed train of wave packets
  (e.g., post-merger gravitational wave echoes) arriving at Fibonacci
  times. Their successive gaps are not $F_n\tau_0$: the first gap is zero
  because $F_1=F_2$.
* **Parameters:**
  * $\sigma$: Pulse width parameter. A Dirac delta train is obtained in the
    $\sigma\to 0$ limit only after normalizing each Gaussian by
    $1/(\sqrt{\pi}\sigma)$; the unnormalized pulses have vanishing area.
* **Folded Time Coordinate:**
  Define the dimensionless time $\tilde{t}=t/\tau_0$. Then
  $$T_{\text{Fib\_fold}}(t) =
  T_{\text{Fib}}\left(\tau_0\{\varphi\tilde{t}\}\right),$$
  where $\{x\}=x-\lfloor x\rfloor$ denotes the fractional part. The
  argument of $T_{\text{Fib}}$ remains a physical time, while the folded
  dimensionless coordinate lies in $[0,1)$.

`compute_t_fib_smooth` uses a finite number $N$ of terms, and
`compute_t_fib_fold` applies that same finite sum to the folded coordinate.
The folded legacy coordinate repeats after $\tau_0/\varphi$ and is
generally discontinuous at its wrap; bounded coordinates do not imply
bounded curvature or remove a singularity. The current implementation is
unchanged and does not implement this dimensionful correction.

For an illustrative oscillating echo strain, use a finite, damped sum:

$$h_{\text{echo}}(t) = \sum_{n=1}^{N} \gamma^n
\exp\left(-\frac{(t-t_n)^2}{\sigma^2}\right)
\cos\left(2\pi f_{\text{qnm}}(t-t_n)+\phi_0\right),
\qquad t_n = F_n\tau_0.$$

Equivalently, the Fibonacci-spaced waveform is

$$h_{\text{echo}}(t) = \sum_{n=1}^{N} \gamma^n
\exp\left(-\frac{(t-F_n\tau_0)^2}{\sigma^2}\right)
\cos\left(2\pi f_{\text{qnm}}(t-F_n\tau_0)+\phi_0\right).$$

Here $0 < \gamma < 1$ is the per-echo amplitude reflection/damping factor,
$f_{\text{qnm}}$ is the dominant quasinormal-mode ringdown frequency
(approximately 250 Hz for the GW150914 remnant), $\phi_0$ is a common phase
offset, and $\sigma$ sets the Gaussian pulse width. `compute_echo_waveform`
implements the special case $\phi_0=0$. Since $F_1=F_2=1$, the first two
terms have identical phase and envelope and add coherently: at $t=\tau_0$
their combined contribution is $(\gamma+\gamma^2)\cos\phi_0$, or
$\gamma+\gamma^2$ in the implementation. Other terms can also contribute
at that time. For comparison, the periodic option uses $t_n=n\tau_0$.
These Gaussian wave packets are phenomenological templates, not a derivation
of a specific remnant or echo mechanism.

Finite $\sigma$ multiplies the Fourier amplitude of each Gaussian by a
Gaussian frequency envelope, while $\gamma^n$ downweights later pulses and
broadens the spectrum of a finite train. Consequently, a finite damped train
need not concentrate its warped spectral power at $k_u=1$; substantial
power below one cycle per unit $u_{\rm exact}$ is possible. The amount and
location depend on pulse width, damping, finite window, and phases, and are
not universal predictions.

### Exact piecewise Fibonacci time-warping

The logarithmic coordinate $u_{\log}(t)=\log_\varphi(t/\tau_0)$ makes Fibonacci arrivals only asymptotically unit-spaced: by Binet's formula,
$F_{n+1}/F_n\to\varphi$, so
$u_{\log}(F_{n+1}\tau_0)-u_{\log}(F_n\tau_0)\to1$ as $n\to\infty$.
In particular, the first two arrivals coincide.

The warp in `analysis/fibonacci_time_warp.py` instead uses the distinct
sequence $F^{\rm distinct}_k=1,2,3,5,8,13,\ldots$ as interpolation knots,
with $t_k=F^{\rm distinct}_k\tau_0$. For $t_k\le t\le t_{k+1}$, define

$$u_{\rm exact}(t)=k+\frac{t-t_k}{t_{k+1}-t_k},\qquad k=1,2,3,\ldots.$$

On each knot interval this map is affine with piecewise Jacobian
$du_{\rm exact}/dt=1/(t_{k+1}-t_k)$. Adjacent pieces agree at each knot,
since both assign $u_{\rm exact}(t_{k+1})=k+1$; hence the map is continuous
and strictly increasing and differentiable away from knots. At an interior
knot $t_k$, the one-sided derivatives are $1/(t_k-t_{k-1})$ and
$1/(t_{k+1}-t_k)$; differentiability there is not asserted unless they
coincide. The finite ruler used by the script covers only its analysis window.
This ruler maps $t_k$ to $k$, giving exactly one unit
between successive **distinct** arrivals. The physical sequence still begins
$1,1,2,\ldots$: both $F_1$ and $F_2$ map to $u_{\rm exact}=1$, rather than
being assigned different coordinates. The script constructs a finite ruler
covering its analysis window and samples it at $\Delta u=0.005$, giving a
100 cycles/$u$ uniform-grid Nyquist frequency.

The conjugate Fibonacci frequency $k_u$ is measured in cycles per unit
$u_{\rm exact}$. An ideal, sufficiently long and suitably weighted train of
identical pulses at every integer coordinate has a fundamental at
$k_u=1$. Exact spacing alone does not guarantee a distinct peak in a finite,
damped, oscillating strain waveform: pulse shapes, phases, windowing and
noise matter. The script tests the nearest FFT bin, not necessarily exactly
$k_u=1$.

---

## 3. Spectral Density (Frequency Domain)

### Primary exact Fourier pair

For the finite-area envelope $T_q(t)$ from Section 2, the ordinary two-sided
Fourier transform is

$$\widehat{T}_q(\omega)=\int_{\mathbb R}T_q(t)e^{-i\omega t}\,dt.$$

Since $T_q\in L^1(\mathbb R)$ by the Section 2 bound, this integral exists
absolutely for every real $\omega$. Let

$$
T_{q,N}(t)=\sum_{n=1}^Nq^n
\exp\left[-\frac{(t-F_n\tau_0)^2}{\sigma^2}\right].
$$

Applying the Gaussian Fourier integral to this finite sum gives

$$
\widehat{T}_{q,N}(\omega)=\sqrt{\pi}\sigma e^{-\sigma^2\omega^2/4}
\sum_{n=1}^{N}q^n e^{-i\omega F_n\tau_0}.
$$

The finite transforms converge uniformly in frequency to the transform of
$T_q$:

$$
\widehat{T}_q(\omega)=\sqrt{\pi}\sigma e^{-\sigma^2\omega^2/4}
\sum_{n=1}^{\infty}q^n e^{-i\omega F_n\tau_0}.
$$

$$
\sup_{\omega\in\mathbb R}
\left|\widehat{T}_q(\omega)-\widehat{T}_{q,N}(\omega)\right|
\leq\|T_q-T_{q,N}\|_1
\leq\sqrt{\pi}\sigma\frac{q^{N+1}}{1-q}.
$$

Indeed, the Fourier-transform difference is bounded by the $L^1$ norm of
the time-domain tail, whose value follows by Tonelli from the nonnegative
Gaussian terms. Equivalently, absolute summability of their $L^1$ norms
justifies exchanging the sum and integral. Evaluating each Gaussian integral
then gives the displayed transform.
For the baseline envelope $T_\gamma$, set $q=\gamma$ throughout these
formulas and bounds.
This exact transform is generally complex and has Fibonacci arrival phases
and a Gaussian frequency envelope; it is not the independent real cosine
ansatz $\Psi_\varphi$ or its finite truncation. Its energy spectrum is

$$
\left|\widehat{T}_q(\omega)\right|^2
=\pi\sigma^2e^{-\sigma^2\omega^2/2}
\left|\sum_{n=1}^{\infty}q^n e^{-i\omega F_n\tau_0}\right|^2.
$$

This is a finite-signal energy spectrum under the stated convention, not
automatically an observational noise PSD. Predicting a detector PSD requires
a stochastic signal/noise model and normalization. Moreover, $T_q$ is
bounded and integrable, hence square-integrable; Parseval's identity for
this Fourier convention gives

$$
\int_{\mathbb R}T_q(t)^2\,dt
=\frac{1}{2\pi}\int_{\mathbb R}
\left|\widehat{T}_q(\omega)\right|^2\,d\omega.
$$

### Legacy / diagnostic ansatzes

The real cosine series

$$\Psi_\varphi(\omega) = \sum_{m=1}^{\infty} \varphi^{-am} \cos\left(\varphi^m \omega \tau_0 + \theta_m\right)$$

is a legacy phenomenological diagnostic, not the Fourier transform of
$T_{\text{Fib}}(t)$ and not guaranteed nonnegative. The undamped infinite
envelope is not integrable on the real line, so an ordinary Fourier integral
cannot be assumed for it. `compute_spectral_density` evaluates a finite
version of $\Psi_\varphi$; it does not calculate the Fourier transform of
`compute_t_fib_smooth`.

* **Physical Interpretation:** The harmonics have $\varphi$-related,
  incommensurate scales. As a phenomenological model, proposed spectral
  peaks might represent internal breather modes (quasi-periodic
  oscillatory states) of a perturbed soliton together with repeated,
  phase-dependent scattering through a non-uniform solitonic medium.
  Such modes and their spectra depend on the governing field equations
  and stability; they are not universal properties of gravitational
  cores. The cosine series is not derived from a soliton solution, and
  neither its spectral scaling nor Fibonacci-spaced echo arrivals are
  established by soliton physics. Whether these features prevent resonance
  runaway or correspond to observable QPOs remains an exploratory hypothesis.
* **Parameters:**
  * $a > 0$: Spectral damping exponent ensuring convergence as $m \to \infty$.
  * $\theta_m$: Phase shift at harmonic level $m$.

### Legacy cross-scale cosine diagnostic

The same ansatz is proposed as a scale-covariant phenomenology, with the
characteristic time $\tau_0$ supplied independently for each physical
system. Writing the dependence on that scale explicitly, under
$\tau_0\mapsto\varphi^k\tau_0$ its terms obey

$$
\Psi_{\varphi;\varphi^k\tau_0}(\omega)
=\varphi^{ak}\sum_{j=k+1}^{\infty}
\varphi^{-aj}\cos\left(\varphi^j\omega\tau_0+\theta_{j-k}\right).
$$

Thus rescaling shifts the harmonic indices, phases, and overall amplitude;
with the stated one-sided sum it is not an exact invariant spectrum.
Discrete scale covariance is a proposed organizing principle, not evidence
that a single calibrated spectrum already describes both regimes.

For an explicit finite-truncation bound, let $q=\varphi^{-a}\in(0,1)$,
$k\geq0$ be an integer, and let $\Psi_N$ contain terms $m=1,\ldots,N$.
Reindexing gives

$$
\Psi_{N;\varphi^k\tau_0}(\omega)
=\varphi^{ak}\sum_{j=k+1}^{N+k}
q^j\cos(\varphi^j\omega\tau_0+\theta_{j-k}).
$$

Extend the shifted phase sequence to $j=1,\ldots,k$ and define
$L_k(\omega)$ as the corresponding sum of those omitted low harmonics,
including the prefactor $\varphi^{ak}$. Uniformly in $\omega$ and in the
phases,

$$
|L_k(\omega)|\leq
\varphi^{ak}\sum_{j=1}^{k}q^j
=\varphi^{ak}\frac{q(1-q^k)}{1-q}.
$$

Thus the rescaled finite sum is the prefactor times the shifted-phase sum
through $N+k$, minus $L_k$. Comparing instead with a shifted-phase
truncation through $N$ also introduces the upper terms $N+1,\ldots,N+k$,
whose prefactor-weighted magnitude is at most
$\varphi^{ak}q^{N+1}(1-q^k)/(1-q)$. These bounds include $k=0$ as zero.
They do not eliminate the low-harmonic discrepancy or establish a
self-affinity law: comparison with the original phase sequence also
requires a phase-matching rule.

The dependence on frequency and characteristic time also gives the exact
identity, for the same phase sequence,

$$
\Psi_{\varphi;\varphi^k\tau_0}(\omega)
=\Psi_{\varphi;\tau_0}(\varphi^k\omega).
$$

An additional amplitude factor $\varphi^{ak}$ is not implied by this
identity. The ansatz alone does not establish a separate self-affinity
law at fixed $\tau_0$.

In some quasiperiodic wave systems, interference and mode locking associated
with an irrational frequency ratio can produce fractal spectral gaps
(as in Hofstadter-type spectra) or staircase-like plateaus in response
quantities (devil's-staircase behavior). By analogy, a Fibonacci-time wave
medium might yield fragmented resonance bands or discrete characteristic
core scales in astrophysical systems. These structures are model-dependent:
the present ansatz does not derive gaps, plateaus, or quantized scales.

Fractal spectra and staircase structures are established in particular
condensed-matter quasiperiodic models; their emergence from spacetime or
gravitational-wave dynamics is an exploratory hypothesis requiring
mathematical derivation and independent empirical tests.

* **Astrophysical regime:** Taking $\tau_0$ to be of order
  $\tau_{\text{Kerr}}$ motivates tests for solitonic cores around
  horizonless remnants and Fibonacci-spaced post-merger gravitational-wave
  echoes in LIGO/GWOSC strain data. Neither the core nor the echo pattern is
  established by this spectral ansatz.
---

## 4. Cross-Scale Solitonic Manifestations and Interior Core Dynamics

The unified proposal is that a common recurrence/spectral ansatz might be
tested at different scales by changing $\tau_0$, while the field dynamics
and detector coupling are specified for each regime. This is a research
hypothesis, not a demonstrated unification: rescaling a parameter in
$\Psi_\varphi$ does not itself derive a gravitational soliton or an
observable gravitational-wave signal. The spacetime and spectral
applications require explicit dynamics and independent falsification tests.

### Density-first finite-mass baseline

The primary physical baseline is a nonnegative spherical density profile,
not a velocity-first ansatz. For $r_c>0$, outer scale $R>0$, and
$v_{\rm sol,\infty}^2\geq0$, define

$$
\rho_{\rm cut}(r)=
\frac{v_{\rm sol,\infty}^2}
{4\pi G(r^2+r_c^2)(1+r^2/R^2)}\geq0,
\qquad
M_{\rm cut}(r)=4\pi\int_0^r s^2\rho_{\rm cut}(s)\,ds.
$$

Direct integration gives

$$
M_{\rm cut}(\infty)
=\frac{\pi v_{\rm sol,\infty}^2 R^2}{2G(R+r_c)}<\infty,
\qquad
v_{\rm cut}^2(r)=v_{\rm baryon}^2(r)+\frac{G M_{\rm cut}(r)}{r}.
$$

For the mass formula, put $a=r_c$ and use, when $R\ne a$,

$$
\frac{r^2}{(r^2+a^2)(r^2+R^2)}
=\frac{1}{R^2-a^2}\left[
\frac{R^2}{r^2+R^2}-\frac{a^2}{r^2+a^2}
\right].
$$

Integrating from $0$ to $\infty$ yields
$\pi/[2(R+a)]$; continuity gives the same value at $R=a$.
Multiplication by $v_{\rm sol,\infty}^2R^2/G$ proves the displayed result.

For $b_{\rm rip}>1$, $r_c>0$, $|\epsilon|<1$, and $r>0$, a density-first
modulated template is

$$
\rho_{\rm mod}(r)
=\rho_{\rm cut}(r)\left[
1+\epsilon\sin\left(
2\pi\log_{b_{\rm rip}}(r/r_c)
\right)\right].
$$

### Mathematical consequences under Newtonian assumptions

Assume Newtonian gravity, spherical symmetry, no point mass at the origin,
and the regular central solution. Define

$$
M_{\rm mod}(r)=4\pi\int_0^r s^2\rho_{\rm mod}(s)\,ds,
\qquad
\frac{1}{r^2}\frac{d}{dr}\left(r^2\frac{d\Phi}{dr}\right)
=4\pi G\rho_{\rm mod}(r),
\qquad
v_{\rm mod}^2(r)=r\frac{d\Phi}{dr}
=\frac{G M_{\rm mod}(r)}{r}.
$$

The last equality follows by integrating the spherical Poisson equation
from $0$ to $r$: regularity excludes a nonzero integration constant
proportional to $r^{-2}$ in $\Phi'(r)$. These are Newtonian consequences
of the specified density, not a relativistic field model. Here
$v_{\rm mod}$ denotes the halo circular speed; for an independently
specified baryonic contribution, the total squared circular speed is
$v_{\rm baryon}^2+v_{\rm mod}^2$ in this Newtonian spherical approximation.

Because $\rho_{\rm cut}(r)\geq0$ and
$1-|\epsilon|\leq1+\epsilon\sin x\leq1+|\epsilon|$, the density obeys

$$
(1-|\epsilon|)\rho_{\rm cut}(r)
\leq\rho_{\rm mod}(r)
\leq(1+|\epsilon|)\rho_{\rm cut}(r).
$$

For $r\to0^+$, $\rho_{\rm cut}(r)\to v_{\rm sol,\infty}^2/(4\pi G r_c^2)$
and the log-periodic factor is bounded and oscillatory rather than divergent,
so

$$
0\leq\rho_{\rm mod}(r)\leq
(1+|\epsilon|)
\frac{v_{\rm sol,\infty}^2}{4\pi G r_c^2},
\qquad M_{\rm mod}(r)=O(r^3),
\qquad v_{\rm mod}(r)=O(r).
$$

Indeed, integrating the upper density bound gives
$M_{\rm mod}(r)\leq(1+|\epsilon|)v_{\rm sol,\infty}^2r^3/(3G r_c^2)$;
inserting this into $v_{\rm mod}^2=GM_{\rm mod}/r$ proves the stated
$O(r)$ speed bound.

For $r\to\infty$, $\rho_{\rm cut}(r)=O(r^{-4})$, hence
$\rho_{\rm mod}(r)=O(r^{-4})$. The envelope also gives

$$
(1-|\epsilon|)M_{\rm cut}(\infty)
\leq M_{\rm mod}(\infty)
\leq(1+|\epsilon|)M_{\rm cut}(\infty)<\infty,
$$

by integrating the pointwise density bounds against $4\pi r^2dr$.
If $v_{\rm sol,\infty}^2>0$, then $M_{\rm mod}(\infty)>0$; monotone
convergence gives $M_{\rm mod}(r)\to M_{\rm mod}(\infty)$, and thus
$v_{\rm mod}(r)\sim\sqrt{G M_{\rm mod}(\infty)}\,r^{-1/2}$ in the isolated
outer Newtonian limit.

If $R\gg r_c$ and $r_c\ll r\ll R$, then exactly

$$
\rho_{\rm cut}(r)=\frac{v_{\rm sol,\infty}^2}{4\pi G r^2}
\frac{1}{(1+(r_c/r)^2)(1+(r/R)^2)}.
$$

Thus the density is $v_{\rm sol,\infty}^2/(4\pi G r^2)$ to relative
corrections of order $(r_c/r)^2+(r/R)^2$. Integrating this $r^{-2}$
profile over the intermediate interval gives
$M_{\rm cut}(r)=v_{\rm sol,\infty}^2r/G\,[1+O(r_c/r+(r/R)^2)]$;
the $O(r_c/r)$ term allows for the finite core contribution from smaller
radii, and the cutoff correction integrates to relative order $(r/R)^2$.
Thus the unmodulated circular speed is approximately flat in this
intermediate regime.
Integrating the pointwise density envelope gives the same
$(1\pm|\epsilon|)$ bounds for $M_{\rm mod}(r)$ relative to $M_{\rm cut}(r)$,
and therefore for their halo $v^2$ values. For nonzero $\epsilon$ the
modulated speed can retain log-periodic variations, so a strictly flat
intermediate speed is not claimed. At $r\gg R$, the finite limiting mass
instead enforces the $r^{-1/2}$ Newtonian speed decline.

This positive-density, finite-mass profile is the baseline for Track C.
The density-only modulation is physical in sign even though a complete field
solution and stability analysis remain absent.

**Solitonic-core interpretation:** In nonlinear field theories, localized stationary solitonic profiles can exist when gradient/dispersion effects and nonlinear interactions balance self-attraction. This is established model-dependent equilibrium physics, not a universal guarantee: the existence, stability, size, and response of a solution depend on the field equation and its parameters, and some solutions are unstable to collapse or dispersion. A dynamical model remains to be specified; a stable soliton in a merger remnant or a replacement for a singular black-hole interior has not been established.

**Breather modes and perturbations:** Some stable nonlinear solitons support internal oscillatory or breather modes when perturbed. Their frequencies, damping, and coupling to exterior gravitational waves must be computed for the chosen model. Fibonacci-spaced echo arrivals do not follow from equilibrium or breather physics; the proposal that post-merger soliton perturbations generate such arrivals is exploratory and requires direct dynamical simulations and observational tests.

**Fibonacci-time soliton halo (exploratory Track C hypothesis):**
The earlier fixed scaling,

$$
v_{\rm old}(r)=\sqrt{\frac{G\eta_{\rm geom}M_{\rm baryon}(r)}{r}},
\qquad \eta_{\rm geom}=\frac{212}{248\varphi}\approx0.5283,
$$

declines as $r^{-1/2}$ for finite baryonic mass. Multiplying the Newtonian
enclosed-mass estimate by a constant does not change that radial dependence;
Fibonacci time alone does not alter it either.

As a new phenomenological hypothesis, wave interference on a
$t_n\propto F_n\tau_0$ hierarchy might support a cored soliton field with
an approximately $r^{-2}$ outer density and $M_{\rm sol}(r)\propto r$.
For example, the following spherical cored-isothermal profile gives

$$
\rho_{\rm sol}(r)=\frac{v_{\rm sol,\infty}^2}
{4\pi G(r^2+r_c^2)},\qquad
v_{\rm FVS}^2(r)=v_{\rm baryon}^2(r)
+v_{\rm sol,\infty}^2
\left(1-\frac{r_c}{r}\arctan\frac{r}{r_c}\right),
\qquad
v_{\rm sol,\infty}^2\stackrel{\rm ansatz}{=}
\eta_{\rm geom}\frac{G M_{\rm baryon,tot}}{r_d}.
$$

For the first density in this display, direct integration gives

$$
M_{\rm sol}(r)=\frac{v_{\rm sol,\infty}^2}{G}
\left[r-r_c\arctan(r/r_c)\right].
$$

Therefore $GM_{\rm sol}(r)/r$ equals the halo term displayed above. Its
density falls as $r^{-2}$ and enclosed mass grows linearly at $r\gg r_c$, which
explains the uncut model's flat asymptotic circular speed and divergent
total mass; the baryonic contribution is added separately.

Here $r_c>0$ is a core radius and $r_d$ a baryonic disk scale. Track C
either fits $v_{\rm sol,\infty}$ and $r_c$ independently for each galaxy,
or jointly fits a shared
$\Sigma_0=v_{\rm sol,\infty}^2/(4\pi G r_c)$ and one $r_c$ per galaxy.
In both cases the last relation is an earlier proposed normalization,
**not imposed in these fits**. The six SPARC rotation-curve columns do not
provide the total baryonic mass and disk scale needed to impose it. Thus
the fitted profiles test an assumed halo shape and, optionally, a shared
scaling law, not that geometric normalization. The separate zero-parameter
Fibonacci-time prescription below uses only the measured baryonic template
and fixed universal constants. The global constant $\eta_{\rm geom}$ remains
fixed in the original ansatz, not a fitted parameter.

Alongside the fitted cored profile, the exploratory Track C postulate models
the effects commonly attributed to collisionless dark-matter particles as
those of a self-trapped, scale-covariant logarithmic spiral wave soliton,
driven by Fibonacci-time recurrences $t_n\propto F_n\tau_0$. Its proposed
radial phase advances logarithmically, rather than linearly. This is a
physical interpretation to test, not an established replacement for
collisionless dark matter. Version 5 implements a zero-free-parameter
phenomenological spiral-like prescription, not a dynamical wave solution:

$$
B=\max_r |v_{\rm baryon}^2(r)|,\quad
r_{\rm char}=\operatorname*{arg\,max}_r |v_{\rm baryon}^2(r)|,\quad
v_{\rm sol,0}^2=v_{\rm floor}^2\frac{B}{B+\eta_{\rm geom}v_{\rm floor}^2},
$$
$$
\theta_\varphi(r)=\frac{\ln(1+r/r_{\rm char})}{\ln\varphi},\qquad
h(r)=\eta_{\rm geom}|v_{\rm baryon}^2(r)|
+v_{\rm sol,0}^2\left[1-\frac{\sin\theta_\varphi(r)}{\theta_\varphi(r)}\right],
$$
$$
v_{\rm halo}^2(r)=\max\!\left(h(r),-v_{\rm baryon}^2(r)\right),\qquad
v_{\rm floor}=c\varphi^{-17},\qquad
\eta_{\rm geom}=\frac{212}{248\varphi},\qquad
\varphi=\frac{1+\sqrt{5}}{2}.
$$

For $c=299792.458\,{\rm km\,s^{-1}}$, the specified exponent gives
$v_{\rm floor}\simeq83.952\,{\rm km\,s^{-1}}$. Here $B$ and $r_{\rm char}$
are obtained from the sampled baryonic template (ties use the first
occurrence). If the peak radius is zero, use the smallest positive sampled
radius, or 1 kpc if none exists. The profile uses the Taylor limit
$1-\sin\theta/\theta\simeq\theta^2/6$ near $\theta=0$. The framework
motivates a spiral-like standing-wave interpretation: its proposed
Fibonacci-time recurrence motivates the logarithmic phase, and
$1+r/r_{\rm char}\mapsto\varphi(1+r/r_{\rm char})$ advances that phase by
one. This is a hypothesis, not a derivation from field equations or an
empirically established spacetime recurrence. The stated sinc-shaped
profile is continuous with oscillations damped by $1/\theta$; it is not
literally non-smooth.

The expression $h(r)$ alone can give negative total $v^2$ for signed
baryonic templates. The maximum in $v_{\rm halo}^2$ adds only the minimum
halo contribution needed to enforce nonnegative total $v^2$. In the checked
catalog this correction is needed at two UGC01281 radii, 0.08 and 0.23 kpc.
As $r\to\infty$, the soliton term tends to $v_{\rm sol,0}^2$; this does not
guarantee a monotonic total curve at finite radii. The constants are fixed,
not fitted; the prescription has $k=0$ and depends on supplied baryonic
templates and fixed stellar mass-to-light ratios. It is a phenomenological
ansatz, not an independently validated consequence of Fibonacci-time
dynamics.
At the two checked catalog points in UGC01281 (0.08 and 0.23 kpc),
uncorrected $v_{\rm halo}^2+v_{\rm baryon}^2$ values are $-15.44$ and
$-11.77\,({\rm km/s})^2$, respectively; the maximum in
$v_{\rm halo}^2(r)$ supplies the exact required clipping.

For a synthetic thin exponential disk of mass $M_d$ and scale $r_d$,
Track C uses its exact mid-plane potential:

$$
v_{\rm baryon}^2(r)=\frac{2GM_d}{r_d}y^2
\left[I_0(y)K_0(y)-I_1(y)K_1(y)\right],\qquad y=\frac{r}{2r_d}.
$$

The previous $GM_{\rm baryon}(<r)/r$ spherical approximation is retained
for synthetic comparisons. For SPARC, Track C instead uses the supplied
gas, stellar-disk, and bulge velocity templates; it does not pretend these
columns specify a unique exponential-disk mass and scale. The checked-in
real-data comparisons use all 175 public SPARC galaxies and 3,391 velocity
measurements, with the fixed stellar mass-to-light ratios stated in Section 6.
The Version 5 positivity correction prevents negative predicted total
velocity squared for signed baryonic templates.

For finite
$M_{\rm baryon,tot}$, the smooth curve tends to $v_{\rm sol,\infty}$ as
$r\to\infty$. This infinite-radius idealization has divergent total soliton
mass and needs an outer cutoff or cosmological completion in a physical
model. The field profile, core radius and baryonic coupling are assumptions,
not derived consequences of Fibonacci time or proof that other halo physics
is unnecessary.

An optional phenomenological ripple multiplies the soliton contribution to
$v^2$ by $1+\epsilon\sin[2\pi\log_\varphi(r/r_c)]$, with small
$|\epsilon|<1$. Its phase repeats under $r\mapsto\varphi r$, but an
undamped nonzero ripple oscillates indefinitely and does not have a strict
velocity limit. For a spherical interpretation, write $W(r)$ for the
unmodulated halo contribution to $v^2$, $x=2\pi\ln(r/r_c)/\ln b_{\rm rip}$
and $\lambda=2\pi/\ln b_{\rm rip}$, with $b_{\rm rip}>1$ (the default is
$\varphi$). For $r>0$, the implied halo density obeys

$$
4\pi G r^2\rho_{\rm halo}(r)
=\frac{d}{dr}\left[rW(r)(1+\epsilon\sin x)\right]
=A(r)+\epsilon B(r),
\quad
A=(rW)',\quad B=A\sin x+\lambda W\cos x.
$$

This identity is the product and chain rules, using $x'=\lambda/r$.
Nonnegative density on a specified radial domain requires
$A(r)+\epsilon B(r)\geq0$ at every radius in that domain. Equivalently,
for every point where $B>0$, $\epsilon\geq-A/B$, and for every point
where $B<0$, $\epsilon\leq-A/B$, with $A\geq0$ wherever $B=0$.
Taking the supremum of the first set of lower bounds and infimum of the
second set of upper bounds gives the stated interval condition (with an
empty set imposing no bound).
These bounds depend on the chosen profile and radial domain and may have
no solution. The implemented amplitude bound alone does not enforce them.
For example, for the uncut cored profile with $W\to V^2>0$ and $rW'\to0$,
nonnegative density at all large radii requires
$|\epsilon|\leq1/\sqrt{1+\lambda^2}$; this asymptotic condition is not
sufficient at finite radii. Indeed, the limiting density factor is
$1+\epsilon(\sin x+\lambda\cos x)$, whose oscillatory term has amplitude
$|\epsilon|\sqrt{1+\lambda^2}$. Requiring its minimum to be nonnegative
proves this bound. Neither the ripple nor the smooth profile is
derived from the field equations; a consistent positive-density field
solution and its stability remain to be established. Compare both against
SPARC, JWST high-$z$ data and standard halo models with uncertainties and
selection effects accounted for.

### Spiral vortex core and log-periodic ridges

As an exploratory standing-wave analogy, define a generalized spherical
spiral profile for $b>1$ and $r_c>0$ by

$$
\theta_b(r)=\frac{\ln(1+r/r_c)}{\ln b},\qquad
v_{\rm spiral}^2(r)=v_{\rm sol,\infty}^2
\left[1-\frac{\sin\theta_b(r)}{\theta_b(r)}\right].
$$

The factor $1/\ln b$ is a constant phase-frequency scale factor for
$\ln(1+r/r_c)$. Track C's implemented `fvs_spiral` profile is the special
case $b=\varphi$ inside the general-base family $b>1$. Competing bases
$b=\sqrt2$ and $b=2$ are nested alternatives with the same spiral profile,
baryonic inputs, point uncertainties and fitted nuisance parameterization.
The ripple base $b_{\rm rip}$ is a separate choice, and the ripple-period
controls vary it while retaining $b=\varphi$ in the underlying spiral.

The subtraction models phase cancellation at the center: for
$\theta_b\ll1$, the bracket tends to $\theta_b^2/6$, and
$\theta_b\sim r/(r_c\ln b)$ as $r\to0$. At large radius,
$\theta_b$ grows logarithmically and $\sin\theta_b/\theta_b\to0$, so the smooth halo approaches
$v_{\rm sol,\infty}^2$ with slowly varying oscillations rather than a phase
that grows linearly with radius. In default ripple mode the separate factor
$1+\epsilon\sin[2\pi\log_\varphi(r/r_c)]$ adds $\varphi$-spaced ridges in
log radius. The profile is spherical despite the vortex name and is not
derived from a vortex field equation, nor does it demonstrate actual spiral
structure or stability. Its uncut idealization has divergent total mass.
The smooth profile's density sign is determined by the derivative below;
nonnegativity of the velocity-squared profile alone is not used as a proof
of density positivity. The ripple must satisfy the profile-dependent
condition above. To check the smooth profile's density, set
$W=v_{\rm sol,\infty}^2(1-\sin\theta_\varphi/\theta_\varphi)$ and use
$4\pi G r^2\rho=(rW)'$. With
$x_r=r/[(r+r_c)\ln\varphi]$, differentiation gives

$$
\frac{(rW)'}{v_{\rm sol,\infty}^2}
=1-\frac{\sin\theta_\varphi}{\theta_\varphi}
+x_r\frac{\sin\theta_\varphi-\theta_\varphi\cos\theta_\varphi}
{\theta_\varphi^2}.
$$

Thus the exact sign condition is that the right-hand side be nonnegative.
For $v_{\rm sol,\infty}^2>0$, at $\theta_\varphi=2\pi n$ for
$n\in\mathbb Z_{>0}$ it is $1-x_r/(2\pi n)>0$, since
$0<x_r<1/\ln\varphi$ and $2\pi n\ln\varphi>1$. These points therefore do
not have negative density; negativity, when present, occurs at other
phases where the displayed sign condition fails.

### Finite-mass halo alternative

Track C fits $R$ separately for each galaxy in addition to the amplitude
and $r_c$ in the density-first profile and enclosed-mass relation already
defined above. When $R\gg r_c$, its unmodulated density approximates the
uncut profile over $r_c\ll r\ll R$, as described above; at $r\gg R$, finite
total mass forces the Newtonian circular speed to fall as $r^{-1/2}$.
The outer scale $R$ is a phenomenological fit parameter, not a solution of
field equations; a fit may hit its search bound when observations do not
constrain the cutoff.

The optional density-first implementation is
`track_c_galaxies/density_first_comparison.py`. It computes the log-periodic
enclosed mass by cumulative Simpson quadrature in $\ln(r/r_c)$, interpolates
the cumulative integral monotonically, and obtains halo speed from
$GM_{\rm mod}(r)/r$ without velocity clipping. The $\epsilon=0$ limit is
checked against the analytic $\rho_{\rm cut}$ mass. It compares the
unmodulated cutoff, fixed $b_{\rm rip}=\varphi,\sqrt2,2$, continuous
$b_{\rm rip}\in[1.25,4]$, and NFW models using the same weighted
velocity-residual objective, with AIC/BIC accounting for their different
parameter counts. The continuous base is shared across the fitted galaxies;
amplitude, core and cutoff scales, and where applicable $\epsilon$, are
galaxy-specific. The fit's finite search bounds are numerical choices, not
new theoretical restrictions on $b_{\rm rip}>1$ or $|\epsilon|<1$.

### Open conjectures (unimplemented, require preregistration)

| Hypothesis | Required pre-test specification | Falsification criterion |
| --- | --- | --- |
| **Version 6 quantized resonance plateau:** $v_n=c\varphi^{-n}$ for $n=16,17,18,19,\ldots$, with $B=\max_r\lvert v_{\rm baryon}^2(r)\rvert$ proposed to select $n$ without fitting per-galaxy parameters. | Specify a closed-form $B\mapsto n$ rule, including thresholds, tie and boundary rules, plus the held-out galaxy set and unchanged baseline comparisons, before viewing held-out galaxies. | Held-out predictions fail to beat unchanged Version 5 and conventional halo baselines under the preregistered likelihood and uncertainty model. |
| **Mass-window coupling:** $r_+/R_{\rm sol}\sim\kappa$, where $r_+=GM_{\rm det}(1+\sqrt{1-\chi^2})/c^2$ and $R_{\rm sol}$ is a specified core scale. | Specify the field model, fixed core definition, $\kappa$, coupling/reflection observable, mass window and statistical analysis before catalog inspection. | A larger independent catalog shows no preregistered mass-window enhancement after uncertainties and trials are accounted for, or the specified $\kappa$ regime is excluded. |

---

## 5. Proposed route toward a common dynamical model

The improvements above resolve specific mathematical issues, not the
physical origin of the Fibonacci hierarchy. The following is a narrow,
falsifiable **research program**, not a proven unification.

### 5.1 Model development and falsification

The following steps must use one fixed set of field parameters and an
explicit mapping from each system's measured initial conditions to its
solution. Source properties may differ between systems; universal
couplings cannot be silently refitted independently for each track.

1. **Derive and solve:** Establish units, admissible parameter ranges,
   initial/boundary conditions and numerical convergence. Show whether
   localized solutions exist and are stable under the relevant
   perturbations.
2. **Check compact objects:** For a candidate relativistic solution,
   calculate curvature invariants, horizon/causal structure and geodesic
   completeness; a regular coordinate or finite scalar field alone is
   insufficient. Compute perturbation scattering and the echo waveform.
   Demonstrate any Fibonacci arrival pattern from the dynamics rather than
   inserting it into a template. A non-relativistic equilibrium alone
   cannot establish a nonsingular black-hole interior.
3. **Connect spacetime dynamics and galaxies:** Derive the halo density and
   rotation curves from the field solutions. In particular, the cutoff halo
   above does not follow from the phenomenological ansatz alone. Check
   gravitational and cosmological constraints before comparing the model
   with observations.
4. **Preregister and falsify:** Fix priors, parameters, analysis windows
   and detection statistics before inspecting independent data. Include
   measurement uncertainties, selection effects, instrumental backgrounds
   and trials factors; calibrate recovery and false alarms with injections.
   Compare held-out predictions with conventional relativistic, halo and
   astrophysical models using the same datasets and likelihoods. Report
   failed predictions and parameter exclusions as well as successes.

### 5.2 Minimal 1+1D Effective Action and Scattering Test

The equations below define a finite, linear scalar test model, not a
derived gravitational theory. The deterministic `--mode scattering`
implementation tests finite-grid evolution, discrete energy conservation,
three-level resolution convergence, and full adjacent-spacing sequences
against periodic and seeded shuffled controls. These are effective-model
numerical diagnostics only, not physical echo detections or 4D/UV results.
To suppress carrier-scale oscillations without choosing grid-dependent peak
times, the implementation squares the positive outgoing-flux proxy and
applies a zero-phase Gaussian convolution with fixed physical standard
deviation $\sigma_{\rm env}=\sigma_{\rm packet}/2$. The same incoming packet
width and hence the same smoothing width are used at all three resolutions
and for every barrier ordering. Positive local maxima of the smoothed
envelope at or above 2% of its run maximum define the reported peaks. This
is an effective-model numerical diagnostic, not a physical echo detection.

Run three spatial resolutions $dx$, $dx/2$, and $dx/4$, with
$dt\leq0.5\,dx$ at each level. For each barrier ordering, require peak-set
convergence between $dx/2$ and $dx/4$: the two finest peak counts must be
identical, and the maximum
absolute time shift among corresponding ordered peaks must not exceed
$2\,dt_{\rm fine}$, where $dt_{\rm fine}$ is the time step at $dx/4$.
If any compared ordering fails either condition, report
**UNCONVERGED** and do not issue a falsification or separation verdict.

For the converged finest-level peak times $t_1<\cdots<t_K$, compare the
entire adjacent-spacing vector and its consecutive ratios:

_Effective-model numerical diagnostic; not a physical echo detection._

$$
\Delta t=(t_2-t_1,\ldots,t_K-t_{K-1}),\qquad
r_j=\frac{\Delta t_{j+1}}{\Delta t_j}.
$$

Report these vectors for the Fibonacci ordering, periodic $ABAB\ldots$
control, and each deterministically seeded shuffled control. Also report
the normalized sequence distance: zero-pad vectors to equal length and
divide their RMS difference by the larger RMS magnitude of the two vectors.
Estimate its numerical tolerance as the larger of the two compared
orderings' normalized distances between their own $dx/2$ and $dx/4$
spacing vectors. Only if the Fibonacci sequence distance exceeds this
tolerance for the periodic control and every shuffled control is the result
**SEPARATED_IN_TESTED_PARAMETER_RANGE**. If the peak sets have converged but
any control is not separated by more than this tolerance, report
**FALSIFIED_IN_TESTED_PARAMETER_RANGE**. Report $r_j$ and their
root-mean-square deviation from $\varphi$ as a diagnostic, not as an imposed
spacing or a substitute for the full-sequence control test.

Multiple reflections across gaps $a_A\tau_{\rm Kerr}$ and
$a_B\tau_{\rm Kerr}$ naturally generate linear combinations
$2(p a_A+q a_B)\tau_{\rm Kerr}$ for nonnegative integers $p,q$. Such
combinations can create structured spacings without Fibonacci ordering;
this motivates testing ratios against $\varphi$ while retaining the
periodic and shuffled full-sequence controls. The physical interpretation
and any physical echo prediction remain unverified.

The optional `--sweep` mode evaluates the fixed Cartesian grid
$\lambda\in\{0.25,1.0\}$ and $\ell_b\in\{0.6M,0.9M\}$, without dropping
parameter points based on their outcomes. These widths obey
$0<\ell_b<\min(a_A,a_B)\tau_{\rm Kerr}$ for the default geometry; other
geometry choices that violate the bound are rejected rather than omitted.
Each point uses the same packet, envelope rule, three-level CFL-constrained
solver, barrier count, height, and matched total optical length across the
Fibonacci, periodic, and seeded shuffled runs. Every point reports its three
peak counts, convergence-aware verdict, full finest-level $\Delta t$ and
$r_j$ sequences, RMS ratio deviation from $\varphi$, and normalized
sequence distances from each control. A point that fails peak-set
convergence remains **UNCONVERGED**, not falsified.

Work in natural units $\hbar=c=G=1$ on a fixed Schwarzschild exterior,
with tortoise coordinate $r_*$ defined by
$dr_*/dr=(1-2M/r)^{-1}$ for $r>2M$. For this minimal test, the reference
single-barrier potential for a massless scalar partial wave of integer
angular index $\ell_{\rm ang}$ is

_Unsimulated dynamical proposal._

$$
V_{\rm GR}(r_*)=
\left(1-\frac{2M}{r}\right)
\left[\frac{\ell_{\rm ang}(\ell_{\rm ang}+1)}{r^2}
+\frac{2M}{r^3}\right],
\qquad r=r(r_*).
$$

This is the standard scalar ringdown potential on a GR background, not a
spin-2 gravitational-wave perturbation equation. The Kerr timescale below
sets only the proposed spacing scale; for $\chi\ne0$ this is not a Kerr
background solution. To define finite Fibonacci approximants, let $W_0=A$
and repeatedly apply
$A\mapsto AB,\ B\mapsto A$ to obtain $W_n$; its letters specify successive
barrier separations, not arrival times. For $0\leq\chi<1$, set
$\tau_{\rm Kerr}=M(1+\sqrt{1-\chi^2})$ in these units. Choose fixed
dimensionless $a_A,a_B>0$, angular index
$\ell_{\rm ang}=0,1,2,\ldots$, a width
$0<\ell_b<\min(a_A,a_B)\tau_{\rm Kerr}$, and a smooth, nonnegative,
compactly supported shape $U$ with support
$[-1/2,1/2]$ and maximum one. If $W_n=w_1\ldots w_m$, place $m+1$ barriers
at $x_0=x_c$ and $x_{j+1}=x_j+a_{w_{j+1}}\tau_{\rm Kerr}$ for
$j=0,\ldots,m-1$, where $a_{w}$ is $a_A$ or $a_B$. The fixed origin $x_c$
and the finite word length must be specified before a run. Define

_Unsimulated dynamical proposal._

$$
V_{\rm Fib}^{(n)}(r_*)=V_{\rm GR}(r_*)+
\frac{\lambda}{\ell_b^2}
\sum_{j=0}^{m}U\!\left(\frac{r_*-x_j}{\ell_b}\right),
\qquad \lambda\geq0.
$$

Here $M,r,r_*,x_j,\tau_{\rm Kerr},\ell_b$ have units of length;
$V_{\rm GR}$ and $V_{\rm Fib}$ have units of inverse length squared; and
$a_A,a_B,\lambda$ and $\ell_{\rm ang}$ are dimensionless. The real field
$\phi$ is dimensionless in 1+1 dimensions. For smooth finite-energy data
and a static potential, the action and its Euler-Lagrange equation are

_Unsimulated dynamical proposal._

$$
S[\phi]=\frac12\int dt\,dr_*
\left[(\partial_t\phi)^2-(\partial_{r_*}\phi)^2
-V_{\rm Fib}^{(n)}\phi^2\right],
\qquad
\partial_t^2\phi-\partial_{r_*}^2\phi+
V_{\rm Fib}^{(n)}\phi=0.
$$

For scattering, specify a smooth finite-energy incoming wave packet from
$r_*\to+\infty$ and impose outgoing conditions at both asymptotic ends
after the packet is initialized.

Since $M>0$, $0\leq\chi<1$, $\lambda\geq0$, and $U\geq0$, this reference
potential and every finite Fibonacci approximant are nonnegative. With
vanishing boundary flux, the conserved energy is positive:

_Unsimulated dynamical proposal._

$$
E=\frac12\int_{\mathbb R}dr_*
\left[(\partial_t\phi)^2+(\partial_{r_*}\phi)^2
+V_{\rm Fib}^{(n)}\phi^2\right]\geq0.
$$

The principal part is the 1+1D wave operator, so the characteristics
propagate at speed $c=1$; the static potential changes scattering, not the
causal cone. The exact single-barrier limit is $\lambda=0$, when
$V_{\rm Fib}^{(n)}=V_{\rm GR}$ for every word. At fixed positive frequency,
the added-barrier reflection amplitudes tend to zero as $\lambda\to0$;
there are then no additional multiple-reflection echoes and the model
reduces to conventional GR-background scalar ringdown. It does not assert
that echoes occur, or that a scalar calculation is a gravitational-wave
detection.

For a falsifiable test, evolve identical preregistered initial data and
extract outgoing-flux peak times from the converged solutions, without
inserting an arrival-time comb. Compare the Fibonacci ordering with (a) a
periodic $ABAB\ldots$ gap ordering and (b) multiple shuffled orderings of
the same Fibonacci gap multiset. Use the same barrier profile, count and
height in every run; preserve the shuffled array's total optical length,
and apply only a common gap rescaling to the periodic control to match that
length when its $A/B$ counts differ. Hold the field parameters and peak
selection rule fixed, and preregister a spacing statistic and numerical
convergence criterion. The emergent-Fibonacci-spacing claim is falsified
for the tested parameter range if the Fibonacci ordering does not yield a
converged spacing pattern distinguishable from both controls, or if either
control matches or predicts held-out peak spacings as well as or better
than the Fibonacci ordering. A numerical preference would still be a
result of this effective model, not evidence of a physical compact-object
echo mechanism.

**Bridge to four dimensions and Track C:** This 1+1D fixed-background
scattering model has no 4D metric backreaction or self-consistent
stress-energy source, and supplies no curvature-invariant analysis,
geodesic-completeness result, or ultraviolet (UV) behavior. Those missing
ingredients, together with a specified matter sector and nonlinear field
equations, are necessary before it can constrain compact objects or derive
galactic-halo dynamics in Track C.

### 5.3 Frequency-Domain Eigenmodes and Transfer-Matrix Transmission

This section defines a linear 1+1D effective-model spectral diagnostic only.
Its finite-grid eigenvalues and transfer-matrix curves are not physical
gravitational-wave detections, a 4D field derivation, or a UV result.

For a static real potential, write the wave equation as
$\partial_t^2\phi+L\phi=0$, where $L=-\partial_{r_*}^2+V(r_*)$.
Separating time dependence with $\phi(t,r_*)=e^{-i\omega t}\psi(r_*)$
gives

_Effective-model spectral diagnostic._

$$
L\psi=\omega^2\psi.
$$

On a uniform closed grid with Dirichlet endpoints, the interior finite-
difference operator is the real symmetric tridiagonal matrix

_Effective-model spectral diagnostic._

$$
(L_h)_{jj}=\frac{2}{dx^2}+V_j,\qquad
(L_h)_{j,j+1}=(L_h)_{j+1,j}=-\frac{1}{dx^2}.
$$

Thus $L_h=L_h^{T}$. For $V_j\geq0$, its quadratic form is a sum of
nonnegative discrete gradient and potential terms, so all eigenvalues are
real and nonnegative: $\omega_k^2\geq0$. These are eigenmodes of this
closed finite-difference diagnostic, not quasinormal modes of a radiating
spacetime.

For open scattering, compose the exact cell transfer matrices for the
piecewise-constant approximation to a real compact barrier array. Conservation
of the one-dimensional Wronskian/flux gives the transfer-matrix transmission
identity

_Effective-model spectral diagnostic._

$$
|T(\omega)|^2+|R(\omega)|^2=1.
$$

An optional mirror-symmetrized array is formed by including each barrier at
$x_j$ and its reflected partner $2x_c-x_j$. With the reflection operator
$(M\psi)(r_*)=\psi(2x_c-r_*)$, one has $M^2=I$ and, for the symmetric
potential and matching closed boundaries, $[L_h,M]=0$. The eigenvectors can
therefore be separated into even ($M\psi=+\psi$) and odd
($M\psi=-\psi$) parity sectors.

The `--mode spectrum` diagnostic samples a fixed frequency grid in units of
$1/\tau_{\rm Kerr}$ at $dx$ and $dx/2$, for Fibonacci, periodic
$ABAB\ldots$, and seeded shuffled gap controls with matched barrier count,
height, and total optical length. Each transfer cell uses 2-point
Gauss--Legendre nodes $x_{\rm mid}\pm dx/(2\sqrt{3})$ to sample the smooth
potential; the two values define successive exact constant-potential
$2\times2$ real unimodular transfer matrices on subcells of width $dx/2$.
The refinement pair uses one shared domain origin aligned to the coarse grid,
so the fine cells nest the coarse cells rather than shifting the barrier array
relative to the mesh. Shuffled controls are deduplicated against the
Fibonacci gap sequence, its reversal, and previously accepted sequences
modulo reversal; each accepted seed is recorded in its output row. For each
ordering it reports the maximum
refinement difference in $\log_{10}|T|^2$, the fractions of sampled
frequencies below fixed transmission thresholds, and the maximum unitarity
residual. Pairwise control metrics are normalized L2 distances between the
finest-grid $\log_{10}|T|^2$ curves; their numerical tolerance is the larger
of the two curves' normalized L2 distances between $dx$ and $dx/2$. The
separate convergence gate uses the maximum absolute refinement difference in
the log-transmission curves and the declared $0.05$-dex tolerance. If any
curve's refinement error exceeds that threshold, the verdict is
**UNCONVERGED**. Otherwise, separation from the periodic and every seeded
shuffled control in both the standard and mirror-symmetrized configurations
is **SEPARATED_IN_TESTED_PARAMETER_RANGE**; failure to separate is
**FALSIFIED_IN_TESTED_PARAMETER_RANGE**. These are falsifiable numerical
comparisons within the effective model, not physical echo or spacetime
claims.

**2026-12-25 point-sampled refined-grid check (superseded below).** With
$M=1$, $\chi=0.5$,
$\lambda=1.0$, $l_b=0.5$, generation 4, and deterministic shuffled seeds
$0$--$19$, the linear 1+1D scalar transfer-matrix check at
$dx=0.025$ versus $dx/2=0.0125$ remains **UNCONVERGED** for both standard
and mirror-symmetrized layouts: the worst refinement difference is
$0.174816$ dex (standard) and $0.171417$ dex (mirror), above the unchanged
$0.05$-dex gate. The maximum unitarity residual across all evaluated layouts
is $8.99\times10^{-13}$. The normalized Fibonacci/control distance exceeds
its normalized refinement tolerance for 19/20 standard shuffles and 20/20
mirror shuffles; this does not change the unconverged verdict. This is only an
effective linear 1+1D scalar transfer-matrix result, never a physical
gravitational-wave echo detection or a 4D/UV derivation.

**2026-12-25 Gauss--Legendre refined-grid check.** Repeating the same
parameters with 2-point subcell quadrature at $dx=0.025$ versus
$dx/2=0.0125$ and 20 distinct shuffled controls gives
**SEPARATED_IN_TESTED_PARAMETER_RANGE** for both standard and
mirror-symmetrized layouts. The worst refinement differences are
$0.000905$ dex (standard) and $0.004177$ dex (mirror), below the unchanged
$0.05$-dex gate; the worst unitarity residuals are
$1.8829\times10^{-12}$ and $2.8474\times10^{-12}$, respectively. The
periodic normalized distance/tolerance is $0.120655/0.00004158$ (standard)
and $0.149934/0.00005621$ (mirror). Across shuffled controls, distance
min/median/max is $0.037798/0.108149/0.160888$ (standard) and
$0.061711/0.133237/0.170657$ (mirror); all 20 in each layout exceed their
respective normalized refinement tolerances. The accepted shuffle seeds are
$0$--$8$, $10$--$13$, $16$--$19$, $21$, $24$, and $26$; rejected candidates
were seed 9 (the Fibonacci reversal) and seeds 14, 15, 20, 22, 23, and 25
(already-seen reversal classes).
This result is strictly a linear 1+1D effective-model transfer-matrix check,
not a physical gravitational-wave echo detection or a 4D/UV derivation.

## 6. Cross-Scale Validation Strategy

### Track A — Astrophysical black holes and soliton scattering

1. Use the periodic centered-mirror diagnostic in `simulation.py` to
   examine finite-$N$ Fibonacci-weighted sums, phase residuals and increment
   norms. It is not a dynamical derivation of the Binet parity hypothesis;
   investigate non-toy dynamics and convergence separately.
2. The `--mode emergence --sweep` surrogate compares imposed
   golden-ratio substitution and nonlinear dimer dynamics. Event-only
   matches are geometrically excluded; dense-sampled matches also occur in
   the uncoupled control and are accompanied by many extra peaks. In the
   $u_{\text{exact}}$ ruler the uncoupled zero-offset case has 22/42
   individual matches but only 1/41 adjacent pairs matching successive
   integers; repeated peaks around one knot do not show unit-spaced echoes.
   Some stronger-coupling counts are resolution-sensitive. This is not
   evidence of a physical echo mechanism; see
   [EXPLORATORY_NOTES.md](./EXPLORATORY_NOTES.md).
3. Expand LIGO/GWOSC catalog scans using preregistered Kerr scaling,
   out-of-source backgrounds, detector-quality flags and independent
   trials corrections. Preserve the distinction between soliton
   equilibrium physics and the exploratory echo-spacing hypothesis.
   Retain the existing `analysis/compare_gw150914.py`,
   `analysis/fibonacci_time_warp.py`, `analysis/injection_test.py`, and
   `analysis/catalog_scanner.py` pipeline comparisons as exploratory
   baselines, not as calibrated detections.
   The injection study projects each detector's complex warped Fourier
   spectrum onto the known warped template over $k_u\in[0.2,1.5]$, with
   inverse-PSD weights; the statistic is the sign-corrected real product of
   the two complex projections. Unlike weighting the same-bin cross-power
   by template power, this retains phase relationships between bins. The
   first 100 off-source windows estimate PSDs and veto thresholds; the
   held-out windows normalize each trial's score. A separate set of 500
   simulated null realizations repeats ringdown injection, fitting and all
   processing to calibrate the score, including finite-PSD variation;
   495 of 500 survived the veto.
   Both on-source and off-source windows use the same five-sigma veto.
   Each detector subtracts its ringdown anchored to its own arrival GPS
   before mapping onto $u_{\rm exact}$. In 200 paired evaluation trials per
   condition (seed 496), 10/200 null trials ($5.0\%$; 95% exact-binomial
   CI $[0.024234165472108552,0.09002753770135137]$) and 42/200 echo trials
   ($21.0\%$; 95% exact-binomial CI
   $[0.15573975672412832,0.27306870461379884]$) had empirical $p\le0.05$.
   This single seed hits the target 5.0% simulated null fraction; it does
   not demonstrate controlled false positives or establish unbiased
   sensitivity. Zero null and one echo evaluation trial failed the veto and
   are counted as non-detections.
   This simulated calibration does not establish exchangeability for
   catalog data. The statistic uses a known synthetic waveform and delay
   and was motivated by earlier injections; the small Gaussian-noise study
   is not a blind or preregistered calibration and does not establish
   detection significance or an unbiased sensitivity estimate.
4. The finite echo template has $\sigma=2\tau_{\text{Kerr}}$ and
   amplitudes proportional to $\gamma^n$. In the noiseless, bandpassed and
   warped template built by `analysis/injection_test.py`, about 46% of
   spectral power lies in $k_u\in[0.2,1)$, with its largest bin near
   $k_u=0.60$. This is a property of that finite injected waveform and
   processing, not an observational result or a universal prediction.
   The known waveform and delay, and choices made after prior injections,
   preclude treating these rates as blind-search sensitivity or significance.
   The optional odd/even template cross-projection contrast is inspired by
   $F_{-n}=(-1)^{n+1}F_n$, but neither demonstrates a negative-index
   partner nor derives the state symmetry needed for even-index
   cancellation. Optional emergence-profile amplitude and phase modulation
   is likewise a surrogate coupling, not a physical derivation; see the
   [injection method](README.md#synthetic-null-and-injection-validation).

   The separate `analysis/echo_spacing_benchmark.py` uses finite
   $T_\gamma$ trains and their analytic transforms, comparing Fibonacci
   arrivals with a linear-spacing control. For seed 496, 4,096 synthetic
   time slides span approximately 130.8 seconds and give a per-window
   probability resolution of $1/4097$. In the band
   $k_u\in[0.875,1.125]$, the noiseless spectral fractions are 0.3175
   (Fibonacci) and 0.2755 (linear). These are fixed-template,
   independent-Gaussian-noise simulations, not observational rates or
   evidence of an echo mechanism; see the versioned results for assumptions.

### Track C — Galactic rotation curves: validation and roadmap

1. The checked-in fitted Track C results use public SPARC Rotmod rotation
   curves (`source=sparc`): all 175 galaxies and 3,391 velocity measurements.
   The downloader tries
   the [Zenodo mirror](https://zenodo.org/records/16284118/files/Rotmod_LTG.zip?download=1)
   first. This sample is not held out; the checked-in zero-parameter CSV and
   plot use the Version 5 Fibonacci-time spiral-like prescription.
   `track_c_galaxies/galaxy_rotation_test.py` reads local files without
   network access; otherwise it fits deterministic synthetic $z=6,11$
   NFW-generated benchmarks, not observations. It uses an exact thin-disk
   potential for synthetic baryons by default and the supplied SPARC
   components for observed galaxies.
2. The default fits uncut and spiral soliton amplitude and core radius
   independently for each galaxy, with $R$ also fitted for the cutoff model.
   The spiral is compared only in per-galaxy smooth and ripple modes. The optional
   global fit shares $\Sigma_0$ across galaxies and fits one core radius
   per galaxy; the cutoff version additionally fits a shared $R/r_c$.
   NFW retains an independent velocity normalization and scale radius per
   galaxy. The optional velocity-squared ripple has
   $|\epsilon|\leq0.499$, fitted independently per galaxy or shared in
   global mode; smooth models remain in the comparison. The fixed SPARC
   stellar mass-to-light ratios are 0.5 for disks and 0.7 for bulges, and
   the gas template is used as supplied. The earlier total-mass normalization
   above is not enforced on fitted models. The separate `zero-param` mode
   uses the Version 5 velocity prescription above and compares it
   against independently fitted uncut/cutoff FVS and NFW models; it uses the
   supplied baryonic template and does not support a fitted ripple. Global
   differential evolution is capped at 40 iterations with population
   multiplier 4; sparse local refinement is capped at 200 evaluations for
   catalogs over 20 galaxies.
3. Report $\chi^2_{\rm red}$, AIC and BIC for each galaxy and the combined
   sample, counting every independently fitted parameter. These diagnostics
   assume independent Gaussian velocity errors with fixed variances and
   omit a common data-dependent likelihood constant. Compare only models
   fitted to the same data. For $N$ galaxies the global uncut and cutoff
   models have $N+1$ and $N+2$ parameters, with one additional shared
   ripple parameter; NFW has $2N$. Shared-fit per-galaxy reduced $\chi^2$
   and information criteria are left blank. The zero-parameter prediction
   uses $k=0$, so AIC and BIC equal $\chi^2$ and
   $\chi^2_{\rm red}=\chi^2/n$ when the prediction is valid. For the full
   catalog, independent uncut FVS gives $\chi^2=14715.43$, AIC $15415.43$
   ($k=350$) and beats NFW on raw $\chi^2$ in 137/175 galaxies; cutoff
   FVS with independent ripples gives $\chi^2=12764.78$, AIC $14164.78$
   ($k=700$) and wins in 153/175. NFW gives $\chi^2=20325.75$,
   AIC $21025.75$ ($k=350$). Global uncut FVS gives
   $\chi^2=104697.01$, AIC $105049.01$ ($k=176$); its shared-ripple
   counterpart gives $\chi^2=102595.78$, AIC $102949.78$ ($k=177$).
   CI reported global-search iteration and refinement limits for both FVS models;
   the global cutoff ratios are near their upper bound, and UGC01281
   required a core adjustment for physical predictions. These fits are not
   established global optima.

   The per-galaxy spiral comparison uses the same 175 galaxies and 3,391
   points. Wins count lower raw $\chi^2$ than NFW, without a parameter
   penalty:

   | Model | $k$ | $\chi^2$ | AIC | BIC | Wins vs NFW |
   | --- | ---: | ---: | ---: | ---: | ---: |
   | Spiral | 350 | 21263.77 | 21963.77 | 24108.88 | 126/175 |
   | Spiral + ripple | 525 | 15686.29 | 16736.29 | 19953.95 | 137/175 |
   | Uncut | 350 | 14715.43 | 15415.43 | 17560.54 | 137/175 |
   | NFW | 350 | 20325.75 | 21025.75 | 23170.86 | — |

   The smooth spiral beats smooth uncut on raw $\chi^2$ in 60/175 galaxies;
   the ripple spiral beats uncut with ripple in 70/175. The smooth spiral's
   combined fit is worse than both uncut and NFW, while the ripple spiral
   improves on NFW's aggregate metrics but is worse than uncut with ripple.
   The ripple adds one parameter per galaxy; the oscillatory objectives can
   have multiple minima and the searches do not prove global optimality.

   An exploratory period-control study profiles SPARC distance and
   inclination using their published Gaussian uncertainties, plus
   illustrative Gaussian stellar mass-to-light constraints. For 175 galaxies,
   the summed constrained scores are 7225.44 without a ripple, 6557.80
   for base $\varphi$, 6692.98 for $\sqrt2$, and 5993.76 for $2$.
   The $\varphi$ control has a lower per-galaxy score than $\sqrt2$ in
   91/175 galaxies, but lower than $2$ in only 67/175. Two galaxies
   (UGC06787 and UGC09133) contribute 482.58 of the 564.04 total-score
   advantage for $2$ over $\varphi$. This is an in-sample, non-preregistered
   analysis, not a significance test: the models retain $\varphi$ in the
   underlying spiral profile, the ripple amplitudes are fitted per galaxy,
   and nuisance constraints are profiled rather than marginalized. Search
   tolerance was unmet for 12, 23, 24 and 24 galaxy fits, respectively.
   UGC06787's fitted distance reaches its search bound; a stronger post-hoc
   search on four influential galaxies also found a worse local minimum for
   UGC09133's $\varphi$ fit despite meeting tolerance.
   For a nested general-base test, fit continuous $b>1$ in
   $\theta_b(r)=\ln(1+r/r_c)/\ln b$, with $b=\varphi,\sqrt2,2$ treated as
   fixed alternatives under identical nuisance priors and likelihoods.
   The score is not ordinary $\chi^2$, AIC or BIC. See the [README](README.md)
   and [per-galaxy results](results/track_c_ripple_controls.csv) for
   assumptions and limitations.

   The separate density-first experiment in Section 4 is run offline, for
   example, with
   `python3 track_c_galaxies/density_first_comparison.py --output-prefix /tmp/track_c_density_base_v2`.
   It leaves existing Track C CLI modes and CSVs unchanged and writes
   versioned outputs to
   `results/track_c_density_base_v1_per_galaxy.csv` and
   `results/track_c_density_base_v1_summary.json`. Its deterministic
   within-galaxy radial-rank split holds out every fifth ordered radius; it
   reports full-sample fit metrics, holdout scores, and leave-one-galaxy-out
   score contributions at the full-fit parameters (not refitted omissions).
   The summary applies the base-$\varphi$ falsification rule and separately
   marks whether UGC06787, UGC09133 and UGC02953 are present. Its continuous
   base interval is a local linearized, likelihood-based Wald interval, not a
   Bayesian credible interval. In the current no-SPARC run, deterministic
   fallback data provide only two synthetic NFW-generated curves (60 points,
   48 training and 12 held-out). The continuous-base interval is
   $[1.689474804321687,1.8656366783007245]$, which does not overlap $2$;
   however its held-out $\chi^2=20.364813551760488$ exceeds both the NFW
   score $4.4452879989055775\times10^{-26}$ and the unmodulated cutoff score
   $15.931884083256055$. The automated rule therefore rejects the
   base-$\varphi$ claim for this synthetic check. These deliberately
   NFW-generated fallback curves are not observational evidence.

   The optional `--galaxy-holdout` mode separately learns the shared base
   from a deterministic set of training galaxies, calibrates nuisance
   parameters on a subset of each held-out galaxy's radii, and scores its
   remaining radii. It refits the shared base after each galaxy is omitted
   to report influence on that base. Four-point curves stay in training
   because they cannot supply four calibration points plus a holdout. The
   reported Wald interval and raw-score flag are exploratory and do not
   implement the preregistered trials-corrected credible-interval rule.

   Version 5 uses the Fibonacci-time spiral prescription and positivity
   correction in Section 4, with no free parameters. The correction applies
   at two points: UGC01281 at 0.08 and 0.23 kpc, where uncorrected total
   $v^2$ is $-15.44$ and $-11.77\,({\rm km/s})^2$, respectively. The
   full-catalog comparison is:

   | Model | $k$ | $\chi^2$ | $\chi^2_{\rm red}$ | AIC | BIC | Lower $\chi^2$ than NFW |
   | --- | ---: | ---: | ---: | ---: | ---: | ---: |
   | Zero-parameter V5 | 0 | 636717.67 | 187.77 | 636717.67 | 636717.67 | 3/175 |
   | NFW | 350 | 20325.75 | 6.68 | 21025.75 | 23170.86 | — |

   See the [README](README.md) for all modes, BIC values,
   win counts, plots and full-precision CSV links. These exploratory
   comparisons are not evidence for a dark-matter replacement or a physical
   soliton.
4. Roadmap, with decisions and scoring fixed before examining outcomes:
   (i) assess Version 5 residuals and validate the
   shared-$\Sigma_0$ fit on independent data; the shared scaling was fitted
   on this sample.
   (ii) Develop Version 6 around the quantized resonance plateau hypothesis
   in Section 4. Specify and preregister a deterministic $B\mapsto n$
   rule, including thresholds and edge cases, using fixed universal inputs
   rather than per-galaxy or sample-tuned parameters. The resulting
   prescription must retain $k=0$ and be compared with unchanged Version 5
   and standard halo baselines on held-out low-surface-brightness galaxies,
   with baryonic and observational uncertainties included. It is not yet
   implemented or shown to improve the dwarf-galaxy over-prediction; the
   checked-in Version 5 tables remain unchanged. The suggested
   $\Omega_m/\Omega_\Lambda\approx0.4$ regime is a hypothesis, not a
   measured or derived surface density: the dimensional mapping to
   $\Sigma_0$ and its uncertainty must be specified independently before
   fitting, and the added term must be compared with the same standard
   baselines. (iii) Define and test an instantaneous flat-rotation-plateau
   observable in high-redshift ($z>10$) JWST galaxy kinematics, including
   selection, beam-smearing and baryonic uncertainties, against preregistered
   alternatives. This is a proposed test, not an existing result or
   established prediction. CI caches the full SPARC data and downloads the
   archive when the cache is incomplete, failing if the required 175 files
   cannot be obtained; local runs without SPARC files use synthetic data.

These spacetime and spectral formulas are exploratory phenomenological
hypotheses, not established derivations or detections. Independent empirical
verification and preregistered statistical comparison against standard
relativistic, astrophysical and halo-dynamical alternatives are required
across Tracks A and C.

**Held-out base-$\varphi$ falsification rule:** On held-out data, reject the
claim if the uncertainty interval for continuous $b$ overlaps a competing
base such as $b=2$, or if the preregistered held-out comparison fails to
improve over the relevant NFW and periodic-echo baselines after trials
correction. For the density-first Track C comparison, the summary applies
the analogous test against both NFW and unmodulated $\rho_{\rm cut}$; the
continuous-base model must beat both, and its reported Wald interval is not
a Bayesian credible interval.
