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

The exploratory **Fibonacci-time postulate** is that selected physical
recurrence or arrival times may be organized by

$$t_n = F_n \tau_0,$$

rather than by a uniformly spaced sequence $t_n=n\tau_0$. Here $\tau_0$ is
the system's characteristic timescale; this postulate concerns a proposed
structure in recurrences, not a replacement of coordinate time in
established dynamical laws. Since $F_n\sim\varphi^n/\sqrt{5}$ at large $n$,
successive distinct Fibonacci times approach a ratio of $\varphi$. A
candidate cross-scale principle is therefore **discrete scale covariance**:
changing $\tau_0$ by $\varphi^k$ approximately shifts the large-$n$
hierarchy by $k$ levels, not the exact finite-index Fibonacci sequence.
It is not continuous scale invariance, and by itself does not establish a
new fundamental clock.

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

To model physical signals rather than idealized mathematical impulses, the discrete Dirac delta comb is regularized into a **Gaussian Smooth Envelope**:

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
  $$T_{\text{Fib\_fold}}(t) = T_{\text{Fib}}\left(\{\varphi \cdot t\}\right)$$
  where $\{x\} = x - \lfloor x \rfloor$ denotes the fractional part, mapping unbounded coordinate time onto a bounded compact domain $[0, 1)$.

`compute_t_fib_smooth` uses a finite number $N$ of terms, and
`compute_t_fib_fold` applies that same finite sum to the folded coordinate.
The fractional part above is dimensionally meaningful only if $t$ is
already dimensionless. With dimensionful time, a possible corrected toy
coordinate is $\tau_0\{\varphi t/\tau_0\}$. This coordinate repeats after
$\tau_0/\varphi$ and is generally discontinuous at the wrap; bounded
coordinates do not imply bounded curvature or remove a singularity.
The current implementation is unchanged and does not implement this
dimensionful correction.

### A finite-area envelope (proposed alternative)

For $\tau_0,\sigma>0$ and $0<q<1$, consider

$$
T_q(t)=\sum_{n=1}^{\infty}q^n
\exp\left[-\frac{(t-F_n\tau_0)^2}{\sigma^2}\right].
$$

For example, $q=\varphi^{-1}$ is a golden-ratio choice, not a derived
physical damping law. Each term is at most $q^n$, so the series converges
uniformly and $0\le T_q(t)\le q/(1-q)$. Since its terms are nonnegative,
integrating over the whole real line gives

$$
\int_{-\infty}^{\infty}T_q(t)\,dt
=\sqrt{\pi}\sigma\frac{q}{1-q}<\infty,\qquad
\sup_t|T_q(t)-T_{q,N}(t)|\le\frac{q^{N+1}}{1-q}.
$$

Here $T_{q,N}$ is the sum through $N$. The original *undamped* infinite
envelope is also finite at each fixed $t$: eventually $F_n$ grows
exponentially, so its Gaussian terms are summable. But its integral over
the real line is infinite, since every nonnegative pulse has the same
positive area. Finite area is a mathematical property of the envelope,
not by itself a gravitational-energy calculation. The weighted alternative
does not replace the existing undamped `compute_t_fib_smooth`; the echo
waveform already uses the independently chosen damping factor $\gamma^n$.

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

This strictly increasing ruler maps $t_k$ to $k$, giving exactly one unit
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

For comparison with frequency-domain features, an independent
phenomenological cosine series is proposed:

$$\Psi_\varphi(\omega) = \sum_{m=1}^{\infty} \varphi^{-am} \cos\left(\varphi^m \omega \tau_0 + \theta_m\right)$$

This is not an established Fourier transform of the Gaussian envelope.
The undamped infinite envelope is not integrable on the real line, so an
ordinary Fourier integral cannot be assumed; alternative generalized
transform definitions would require separate justification. The real
cosine series can also take negative values, so it is not automatically
a nonnegative PSD. `compute_spectral_density` evaluates a finite version
of this series; it does not calculate the Fourier transform of
`compute_t_fib_smooth`.

For the finite-area alternative $T_q$ above, the ordinary two-sided Fourier
transform can instead be derived exactly using
$\widehat T_q(\omega)=\int_{\mathbb R}T_q(t)e^{-i\omega t}\,dt$:

$$
\widehat T_q(\omega)=\sqrt{\pi}\sigma e^{-\sigma^2\omega^2/4}
\sum_{n=1}^{\infty}q^n e^{-i\omega F_n\tau_0}.
$$

The interchange of sum and integral is justified by
$\sum_n\|q^n e^{-(t-F_n\tau_0)^2/\sigma^2}\|_1<\infty$.
This transform is distinct from the cosine ansatz. Its squared magnitude
is a finite-signal energy spectrum under the stated convention, not
automatically an observational noise PSD. Predicting a detector PSD
requires a stochastic signal/noise model and normalization.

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

### Cross-scale resonance hypothesis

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

The dependence on frequency and characteristic time also gives the exact
identity, for the same phase sequence,

$$
\Psi_{\varphi;\varphi^k\tau_0}(\omega)
=\Psi_{\varphi;\tau_0}(\varphi^k\omega).
$$

An additional amplitude factor $\varphi^{ak}$ is not implied by this
identity. A separate self-affinity claim at fixed $\tau_0$ needs an
explicit phase rule and bounds on the omitted low-harmonic terms in the
reindexed sum above. The ansatz alone does not establish such a scaling law.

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
collisionless dark matter. The earlier Version 5 used a zero-free-parameter
phenomenological spiral-like prescription, not a dynamical wave solution,
with the single scale $v_{\rm floor}=c\varphi^{-17}$; its fixed
normalization was associated with severe over-prediction in low-mass dwarfs.
Version 6 replaces that scale with a continuous two-mode interpolation:

$$
B=\max_r |v_{\rm baryon}^2(r)|,\quad
r_{\rm char}=\operatorname*{arg\,max}_r |v_{\rm baryon}^2(r)|,\quad
B_{\rm safe}=\max(B,10^{-12}\,({\rm km\,s^{-1}})^2),\quad
x_b=\log_\varphi\!\left(\frac{c}{\sqrt{B_{\rm safe}}}\right),\quad
x=\frac{n_{\rm vac}+x_b}{2},\quad n_{\rm vac}=17,\quad
n=\lfloor x\rfloor,\quad\delta=x-n,
$$
$$
w(\delta)=
\frac{\delta^\varphi}{\delta^\varphi+(1-\delta)^\varphi\varphi^{-1}},
\qquad
v_n=c\varphi^{-n},\quad v_{n+1}=c\varphi^{-(n+1)},
$$
$$
v_{\rm mode}^2=v_n^2[1-w(\delta)]+v_{n+1}^2w(\delta),\qquad
v_{\rm sol,0}^2=v_{\rm mode}^2
\frac{B}{B+\eta_{\rm geom}v_{\rm mode}^2},
$$
$$
\theta_\varphi(r)=\frac{\ln(1+r/r_{\rm char})}{\ln\varphi},\qquad
h(r)=\eta_{\rm geom}|v_{\rm baryon}^2(r)|
+v_{\rm sol,0}^2\left[1-\frac{\sin\theta_\varphi(r)}{\theta_\varphi(r)}\right],
$$
$$
v_{\rm halo}^2(r)=\max\!\left(h(r),-v_{\rm baryon}^2(r)\right),\qquad
\eta_{\rm geom}=\frac{212}{248\varphi},\qquad
\varphi=\frac{1+\sqrt{5}}{2}.
$$

Here $c=299792.458\,{\rm km\,s^{-1}}$, $\delta\in[0,1)$, and
$B_{\rm safe}$ only regularizes the logarithm when the sampled baryonic
template is zero or extremely small; the amplitude still uses the measured
$B$. The continuous index is the logarithmic midpoint between the
fundamental vacuum mode $v_{\rm floor}=c\varphi^{-17}$ and the baryonic
potential mode $x_b$; its geometric-mean coupling is intended to encode a
Baryonic Tully-Fisher-like $v\propto B^{1/4}$ scaling, not derived from
galaxy dynamics. The weight extends continuously to $w(0)=0$ and $w(1)=1$;
it is monotone, and its half-weight point is
$\delta=(1+\varphi^{1/\varphi})^{-1}\simeq0.426$, not $1/2$. This gives a
smooth, asymmetric transition between adjacent golden-ratio modes, an
ansatz for a smoothed Devil's staircase. The baryonic scale determines the
phase index deterministically; no galaxy-specific quantity is fitted and
$k=0$. $B$ and $r_{\rm char}$ come from the sampled template (ties use the
first occurrence). If the peak radius is zero, use the smallest positive
sampled radius, or 1 kpc if none exists. The profile uses the Taylor limit
$1-\sin\theta/\theta\simeq\theta^2/6$ near $\theta=0$. The framework
motivates a spiral-like standing-wave interpretation: its proposed
Fibonacci-time recurrence motivates the logarithmic phase, and
$1+r/r_{\rm char}\mapsto\varphi(1+r/r_{\rm char})$ advances that phase by
one. This is a hypothesis, not a derivation from field equations or an
empirically established spacetime recurrence. The stated sinc-shaped
profile is continuous with oscillations damped by $1/\theta$; it is not
literally non-smooth. Neither the resonance modes nor their asymmetric
coupling are derived from a soliton field equation or established by a
calibrated detection.

The expression $h(r)$ alone can give negative total $v^2$ for signed
baryonic templates. The maximum in $v_{\rm halo}^2$ adds only the minimum
halo contribution needed to enforce nonnegative total $v^2$. The same
positivity correction is used by Version 6. As $r\to\infty$, the soliton
term tends to $v_{\rm sol,0}^2$; this does not guarantee a monotonic total
curve at finite radii. All constants are fixed, not fitted; the
prescription has $k=0$ and depends on supplied baryonic templates and fixed
stellar mass-to-light ratios. It remains a phenomenological ansatz, not an
independently validated consequence of Fibonacci-time dynamics.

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
The Version 6 positivity correction prevents negative predicted total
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
velocity limit. Neither the ripple nor the smooth profile is derived from
the field equations; a consistent positive-density field solution and its
stability remain to be established. Compare both against SPARC, JWST
high-$z$ data and standard halo models with uncertainties and selection
effects accounted for.

### Spiral vortex core and log-periodic ridges

As an exploratory standing-wave analogy, Track C also fits the spherical
`fvs_spiral` profile

$$
\theta_\varphi(r)=\frac{\ln(1+r/r_c)}{\ln\varphi},\qquad
v_{\rm spiral}^2(r)=v_{\rm sol,\infty}^2
\left[1-\frac{\sin\theta_\varphi(r)}{\theta_\varphi(r)}\right].
$$

The subtraction models phase cancellation at the center: for
$\theta_\varphi\ll1$, the bracket tends to $\theta_\varphi^2/6$, and
$\theta_\varphi\sim r/(r_c\ln\varphi)$ as $r\to0$. At large radius,
$\theta_\varphi$ grows logarithmically and $\sin\theta_\varphi/
\theta_\varphi\to0$, so the smooth halo approaches
$v_{\rm sol,\infty}^2$ with slowly varying oscillations rather than a phase
that grows linearly with radius. In ripple mode the separate factor
$1+\epsilon\sin[2\pi\log_\varphi(r/r_c)]$ adds $\varphi$-spaced ridges in
log radius. The profile is spherical despite the vortex name and is not
derived from a vortex field equation, nor does it demonstrate actual spiral
structure or stability. Its uncut idealization has divergent total mass;
the ripple may not imply a positive density.

### Finite-mass halo alternative

One explicitly finite-mass phenomenological alternative introduces an
outer scale $R>0$:

$$
\rho_{\rm cut}(r)=
\frac{v_{\rm sol,\infty}^2}
{4\pi G(r^2+r_c^2)(1+r^2/R^2)},\qquad
M_{\rm cut}(r)=4\pi\int_0^r s^2\rho_{\rm cut}(s)\,ds.
$$

For $r_c>0$, the density is finite at the origin and falls as $r^{-4}$
at large radius. Direct integration yields

$$
M_{\rm cut}(\infty)
=\frac{\pi v_{\rm sol,\infty}^2 R^2}{2G(R+r_c)}<\infty,
\qquad
v_{\rm cut}^2(r)=v_{\rm baryon}^2(r)+\frac{G M_{\rm cut}(r)}{r}.
$$

Track C fits $R$ separately for each galaxy in addition to the amplitude
and $r_c$. When $R\gg r_c$,
the halo can approximate the previous flat-curve profile over an
intermediate range $r_c\ll r\ll R$. For finite total baryonic mass,
$v_{\rm cut}\to0$ as $r\to\infty$: finite mass and a strictly nonzero
asymptotic circular speed cannot both hold in this isolated Newtonian
model. The outer scale $R$ is a phenomenological fit parameter, not a
solution of the field equations; a fit may hit its search bound when the
observations do not constrain the cutoff.

**Mass-window coupling (testable geometric-resonance hypothesis):** Let $R_{\text{sol}}$ denote a characteristic radius of a specified solitonic core (for example, a radius enclosing a fixed fraction of its mass) or a model-derived critical stability scale. A proposed enhancement in coupling would occur when this scale is geometrically comparable to the merger remnant's Kerr scale,
$r_+=\frac{GM_{\rm det}}{c^2}(1+\sqrt{1-\chi^2})$, for example when $r_+/R_{\text{sol}}\sim\kappa$ with a model-dependent order-unity factor $\kappa$. This is a geometric resonance hypothesis, not a derived matching condition; $R_{\text{sol}}$ can itself depend on field parameters and the core state. It could select a mass window for efficient coupling, rather than imply equal echo strength at all masses. It could motivate testing whether candidate excesses around detector-frame remnant masses of roughly $54$--$62\,M_\odot$ are stronger than for ultra-massive remnants such as GW190521. The present eight-event diagnostic does not establish this trend: it uses point estimates, small and selected samples, and uncalibrated empirical statistics. A quantitative prediction requires specifying the soliton field model, core scale, coupling and reflection response in advance, then testing a larger independent catalog with uncertainties and trials accounted for.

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
   processing to calibrate the score, including finite-PSD variation.
   Both on-source and off-source windows use the same five-sigma veto.
   In 200 paired evaluation trials per condition (seed 496), 16 null trials
   ($8.0\%,\,95\%\ \mathrm{CI}=[4.6\%,12.7\%]$) and 48 echo trials
   ($24.0\%,\,95\%\ \mathrm{CI}=[18.3\%,30.5\%]$) had empirical $p\le0.05$.
   The observed null fraction exceeds the target 5%; it does not demonstrate
   controlled false positives. Four null and three echo evaluation trials
   failed the veto and are counted as non-detections.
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

### Track C — Galactic rotation curves: validation and roadmap

1. The checked-in fitted Track C results use public SPARC Rotmod rotation
   curves (`source=sparc`): all 175 galaxies and 3,391 velocity measurements.
   The downloader tries
   the [Zenodo mirror](https://zenodo.org/records/16284118/files/Rotmod_LTG.zip?download=1)
   first, then a pinned GitHub mirror with a checksum-verified correction
   for NGC0891 if the archive is unavailable. This sample is not held out;
   the checked-in zero-parameter CSV and plot use the Version 6
   Fibonacci-time two-mode prescription.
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
   uses the Version 6 velocity prescription above and compares it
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
   The score is not ordinary $\chi^2$, AIC or BIC. See the [README](README.md)
   and [per-galaxy results](results/track_c_ripple_controls.csv) for
   assumptions and limitations.

   Version 6 uses the continuous asymmetric two-mode superposition and
   positivity correction in Section 4, with no free parameters. The
   full-catalog comparison is:

   | Model | $k$ | $\chi^2$ | $\chi^2_{\rm red}$ | AIC | BIC | Lower $\chi^2$ than NFW |
   | --- | ---: | ---: | ---: | ---: | ---: | ---: |
   | Zero-parameter V5 baseline | 0 | 636717.67 | 187.77 | 636717.67 | 636717.67 | 3/175 |
   | Zero-parameter V6 | 0 | 568603.76 | 167.68 | 568603.76 | 568603.76 | 2/175 |
   | NFW | 350 | 20325.75 | 6.68 | 21025.75 | 23170.86 | — |

   With the logarithmic midpoint index, the Version 6 aggregate $\chi^2$
   is 10.70% lower than the Version 5 baseline (636717.67), but its raw
   per-galaxy $\chi^2$ is lower than NFW in 2/175 galaxies, versus 3/175
   for Version 5. This in-sample aggregate change is not held-out
   improvement or independent validation, evidence for a dark-matter
   replacement, or proof of a physical soliton. See the [README](README.md)
   for full-precision CSV links and benchmark limitations.
4. Roadmap, with decisions and scoring fixed before examining outcomes:
   (i) assess Version 5 residuals and validate the
   shared-$\Sigma_0$ fit on independent data; the shared scaling was fitted
   on this sample.
   (ii) Test the Version 6 two-mode hypothesis in Section 4 on genuinely
   held-out low-surface-brightness galaxies, with a preregistered comparison
   against Version 5 and standard halo baselines and with baryonic and
   observational uncertainties included. Its current deterministic
   $B\mapsto(n,\delta)$ rule is fixed and retains $k=0$, but the in-sample
   SPARC benchmark is lower in aggregate $\chi^2$ than Version 5 but has
   fewer per-galaxy wins over NFW; it cannot establish predictive
   improvement. The suggested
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
