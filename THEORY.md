# FTF-BH: Toward a Unified Scale-Covariant Fibonacci-Time Theory

This document outlines the core mathematical framework selected and refined for the **Fibonacci-Time Black Hole (FTF-BH)** proposal. These equations are structured to bridge theoretical postulates with observable astrophysical signals (such as Gravitational Wave Echoes and Quasi-Periodic Oscillations).

> **Note:** This formulation is a work in progress. It isolates the spacetime and spectral dynamics from the broader algebraic notes to establish testable physical definitions.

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
changing $\tau_0$ by $\varphi^k$ shifts the scale hierarchy by $k$ levels.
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
show that time-domain geometry generates solitons or accounts for dark
matter, and it does not rule out particle dark matter. These are hypotheses
to test against competing models, not established consequences of the
Fibonacci sequence.

---

## 2. Fibonacci Time & Smooth Envelope (Time Domain)

To model physical signals rather than idealized mathematical impulses, the discrete Dirac delta comb is regularized into a **Gaussian Smooth Envelope**:

$$T_{\text{Fib}}(t) = \sum_{n=1}^{\infty} \exp\left( - \frac{(t - F_n \tau_0)^2}{\sigma^2} \right)$$

* **Physical Interpretation:** Represents a quasi-periodic train of wave packets (e.g., post-merger gravitational wave echoes) spaced by Fibonacci intervals.
* **Parameters:**
  * $\sigma$: Pulse width parameter. A Dirac delta train is obtained in the
    $\sigma\to 0$ limit only after normalizing each Gaussian by
    $1/(\sqrt{\pi}\sigma)$; the unnormalized pulses have vanishing area.
* **Folded Time Coordinate:**
  $$T_{\text{Fib\_fold}}(t) = T_{\text{Fib}}\left(\{\varphi \cdot t\}\right)$$
  where $\{x\} = x - \lfloor x \rfloor$ denotes the fractional part, mapping unbounded coordinate time onto a bounded compact domain $[0, 1)$.

`compute_t_fib_smooth` uses a finite number $N$ of terms, and
`compute_t_fib_fold` applies that same finite sum to the folded coordinate.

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

## 3. Mirror Symmetry & Anti-Cascade Condition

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

### Integral Conservation (Anti-Cascade Law)
For a system in equilibrium across the boundary, the net flux vanishes over the symmetric domain:

$$\int_{-\infty}^{\infty} \left[ S(x) + M S(x) \right] dx = 0 \implies S(-x) - S(x) = C$$

This proposed implication is not established by the integral condition
alone, and the integral requires convergence or regularization. The
simulation and GW150914 scripts do not implement this mirror model.

---

## 4. Spectral Density (Frequency Domain)

To compare the model against observational power spectral density (PSD) data, the time-domain signal is transformed via a self-similar **Fibonacci Spectral Density** $\Psi_\varphi(\omega)$:

$$T_{\text{Fib}}(t) = \int_{0}^{\infty} \Psi_\varphi(\omega) e^{-i\omega t} \, d\omega$$

where the spectral distribution is modeled as:

$$\Psi_\varphi(\omega) = \sum_{m=1}^{\infty} \varphi^{-am} \cos\left(\varphi^m \omega \tau_0 + \theta_m\right)$$

The displayed Fourier relationship is a proposed ansatz, not an established
transform pair for the Gaussian envelope. `compute_spectral_density`
evaluates a finite version of the cosine series; it does not calculate the
Fourier transform of `compute_t_fib_smooth`.

* **Physical Interpretation:** Because $\varphi$ is irrational, $\Psi_\varphi(\omega)$ is quasi-periodic rather than strictly periodic. As a phenomenological model, its self-similar peaks can represent internal breather modes (quasi-periodic oscillatory states) of a perturbed soliton together with repeated, phase-dependent scattering through a non-uniform solitonic medium. Such internal modes and breather oscillations occur in some nonlinear-wave models, but their existence and spectra depend on the governing field equations and the soliton's stability; they are not universal properties of gravitational cores. The cosine series is not derived from a soliton solution, and neither its spectral scaling nor Fibonacci-spaced echo arrivals are established by soliton physics. Whether these features prevent resonance runaway or correspond to observable QPOs remains a testable, exploratory hypothesis.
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

With a phase-covariant harmonic reindexing, the intended approximate
self-affinity can be expressed as

$$
\Psi_{\varphi;\varphi^k\tau_0}(\omega)
\sim \varphi^{ak}\Psi_{\varphi;\tau_0}(\varphi^k\omega).
$$

Here $\sim$ denotes a proposed scaling relation, not an identity of the
displayed one-sided series: exact equality would require compatible phase
reindexing and treatment of the omitted low harmonics. This is **discrete
self-affinity**, an anisotropic scaling in which frequency is rescaled by
$\varphi^k$ while spectral amplitude is rescaled by $\varphi^{ak}$; it is
not isotropic self-similarity.

In some quasiperiodic wave systems, interference and mode locking associated
with an irrational frequency ratio can produce fractal spectral gaps
(as in Hofstadter-type spectra) or staircase-like plateaus in response
quantities (devil's-staircase behavior). By analogy, a Fibonacci-time wave
medium might yield fragmented resonance bands or discrete energy-transfer
plateaus without requiring each feature to be a fundamental particle state.
Such a **quasiperiodic energy staircase** could be tested for discrete
nuclear-recoil resonances in laboratory detectors or discrete characteristic
core scales in astrophysical systems. These structures are model-dependent:
the present ansatz does not derive gaps, plateaus, quantized energies, or a
particle-free explanation of dark matter.

Fractal spectra and staircase structures are established in particular
condensed-matter quasiperiodic models; their emergence from spacetime or
gravitational-wave dynamics is an exploratory hypothesis requiring
mathematical derivation and independent empirical tests.

* **Astrophysical regime:** Taking $\tau_0$ to be of order
  $\tau_{\text{Kerr}}$ motivates tests for solitonic cores around
  horizonless remnants and Fibonacci-spaced post-merger gravitational-wave
  echoes in LIGO/GWOSC strain data. Neither the core nor the echo pattern is
  established by this spectral ansatz.
* **Quantum/nuclear regime:** For a separately specified nuclear or atomic
  timescale $\tau_0$, the model could be tested for spectral features at
  angular frequencies $\omega$ that correspond to energy transfers
  $E=\hbar\omega$. The formula for $\Psi_\varphi$ alone does not predict
  discrete recoil energies or a 248 keV feature: a detector-level prediction
  requires deriving the response spectrum, fixing $\tau_0$ and all
  couplings in advance, and folding the predicted signal through the target
  and detector response. LUX-ZEPLIN's [high-energy nuclear-recoil
  search](https://link.aps.org/doi/10.1103/zh6b-1771) reported one
  candidate event at $248\pm23_{\rm stat}\pm23_{\rm sys}$ keV$_{\rm nr}$;
  that single event is not an established narrow excess or evidence for
  either a particle or a Fibonacci-time explanation. Any proposed
  non-particle interpretation is speculative and must be compared with
  particle and background hypotheses using independent data.

---

## 5. Cross-Scale Solitonic Manifestations and Interior Core Dynamics

The unified proposal is that a common recurrence/spectral ansatz might be
tested at different scales by changing $\tau_0$, while the field dynamics
and detector coupling are specified for each regime. This is a research
hypothesis, not a demonstrated unification: rescaling a parameter in
$\Psi_\varphi$ does not itself derive either a gravitational soliton or a
nuclear recoil spectrum. The astrophysical and quantum/laboratory
applications require independent models and falsification tests.

The conjectural discrete interior map is replaced here by a
field-equilibrium description. As one illustrative non-relativistic model,
a stationary self-gravitating condensate with contact self-interaction can
be described in units $\hbar=c=1$ by the Gross--Pitaevskii--Poisson system:

$$\psi(\mathbf{x},t)=e^{-i\mu t}\psi_0(\mathbf{x}),\qquad
\left[-\frac{\nabla^2}{2m}+m\Phi+g|\psi_0|^2\right]\psi_0=\mu\psi_0,\qquad
\nabla^2\Phi=4\pi Gm|\psi_0|^2.$$

Here $\psi_0$ is the stationary wave profile, $m$ is the field mass, $\mu$ is the chemical potential, $g$ is the nonlinear contact-coupling parameter, and $\Phi$ is the gravitational potential. With $|\psi_0|^2$ interpreted as number density, the source $m|\psi_0|^2$ is the mass density. The gradient term supplies dispersive (wave) pressure, while the self-interaction and gravitational terms modify the balance. A localized equilibrium requires appropriate finite-norm and asymptotic boundary conditions. Relativistic regimes require a nonlinear Klein--Gordon or other relativistic field model rather than this non-relativistic approximation.

**Solitonic-core interpretation:** In nonlinear field theories, localized stationary solitonic profiles can exist when gradient/dispersion effects and nonlinear interactions balance self-attraction. This is established model-dependent equilibrium physics, not a universal guarantee: the existence, stability, size, and response of a solution depend on the field equation and its parameters, and some solutions are unstable to collapse or dispersion. The equations above illustrate a possible equilibrium; they do not establish that a stable soliton forms in a merger remnant or that it replaces a singular interior in astrophysical black holes.

**Breather modes and perturbations:** Some stable nonlinear solitons support internal oscillatory or breather modes when perturbed. Their frequencies, damping, and coupling to exterior gravitational waves must be computed for the chosen model. Fibonacci-spaced echo arrivals do not follow from equilibrium or breather physics; the proposal that post-merger soliton perturbations generate such arrivals is exploratory and requires direct dynamical simulations and observational tests.

**Target-mass discrete resonant ladder (exploratory Track B prediction):**
One phenomenological scaling ansatz links the electron rest energy,
$m_ec^2=510.999\ {\rm keV}$, the target mass number $A$, and the Xenon-131
reference:

$$
E_{\rm recoil}(A)
=\frac{m_ec^2}{\varphi^{3/2}}\frac{A}{131}.
$$

The proposed values are approximately
$248.28$ keV$_{\rm nr}$ for Xenon-131, $140.25$ keV$_{\rm nr}$ for
Germanium-74, and $75.81$ keV$_{\rm nr}$ for Argon-40. These
benchmarks are discrete, target-mass-dependent resonance scales. They should
not be interpreted as derivations of nuclear-recoil kinematics or as
predictions of fixed WIMP masses. Standard WIMP scattering generally yields
continuous recoil spectra controlled by target mass, dark-matter mass,
velocity distribution and interaction form factors. The ladder instead
requires a specified FVS interaction and detector response model, and must
be rejected or constrained against continuous particle and background
models using the same exposure and efficiency.

**Sidereal diurnal phase-locking (exploratory Track B signature):**
The stationary-lattice hypothesis predicts event-rate modulation in local
sidereal time rather than in a 24-hour solar period,

$$
A_{\rm sidereal}(t)
=A_0\left[1+\kappa
\cos\left(\frac{2\pi(t_{\rm sidereal}-t_0)}
{23.9344\ {\rm hours}}\right)\right],
$$

where $t_{\rm sidereal}$ is sidereal time and $\kappa$ is a fitted modulation
amplitude. A stationary galactic soliton structure would phase-lock to
sidereal orientation, whereas an isotropic halo has no such terrestrial
phase preference. Real detectors can produce sidereal-aligned systematics,
so the signature requires geometric corrections, a joint solar/sidereal
periodogram, and independent replication; $23.9344$ hours should not be
used to discard the annual modulation or a non-sidereal background.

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
v_{\rm FVS}^2(r)=\frac{G M_{\rm baryon}(r)}{r}
+v_{\rm sol,\infty}^2
\left(1-\frac{r_c}{r}\arctan\frac{r}{r_c}\right),
\qquad
v_{\rm sol,\infty}^2=\eta_{\rm geom}\frac{G M_{\rm baryon,tot}}{r_d}.
$$

Here $r_c>0$ is a core radius and $r_d$ a baryonic disk scale. For finite
$M_{\rm baryon,tot}$, the smooth curve tends to $v_{\rm sol,\infty}$ as
$r\to\infty$. This infinite-radius idealization has divergent total soliton
mass and needs an outer cutoff or cosmological completion in a physical
model. The field profile, core radius and baryonic coupling are assumptions,
not derived consequences of Fibonacci time or proof that particle dark matter
is unnecessary.

An optional phenomenological ripple multiplies the soliton contribution to
$v^2$ by $1+\epsilon\sin[2\pi\log_\varphi(r/r_c)]$, with small
$|\epsilon|<1$. Its phase repeats under $r\mapsto\varphi r$, but an
undamped nonzero ripple oscillates indefinitely and does not have a strict
velocity limit. Neither the ripple nor the smooth profile is derived from
the field equations; a consistent positive-density field solution and its
stability remain to be established. Compare both against SPARC, JWST
high-$z$ data and particle-halo models with uncertainties and selection
effects accounted for.

**Mass-window coupling (testable geometric-resonance hypothesis):** Let $R_{\text{sol}}$ denote a characteristic radius of a specified solitonic core (for example, a radius enclosing a fixed fraction of its mass) or a model-derived critical stability scale. A proposed enhancement in coupling would occur when this scale is geometrically comparable to the merger remnant's Kerr scale,
$r_+=\frac{GM_{\rm det}}{c^2}(1+\sqrt{1-\chi^2})$, for example when $r_+/R_{\text{sol}}\sim\kappa$ with a model-dependent order-unity factor $\kappa$. This is a geometric resonance hypothesis, not a derived matching condition; $R_{\text{sol}}$ can itself depend on field parameters and the core state. It could select a mass window for efficient coupling, rather than imply equal echo strength at all masses. It could motivate testing whether candidate excesses around detector-frame remnant masses of roughly $54$--$62\,M_\odot$ are stronger than for ultra-massive remnants such as GW190521. The present eight-event diagnostic does not establish this trend: it uses point estimates, small and selected samples, and uncalibrated empirical statistics. A quantitative prediction requires specifying the soliton field model, core scale, coupling and reflection response in advance, then testing a larger independent catalog with uncertainties and trials accounted for.

---

## 6. Cross-Scale Validation Strategy

### Track A — Astrophysical black holes and soliton scattering

1. Extend `simulation.py` with Binet parity-cancellation diagnostics,
   including finite-$N$ sums of $(I+M)\Psi_n$, phase residuals and
   convergence/failure statistics.
2. Run 1D and 3D nonlinear wave-scattering simulations off specified
   solitonic profiles. Measure reflection/transmission coefficients,
   breather spectra, damping and whether any echo sequence is genuinely
   Fibonacci-spaced.
3. Expand LIGO/GWOSC catalog scans using preregistered Kerr scaling,
   out-of-source backgrounds, detector-quality flags and independent
   trials corrections. Preserve the distinction between soliton
   equilibrium physics and the exploratory echo-spacing hypothesis.
   Retain the existing `analysis/compare_gw150914.py`,
   `analysis/fibonacci_time_warp.py`, `analysis/injection_test.py`, and
   `analysis/catalog_scanner.py` pipeline comparisons as exploratory
   baselines, not as calibrated detections.
   The current catalog and injection studies are small, unblinded or
   narrowly blinded, and use uncalibrated fixed-bin statistics; they do not
   establish echo recovery, solitonic structure or a Fibonacci-spacing signal.

### Track B — Quantum and direct-detection benchmarks

1. `track_b_detectors/fvs_detector_predictions.py` generates the formula's
   $75.81$, $140.25$, and $248.28$ keV$_{\rm nr}$ benchmarks with illustrative
   Gaussian resolution and an exponential background; it does not fit data.
2. Its joint-signal periodogram shows that the 30-day solar and sidereal
   components are not resolved; a three-year noiseless synthetic control
   resolves the two peaks. Future tests must model annual periods, detector
   systematics, observing windows and efficiency modulation.
3. Preregister comparisons against public LZ, SuperCDMS and DarkSide-20k
   data when suitable datasets and detector responses are available. Compare
   likelihoods with particle-interaction and background-only models.

### Track C — Galactic rotation curves

1. `track_c_galaxies/galaxy_rotation_test.py` compares the assumed cored
   soliton halo, with and without a log-periodic ripple, against synthetic
   exponential baryonic profiles and NFW halos. It uses a spherical
   enclosed-mass approximation rather than an exact disk potential; its
   high-redshift parameters are illustrative, not fits.
2. Test SPARC and JWST high-$z$ rotation catalogs using inclination,
   mass-to-light, beam-smearing, radial-range and baryonic-uncertainty
   treatments. Do not fit each galaxy's normalization independently when
   claiming a parameter-free comparison.
3. Compare the geometric ansatz against particle-halo and standard modified
   gravity fits using held-out data, residual structure and out-of-sample
   predictive scoring.

These cross-scale formulas are exploratory phenomenological predictions,
not established derivations or detections. Independent empirical verification
and preregistered statistical comparison against standard $\Lambda$CDM,
particle dark-matter models, detector backgrounds and conventional
astrophysical dynamics are required across Tracks A, B and C.
