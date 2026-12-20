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
show that time-domain geometry generates solitons or accounts for dark
matter, and it does not rule out particle dark matter. These are hypotheses
to test against competing models, not established consequences of the
Fibonacci sequence.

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

## 4. Spectral Density (Frequency Domain)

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

**Candidate origin of a Fibonacci hierarchy (hypothesis):** A possible
dynamical route is a weakly coupled, nearly integrable system with two
internal or orbital phases. If a Poincaré return map has rotation number
$\alpha=\Omega_1/\Omega_2=1/\varphi$, its continued-fraction convergents
are $F_n/F_{n+1}$, so the best rational near-resonances have Fibonacci
denominators. A model could hypothesize that enhanced returns at those
denominators excite successive pulses, with $t_n=F_n\tau_0$ after specifying
how one return maps to the time scale $\tau_0$. Neither the return map nor
that pulse-selection rule follows from the equilibrium equations above.
Finite-width and damping effects must be calculated from the perturbed
field equations; the proposed chain from a soliton to the return map and
then to echo times is a falsifiable mechanism, not a derivation.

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
the fit tests an assumed halo shape and, optionally, a shared scaling law,
not the geometric normalization or a parameter-free Fibonacci-time
prediction. The global constant $\eta_{\rm geom}$ remains fixed in the
original ansatz, not a fitted parameter.

For a synthetic thin exponential disk of mass $M_d$ and scale $r_d$,
Track C uses its exact mid-plane potential:

$$
v_{\rm baryon}^2(r)=\frac{2GM_d}{r_d}y^2
\left[I_0(y)K_0(y)-I_1(y)K_1(y)\right],\qquad y=\frac{r}{2r_d}.
$$

The previous $GM_{\rm baryon}(<r)/r$ spherical approximation is retained
for synthetic comparisons. For SPARC, Track C instead uses the supplied
gas, stellar-disk, and bulge velocity templates; it does not pretend these
columns specify a unique exponential-disk mass and scale.

For finite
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

## 6. Proposed route toward a common dynamical model

The improvements above resolve specific mathematical issues, not the
physical origin of the Fibonacci hierarchy. A theory of everything would
also need to account for the Standard Model, quantum gravity, cosmology and
their established tests; nothing in this document does so. The following
is a narrower, falsifiable **research program**, not a proven unification.

### 6.1 A shared starting point, not yet a prediction

As one candidate to investigate, choose a complex scalar field $\Phi$ with
a global $U(1)$ symmetry and an interaction with ordinary matter. In units
$c=\hbar=1$ and metric signature $(-,+,+,+)$, consider the explicit
self-interacting potential

$$
X=|\Phi|^2,\qquad V(X)=m^2X-\lambda X^2+\xi X^3,
\qquad m^2>0,\quad\lambda>0,\quad\xi>0.
$$

In four spacetime dimensions, $[\Phi]=$ mass, $[m]=$ mass,
$[\lambda]=1$, and $[\xi]=$ mass$^{-2}$.
For example, $\lambda^2<4m^2\xi$ makes $V(X)>0$ for $X>0$, while
$\min_{X>0}V(X)/X=m^2-\lambda^2/(4\xi)<m^2$. These are useful
non-topological-soliton/Q-ball existence conditions for this potential;
they do not guarantee stability, gravitational viability, or an
astrophysical solution.

$$
S=\int d^4x\sqrt{-g}\left[
\frac{\mathcal R}{16\pi G}
-g^{\mu\nu}\partial_\mu\Phi^*\partial_\nu\Phi
-V(X)\right]
+S_{\rm SM}[g,\psi]+S_{\rm int}[g,\Phi,\psi].
$$

Here $\mathcal R$ is the Ricci scalar, $\psi$ denotes Standard Model
fields, and $S_{\rm int}$ remains unspecified. Variation with respect to
$\Phi^*$ gives

$$
\Box_g\Phi-(m^2-2\lambda|\Phi|^2+3\xi|\Phi|^4)\Phi
=J_{\rm int},\qquad
J_{\rm int}=-\frac{1}{\sqrt{-g}}\frac{\delta S_{\rm int}}{\delta\Phi^*},
\qquad \Box_g=\nabla_\mu\nabla^\mu.
$$

With $S_{\rm int}=0$, the source vanishes; the conjugate equation follows
by complex conjugation. The Einstein equation is

$$
G_{\mu\nu}=8\pi G\left(T^{\Phi}_{\mu\nu}
+T^{\rm SM}_{\mu\nu}+T^{\rm int}_{\mu\nu}\right),
\quad
T^{\Phi}_{\mu\nu}=
\partial_\mu\Phi^*\partial_\nu\Phi+
\partial_\nu\Phi^*\partial_\mu\Phi
-g_{\mu\nu}\left(
g^{\alpha\beta}\partial_\alpha\Phi^*\partial_\beta\Phi+V(X)
\right),
$$

where $T^{\rm int}_{\mu\nu}$ is the contribution from the specified
interaction action (zero if absent). For a global $U(1)$-invariant
interaction, the scalar current
$j^\mu=i(\Phi^*\nabla^\mu\Phi-\Phi\nabla^\mu\Phi^*)$ is conserved on
solutions. Matter couplings that break this symmetry need not conserve
the scalar charge.

In flat spacetime a spherical stationary Q-ball ansatz
$\Phi=e^{-i\omega t}f(r)$, with real $f$, reduces the scalar equation to

$$
f''+\frac{2}{r}f'
+\left[\omega^2-m^2+2\lambda f^2-3\xi f^4\right]f=0,
\quad f'(0)=0,\quad f(\infty)=0,
\quad m^2-\frac{\lambda^2}{4\xi}<\omega^2<m^2.
$$

The frequency interval states the usual flat-space existence window for
this example, not the stability range of every charge or its extension to
gravity. A gravitating configuration requires solving the coupled Einstein
and scalar equations with regular-center and asymptotic boundary
conditions. This effective field model does not quantize gravity or
predict Fibonacci echoes, nuclear recoils, or galaxy profiles. Its
couplings must satisfy applicable constraints; different field content
may be required if the model fails.

### 6.2 Candidate dynamics and required derivation

The route from a localized solution to observable recurrence remains
unspecified. One candidate is the nearly integrable two-phase return-map
hypothesis described in Section 5: perturb a Q-ball, calculate its internal
and orbital mode frequencies and their nonlinear coupling, and derive the
Poincaré map and pulse-selection rule from those equations. The ratio of
frequencies, its evolution under perturbation, and the mapping from return
counts to physical arrival times must be outputs of the model, not fixed
to $\varphi$ or $F_n$ during the calculation.

As an exploratory bridge, `simulation.py --mode emergence` tests a
prescribed two-mode surrogate, not the Q-ball equations. For a periodic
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
This imposed radial relaxation is not a demonstration that a Q-ball
filters non-resonant modes. Nor is the complex map generally bounded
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
follows from Q-ball perturbations; the Fibonacci word has combinatorial
Fibonacci structure by construction. Controls, convergence and an
independently derived physical escape process remain necessary.

`simulation.py --mode qball` provides a separate flat-space numerical
exercise: it relaxes the radial Q-ball boundary-value equation on a finite
uniform grid, imposes regularity at the origin and a decaying Robin
condition at the outer boundary, and reports the boundary residual. It
then scatters plane waves from the phenomenological one-dimensional barrier
$U(x)=\lambda f(|x|)^2$ by integrating
$\chi''+[k^2-U(x)]\chi=0$. The finite-difference relaxation and transfer
integration are numerical diagnostics, not a gravitating solution or the
complete coupled perturbation operator of a rotating Q-ball. Their
reflection/transmission values must not be interpreted as predictions for
black-hole interiors or calibrated gravitational-wave echoes.

### 6.3 Model development and falsification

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
3. **Connect detectors and galaxies:** Derive target-dependent scattering
   and detector response from the same $S_{\rm int}$; derive the halo
   density and rotation curves from the field solutions. In particular,
   neither the target-mass ladder nor the cutoff halo above follows from
   this action as written. Check laboratory, gravitational and cosmological
   constraints before comparing the model with observations.
4. **Preregister and falsify:** Fix priors, parameters, analysis windows
   and detection statistics before inspecting independent data. Include
   measurement uncertainties, selection effects, instrumental backgrounds
   and trials factors; calibrate recovery and false alarms with injections.
   Compare held-out predictions with conventional gravity, particle and
   background models using the same datasets and likelihoods. Report
   failed predictions and parameter exclusions as well as successes.

### 6.4 KAM motivation and golden-ratio stability hypothesis

The Kolmogorov--Arnold--Moser (KAM) theorem says, under suitable
smoothness, non-degeneracy (twist), and sufficiently small perturbations,
many invariant tori of a nearly integrable Hamiltonian system persist.
The relevant frequency vectors must satisfy a Diophantine non-resonance
condition; a common one-frequency form is
$|q\alpha-p|\ge c/|q|^\nu$ for integers $p,q\ne0$, with constants
$c>0$ and $\nu>1$. The golden ratio and its reciprocal are badly
approximable: their continued fractions have all partial quotients equal
to one, and their rational approximants are the Fibonacci ratios
$F_n/F_{n+1}$. This makes $\varphi$ a useful candidate rotation number
resistant to low-order rational resonance in some twist-map settings;
"most irrational" refers here to this continued-fraction/badly-approximable
sense, not to a unique universal KAM optimum.

This is motivation, not a theorem that a scalar soliton selects
$\varphi$. KAM does not select a unique irrational, guarantees persistence
only under its hypotheses, and does not imply Fibonacci-spaced pulses,
black-hole interior regularity, or gravitational-wave echoes. A test would
derive a return map from the field equations, measure its rotation number
and torus stability as coupling and perturbation strength vary, and compare
the golden-ratio case with other Diophantine ratios and non-KAM controls.
It should then test whether the same map predicts Fibonacci return counts
and pulse times without inserting those times as a template. Loss of
invariant tori, frequency drift, resonance overlap, or failure of the
predicted pulse selection would falsify this proposed mechanism.

Mathematical proofs establish statements conditional on the assumptions;
numerical convergence checks support, but do not by themselves prove,
continuum stability or geodesic completeness. Empirical agreement can
constrain or support a model, not prove that it explains everything.

---

## 7. Cross-Scale Validation Strategy

### Track A — Astrophysical black holes and soliton scattering

1. Use the periodic centered-mirror diagnostic in `simulation.py` to
   examine finite-$N$ Fibonacci-weighted sums, phase residuals and increment
   norms. It is not a dynamical derivation of the Binet parity hypothesis;
   investigate non-toy dynamics and convergence separately.
2. `simulation.py --mode qball` relaxes the flat-space radial Q-ball
   equation for $m=1,\omega=0.8,\lambda=1,\xi=0.5$ on a finite grid,
   then scatters a 1D wave from the toy barrier $U(x)=\lambda f(|x|)^2$.
   The default reflection fractions at energies $1.1,1.5,2,3$ (mass
   units) are $0.9759,0.2117,0.01042,0.001144$; transmission is the
   complement to numerical precision. These are diagnostics for the
   selected scalar profile and phenomenological barrier, not relativistic
   Q-ball perturbation predictions or black-hole scattering. Extend to
   the full coupled perturbation equations and higher-dimensional
   wave-scattering simulations before drawing physical conclusions; measure
   breather spectra, damping and whether any echo sequence is genuinely
   Fibonacci-spaced.
   The separate `--mode emergence --sweep` surrogate compares imposed
   golden-ratio substitution and nonlinear dimer dynamics. Event-only
   matches are geometrically excluded; dense-sampled matches also occur in
   the uncoupled control and are accompanied by many extra peaks. In the
   $u_{\text{exact}}$ ruler the uncoupled zero-offset case has 22/42
   individual matches but only 1/41 adjacent pairs matching successive
   integers; repeated peaks around one knot do not show unit-spaced echoes.
   Some
   stronger-coupling counts are resolution-sensitive. This is not evidence
   that the Q-ball produces such echoes; see Section 6.2.
3. Expand LIGO/GWOSC catalog scans using preregistered Kerr scaling,
   out-of-source backgrounds, detector-quality flags and independent
   trials corrections. Preserve the distinction between soliton
   equilibrium physics and the exploratory echo-spacing hypothesis.
   Retain the existing `analysis/compare_gw150914.py`,
   `analysis/fibonacci_time_warp.py`, `analysis/injection_test.py`, and
   `analysis/catalog_scanner.py` pipeline comparisons as exploratory
   baselines, not as calibrated detections.
   The injection study integrates template-weighted cross-spectral power
   across inverse-PSD-weighted bins in $k_u\in[0.2,1.5]$, with the injected
   waveform and detector delay supplied to the statistic. In 200 paired
   trials per condition (seed 496), it reports 22/200 null trials
   ($11.0\%,\,95\%\ \mathrm{CI}=[7.0\%,16.2\%]$) and 46/200 echo trials
   ($23.0\%,\,95\%\ \mathrm{CI}=[17.4\%,29.5\%]$) with empirical
   $p\le0.05$. The null rate exceeds the nominal 5%; this statistic is not
   calibrated for controlled false positives, and the echo fraction is not
   an unbiased sensitivity estimate. Although the broadband integration is
   implemented, a better-calibrated statistic and independent preregistered
   validation remain necessary. The statistic uses a known synthetic
   waveform and delay and was motivated by earlier injections; the small
   Gaussian-noise study is not a blind or preregistered calibration and
   does not establish detection significance.
4. The finite echo template has $\sigma=2\tau_{\text{Kerr}}$ and
   amplitudes proportional to $\gamma^n$. In the noiseless, bandpassed and
   warped template built by `analysis/injection_test.py`, about 46% of
   spectral power lies in $k_u\in[0.2,1)$, with its largest bin near
   $k_u=0.60$. This is a property of that finite injected waveform and
   processing, not an observational result or a universal prediction.
   The present statistic integrates over bins in $k_u\in[0.2,1.5]$, but
   its false-positive fraction is 11.0% in the fixed-seed calibration.
   The known waveform and delay, and choices made after prior injections,
   preclude treating these rates as blind-search
   sensitivity or significance.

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

1. `track_c_galaxies/galaxy_rotation_test.py` reads local SPARC Rotmod
   files when present; otherwise it fits deterministic synthetic $z=6,11$
   NFW-generated benchmarks, not observations. It uses an exact thin-disk
   potential for synthetic baryons by default and the supplied SPARC
   components for observed galaxies. No network access is required.
2. The default fits uncut soliton amplitude and core radius independently
   for each galaxy, with $R$ also fitted for the cutoff model. The optional
   global fit shares $\Sigma_0$ across galaxies and fits one core radius
   per galaxy; the cutoff version additionally fits a shared $R/r_c$.
   NFW retains an independent velocity normalization and scale radius per
   galaxy. The optional velocity-squared ripple has
   $|\epsilon|\leq0.499$, fitted independently per galaxy or shared in
   global mode; smooth models remain in the comparison. The fixed SPARC
   stellar mass-to-light ratios are 0.5 for disks and 0.7 for bulges, and
   the gas template is used as supplied. The geometric normalization above
   is not enforced. Bounded differential evolution and local refinement
   minimize the summed per-galaxy $\chi^2$.
3. Report $\chi^2_{\rm red}$, AIC and BIC for each galaxy and the combined
   sample, counting every independently fitted parameter. These diagnostics
   assume independent Gaussian velocity errors with fixed variances and
   omit a common data-dependent likelihood constant. Compare only models
   fitted to the same data. For $N$ galaxies the global uncut and cutoff
   models have $N+1$ and $N+2$ parameters, with one additional shared
   ripple parameter; NFW has $2N$. Shared-fit per-galaxy reduced $\chi^2$
   and information criteria are left blank. In the two NFW-generated
   synthetic curves, the global uncut fit gives $\chi^2_{\rm red}=1.462$,
   AIC $89.316$, BIC $95.599$, and
   $\Sigma_0=3.682\times10^8 M_\odot/\mathrm{kpc}^2$; adding a shared
   ripple gives $\epsilon=-0.0214$, AIC $90.662$ and BIC $99.039$.
   Both cutoff variants hit the $R/r_c=1000$ upper bound. NFW yields AIC
   $8.000$, BIC $16.377$ on its own generating profiles. These are
   synthetic benchmarks, not evidence for a dark-matter replacement or a
   physical soliton.
4. Future validation must address inclination, distance, mass-to-light
   uncertainties, beam smearing, correlated errors, radial selection and
   JWST high-$z$ catalogs, then compare against standard alternatives using
   held-out data and out-of-sample predictive scoring. Do not describe the
   current fits as parameter-free: even the shared scaling is fitted on
   the same sample, not independently validated. CI has no real SPARC
   `.dat` files.

These cross-scale formulas are exploratory phenomenological predictions,
not established derivations or detections. Independent empirical verification
and preregistered statistical comparison against standard $\Lambda$CDM,
particle dark-matter models, detector backgrounds and conventional
astrophysical dynamics are required across Tracks A, B and C.
