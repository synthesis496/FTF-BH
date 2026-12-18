# FTF-BH: Mathematical Formulation & Working Equations

This document outlines the core mathematical framework selected and refined for the **Fibonacci-Time Black Hole (FTF-BH)** proposal. These equations are structured to bridge theoretical postulates with observable astrophysical signals (such as Gravitational Wave Echoes and Quasi-Periodic Oscillations).

> **Note:** This formulation is a work in progress. It isolates the spacetime and spectral dynamics from the broader algebraic notes to establish testable physical definitions.

---
![GW150914 Comparison](analysis/gw150914_comparison.png)

## 1. Fundamental Constants & Units

Unless stated otherwise, equations use natural units ($\hbar = c = G = 1$) or are scaled to a characteristic black-hole timescale $\tau_0$:

* **Golden Ratio ($\varphi$):**
  $$\varphi = \frac{1 + \sqrt{5}}{2} \approx 1.6180339887$$
* **Fibonacci Sequence ($F_n$):**
  $$F_n = \frac{\varphi^n - (1 - \varphi)^n}{\sqrt{5}}, \quad n \in \{1, 2, 3, 5, 8, 13, \dots\}$$
* **Characteristic Timescale ($\tau_0$):** The fundamental time interval proportional to the black hole mass $M_{\text{BH}}$ (e.g., $\tau_0 \propto \frac{G M_{\text{BH}}}{c^3}$ in SI units).

---

## 2. Fibonacci Time & Smooth Envelope (Time Domain)

To model physical signals rather than idealized mathematical impulses, the discrete Dirac delta comb is regularized into a **Gaussian Smooth Envelope**:

$$T_{\text{Fib}}(t) = \sum_{n=1}^{\infty} \exp\left( - \frac{(t - F_n \tau_0)^2}{\sigma^2} \right)$$

* **Physical Interpretation:** Represents a quasi-periodic train of wave packets (e.g., post-merger gravitational wave echoes) spaced by Fibonacci intervals.
* **Parameters:**
  * $\sigma$: Pulse width parameter (as $\sigma \to 0$, the expression recovers the Dirac delta train $\sum \delta(t - F_n \tau_0)$).
* **Folded Time Coordinate:**
  $$T_{\text{Fib\_fold}}(t) = T_{\text{Fib}}\left(\{\varphi \cdot t\}\right)$$
  where $\{x\} = x - \lfloor x \rfloor$ denotes the fractional part, mapping unbounded coordinate time onto a bounded compact domain $[0, 1)$.

---

## 3. Mirror Symmetry & Anti-Cascade Condition

To address horizon reflection without requiring states to trivially vanish, the mirror operator $M$ is defined with a symmetry baseline constant $C$:

$$M S(x) = C - S(-x)$$

* **Parameters:**
  * $S(x)$: Field or wave state profile across the horizon coordinate $x$.
  * $S(-x)$: Parity-inverted (reflected) state.
  * $C$: Vacuum energy / Casimir baseline constant preventing divergence at the core.

### Integral Conservation (Anti-Cascade Law)
For a system in equilibrium across the boundary, the net flux vanishes over the symmetric domain:

$$\int_{-\infty}^{\infty} \left[ S(x) + M S(x) \right] dx = 0 \implies S(-x) - S(x) = C$$

---

## 4. Spectral Density (Frequency Domain)

To compare the model against observational power spectral density (PSD) data, the time-domain signal is transformed via a self-similar **Fibonacci Spectral Density** $\Psi_\varphi(\omega)$:

$$T_{\text{Fib}}(t) = \int_{0}^{\infty} \Psi_\varphi(\omega) e^{-i\omega t} \, d\omega$$

where the spectral distribution is modeled as:

$$\Psi_\varphi(\omega) = \sum_{m=1}^{\infty} \varphi^{-am} \cos\left(\varphi^m \omega \tau_0 + \theta_m\right)$$

* **Physical Interpretation:** Because $\varphi$ is irrational, $\Psi_\varphi(\omega)$ is quasi-periodic rather than strictly periodic. This prevents classical resonance runaway while predicting discrete, self-similar frequency peaks (analogous to Quasi-Periodic Oscillations, QPOs).
* **Parameters:**
  * $a > 0$: Spectral damping exponent ensuring convergence as $m \to \infty$.
  * $\theta_m$: Phase shift at harmonic level $m$.

---

## 5. Interior Core Dynamics (Limit Cycle)

Instead of collapsing into a point singularity of infinite density, radial evolution near the interior core is modeled as a dissipative-rotational map:

$$T(z) = e^{(a + i\beta)z}$$

* **Stability Condition:** For $a \le 0$ and $\beta \neq 0$, repeated iteration $T^n(z)$ converges to a bounded **Limit Cycle** rather than a singular fixed point.
* **Thermodynamic Steady State:** At the limit cycle, net energy exchange vanishes ($\Delta Q = 0$), maintaining a bounded interior orbit.

---

## 6. Roadmap to Observational Comparison

1. **Synthetic Waveform Generation:** Implement $T_{\text{Fib}}(t)$ (Section 2) in `simulation.py` to generate mock ringdown echo templates.
2. **Spectral Analysis:** Compute the Fast Fourier Transform (FFT) of $T_{\text{Fib}}(t)$ and compare it against the analytical $\Psi_\varphi(\omega)$ (Section 4).
3. **Parameter Fitting:** Calibrate $\tau_0$ and $\sigma$ against publicly available ringdown data (e.g., GWOSC / LIGO-Virgo-KAGRA event catalogs) to test for Fibonacci-spaced echo residuals.

## GW150914 comparison

The optional analysis requires network access to download the public Hanford
(H1) strain data. Install its dependencies and run it from the repository root:

```sh
python3 -m pip install -r requirements.txt
python3 analysis/compare_gw150914.py
```

The script whitens the 32-second strain segment, applies a 35–350 Hz
bandpass, and saves `analysis/gw150914_comparison.png`. It compares the
first 0.1 seconds after GPS 1126259462.4 with a normalized Fibonacci
envelope and prints their zero-lag Pearson correlation coefficient. The
template uses $\tau_0 = GM/c^3$ for a 62-solar-mass remnant,
$\sigma = 2\tau_0$, and 13 Fibonacci terms; its time origin is the
merger time. The envelope is positive rather than an oscillating strain
waveform, and the correlation is illustrative, not a detection statistic
or evidence for echoes. The main `simulation.py` still uses only the
Python standard library.
