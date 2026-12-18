# FTF-BH: Mathematical Formulation & Working Equations

This document outlines the core mathematical framework selected and refined for the **Fibonacci-Time Black Hole (FTF-BH)** proposal. These equations are structured to bridge theoretical postulates with observable astrophysical signals (such as Gravitational Wave Echoes and Quasi-Periodic Oscillations).

> **Note:** This formulation is a work in progress. It isolates the spacetime and spectral dynamics from the broader algebraic notes to establish testable physical definitions.

## 1. Fundamental Constants & Units

Unless stated otherwise, equations use natural units ($\hbar = c = G = 1$) or are scaled to a characteristic black-hole timescale $\tau_0$:

* **Golden Ratio ($\varphi$):**
  $$\varphi = \frac{1 + \sqrt{5}}{2} \approx 1.6180339887$$
* **Fibonacci Sequence ($F_n$):**
  $$F_n = \frac{\varphi^n - (1 - \varphi)^n}{\sqrt{5}}, \quad n = 1, 2, 3, \dots$$
  The sequence begins $1, 1, 2, 3, 5, 8, \dots$.
* **Characteristic Timescale ($\tau_0$):** The fundamental time interval proportional to the black hole mass $M_{\text{BH}}$ (e.g., $\tau_0 \propto \frac{G M_{\text{BH}}}{c^3}$ in SI units).

---

## 2. Fibonacci Time & Smooth Envelope (Time Domain)

To model physical signals rather than idealized mathematical impulses, the discrete Dirac delta comb is regularized into a **Gaussian Smooth Envelope**:

$$T_{\text{Fib}}(t) = \sum_{n=1}^{\infty} \exp\left( - \frac{(t - F_n \tau_0)^2}{\sigma^2} \right)$$

* **Physical Interpretation:** Represents a quasi-periodic train of wave packets (e.g., post-merger gravitational wave echoes) spaced by Fibonacci intervals.
* **Parameters:**
  * $\sigma$: Pulse width parameter. A Dirac delta limit requires dividing each Gaussian by $\sqrt{\pi}\sigma$ before taking $\sigma \to 0$.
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

1. **Synthetic Waveform Generation:** The smooth envelope and damped oscillating echo templates are implemented in `simulation.py`.
2. **Spectral Analysis:** Compute the Fast Fourier Transform (FFT) of $T_{\text{Fib}}(t)$ and compare it against the analytical $\Psi_\varphi(\omega)$ (Section 4).
3. **Parameter Fitting:** Calibrate $\tau_0$ and $\sigma$ against publicly available ringdown data (e.g., GWOSC / LIGO-Virgo-KAGRA event catalogs) to test for Fibonacci-spaced echo residuals.

## Simulation results

The checked-in CSV files contain illustrative, dimensionless toy-model
outputs generated with the default command-line settings:

| Output | Observations |
| --- | --- |
| [`operator_results.csv`](results/operator_results.csv) | Ten Fibonacci intervals with `dt_unit = 0.1`; elapsed time reaches 14.3, the state norm remains approximately 1, and the final weighted partial-sum magnitude is 109.5691. |
| [`waveform_results.csv`](results/waveform_results.csv) | The smooth and folded envelopes are sampled from 0 to 10 in steps of 0.1, with $\tau_0=1$, $\sigma=0.1$, and 10 terms. The smooth envelope reaches 2 at $t=1$ because the first two Fibonacci arrivals coincide; later sampled peaks at $t=2,3,5,8$ are approximately 1. |

Regenerate these files from the repository root with:

```sh
python3 simulation.py --mode operator --csv results/operator_results.csv
python3 simulation.py --mode waveform --csv results/waveform_results.csv
```

## GW150914 comparison

![GW150914 H1 strain and Fibonacci echo template above, normalized cross-correlations for Fibonacci and periodic templates below](analysis/gw150914_comparison.png)

The optional analysis requires network access to download the public Hanford
(H1) strain data. Install its dependencies and run it from the repository root:

```sh
python3 -m pip install -r requirements.txt
python3 analysis/compare_gw150914.py
```

The script whitens the 32-second strain segment, applies a 35–350 Hz
bandpass, and saves `analysis/gw150914_comparison.png`. It compares the
first 0.1 seconds after GPS 1126259462.4 with oscillating Fibonacci and
periodic echo templates. It prints each zero-lag Pearson correlation and
the largest absolute normalized cross-correlation with its signed value
and lag. The templates use $\tau_0 = GM/c^3$ for a 62-solar-mass remnant,
$\sigma = 2\tau_0$, $f_{\rm qnm}=250$ Hz, $\gamma=0.7$, and 13 terms,
with zero phase and the merger as time origin. The first two Fibonacci
arrivals coincide ($F_1=F_2=1$).

The correlation curves use mean-subtracted signals and full-window norms
at every lag, with zero padding outside the window. Positive lag means
the strain is delayed relative to the template. The waveform plot scales
each series independently. These normalized correlations are not calibrated
matched-filter SNRs: the templates are not PSD-whitened, the merger is not
subtracted, and no background or trials correction is estimated. The
comparison is illustrative, not evidence for echoes. The main `simulation.py`
still uses only the Python standard library.

The checked-in figure was generated from the 4,096 Hz H1 LOSC V2 32-second
file [`H-H1_LOSC_4_V2-1126259446-32.hdf5`](https://github.com/farr/ringdown/blob/master/H-H1_LOSC_4_V2-1126259446-32.hdf5),
SHA-256 `6e6976e932074a3b4e4a398ed02c62e30fcaa2781811762caea04937133583f6`.
For that file:

| Template | Zero-lag Pearson $r$ | Peak absolute correlation | Peak lag (s) | Signed peak |
| --- | ---: | ---: | ---: | ---: |
| Fibonacci | 0.086130 | 0.333216 | +0.025391 | -0.333216 |
| Periodic | 0.152212 | 0.360450 | +0.025146 | -0.360450 |

The normal script fetches the available GWOSC data, which may have a
different release version.
