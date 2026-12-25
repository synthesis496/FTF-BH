# FTF-BH (Fibonacci-Time Black Hole)

FTF-BH explores Fibonacci-time hypotheses across black-hole signals,
synthetic detector responses, and galaxy rotation curves. It combines toy
simulations, exploratory gravitational-wave diagnostics, and comparisons
with the public SPARC galaxy catalog.

<details>
<summary>Historical release and seed-496 baseline</summary>

> **Release status:** `v1.1.1` is dated 2026-12-24 and uses the Zenodo
> [version-specific DOI](https://doi.org/10.5281/zenodo.25587298). The Zenodo
> [Concept DOI](https://doi.org/10.5281/zenodo.25391224) identifies the
> record across versions; the archived `v1.1.0` version DOI is
> [`10.5281/zenodo.25493882`](https://doi.org/10.5281/zenodo.25493882).
> This patch includes the post-`v1.1.0` synthetic injection calibration:
> seed 496 gives a 5.0% null rate (10/200 null and 42/200 echo trials at
> $p\le0.05$).

</details>

> **Research status:** Exploratory models and in-sample comparisons—not
> evidence of gravitational-wave echoes, a physical soliton, or a replacement
> for dark matter.

## Results at a glance

**Track A: Fibonacci-time primary, linear head-to-head control.** The
[v3 unified $T_\gamma/\widehat T_\gamma$ synthetic benchmark](results/track_a_echo_spacing_v3_summary.json)
uses the exact piecewise ruler $u_{\rm exact}$. In the locked 1,000-trial
colored-noise calibration at network SNR 4, near-coincident glitch false
alarms fell from **122/1,000 in v2 to 0/1,000 in v3** at both spins.
At spin 0.67, clean Fibonacci power fell from **0.792 to 0.673**, and
near-coincident glitch power from **0.235 to 0.000**. These are synthetic
calibration results, not observational detections; the v3 pulse-window
coefficients are simulated, not measured from GWOSC strain. See the
[blind-test protocol](analysis/BLIND_TEST_PROTOCOL.md) for the requirements
that must be met before unblinding.

**Track C: density-first positive-mass baseline.** The primary base is
$b=\varphi$, compared with other $b>1$ values. The checked-in
[density-first summary](results/track_c_density_base_v1_summary.json) is a
two-galaxy, 60-point **synthetic** benchmark, not a SPARC catalog result:
full-sample $\chi^2$ is 83.078926 for $\rho_{\rm mod}$ at $\varphi$ and
82.601043 for the continuous-base fit ($b=1.758343$). A verified
175-galaxy cached-SPARC density-first dispatch result is **pending**.
The [separate legacy spiral-base comparison](results/track_c_primary_base_comparison/summary.json)
does use 175 SPARC galaxies, but is not the density-first $\rho_{\rm mod}$
analysis; its $\varphi$, $\sqrt2$, and 2 totals are 16936.215, 19765.171,
and 15665.138 respectively.

<details>
<summary>Historical SPARC overview and seed-496 injection baseline</summary>

![SPARC overview: rotation-curve chi-squared and separate ripple-period control scores](track_c_galaxies/sparc_results_overview.png)

**175 galaxies · 3,391 measurements · multiple competing models.** The
uncut FVS profile has lower raw $\chi^2$ than the two-parameter NFW baseline
in **137/175** galaxies and a lower combined $\chi^2$ (14,715 vs 20,326),
with two fitted parameters per galaxy for both. The spiral profile wins in
126/175 but has a *higher* combined $\chi^2$ than NFW. Its ripple variant
uses a third fitted parameter per galaxy. These are fits to the same data
used to develop the models, not independent predictions.

**A direct Fibonacci control is less conclusive:** in the separate
nuisance-constrained ripple study, $\varphi$ scores better than $\sqrt2$ in
91/175 galaxies, but better than base 2 in only 67/175. Two galaxies account
for most of base 2's aggregate advantage. All controls retain $\varphi$ in
the underlying spiral; this tests the *ripple period*, not the whole theory.
The score is not a calibrated significance, and the no-ripple model uses
one fewer parameter per galaxy.

**Synthetic injection check:** in the post-fix seed-496 run (200 evaluation
trials per condition; 500 calibration trials, 495 survived), 10/200 null
trials (5.0%; 95% exact-binomial interval [0.024, 0.090]; 0 vetoed) and
42/200 echo trials (21.0%; [0.156, 0.273]; 1 vetoed) had $p\le0.05$. This
synthetic run does not calibrate observational catalog data or blind searches.
The checked-in [injection summary](results/injection_summary.csv) now records
these post-fix counts.

[SPARC fit tables and plots](#cross-scale-tracks) ·
[Ripple-control method and results](#ripple-period-controls) ·
[Gravitational-wave injection limits](#synthetic-null-and-injection-validation) ·
[Run the code](#getting-started)

The figure is generated from the checked-in
[rotation-curve](results/track_c_galaxy_summary.csv),
[ripple-fit](results/track_c_galaxy_summary_ripple.csv), and
[ripple-control](results/track_c_ripple_controls.csv) results. Its two panels
use different objectives and assumptions and must not be compared numerically.
The right panel profiles distance, inclination, and stellar mass-to-light
ratios; the left uses fixed baryonic inputs. See the linked methods for details.

</details>

See [THEORY.md](./THEORY.md) for the core phenomenological formulation and
working equations. Prototype derivations and toy diagnostics are separated in
[EXPLORATORY_NOTES.md](./EXPLORATORY_NOTES.md); they include mirror/operator
experiments and emergence sweeps. These are toy diagnostics rather than
established origins of Fibonacci timing or evidence for solitons.

## Getting started

The root toy simulation and its tests use only the Python standard library.
The observational-analysis scripts additionally require the packages in
[`requirements.txt`](requirements.txt); install them only if you plan to run
those analyses:

```sh
git clone https://github.com/synthesis496/FTF-BH.git
cd FTF-BH

# Standard-library toy model and tests
python3 simulation.py --mode operator
python3 simulation.py --mode waveform
python3 -m unittest discover

# Optional scientific analyses and their tests
python3 -m pip install -r requirements.txt
python3 -m unittest discover -s analysis
python3 -m unittest discover -s track_b_detectors
python3 -m unittest discover -s track_c_galaxies
python3 -m unittest discover -s scripts
```

The tests and root toy simulations run offline. The GWOSC analysis scripts
fetch data by default when explicitly run, unless local inputs are supplied.
Track C uses synthetic profiles if no SPARC files are available; see
[`data/README.md`](data/README.md) for how to obtain the public dataset and
its provenance and usage notes.

The offline `analysis/echo_spacing_benchmark.py` compares damped Fibonacci
and linear echo trains using the exact Fibonacci ruler and simulated
independent Gaussian detectors. Its versioned results in
`results/archive/track_a_echo_spacing_v1_*` are synthetic, not a detection or an
observational false-alarm calibration.

The v2 offline benchmark keeps $t_n=F_n\tau_0$ as its primary signal and
uniform spacing strictly as the head-to-head control. It adds locked,
seeded colored-noise stress runs for single-detector and near-coincident
glitches, coherent vetting, ringdown-subtraction parameter mismatch, and a
zero-spin control. The v2 JSON records the thresholds and assumptions; the
two stress CSVs report exact sample counts, empirical false-alarm proportions,
and detection power. These legacy v2 files remain preserved under
`results/archive/track_a_echo_spacing_v2_*`.
These synthetic stress populations are not a substitute for detector-data
calibration or blind observational tests.
With the locked 1,000-trial configuration, Fibonacci-injection power at
network SNR 4 was 0.792 in clean noise, 0.136 with single-detector glitches,
0.235 with near-coincident glitches, and 0.722 with ringdown mismatch at
spin 0.67 (0.713 at zero spin). Final-vetting false-alarm proportions were
0/1,000 for clean noise, 0/1,000 for single-detector glitches, 122/1,000 for
near-coincident glitches, and 10/1,000 (spin 0.67) or 15/1,000 (zero spin)
for ringdown mismatch. These are synthetic empirical proportions, not
observational rates.

The v3 benchmark adds a full pulse-window complex-amplitude fit, H1/L1 phase
consistency, and a reduced complex chi-square veto. The chi-square cutoff is
the configured 1% upper-tail threshold of the complex Gaussian null, not a
threshold tuned on benchmark trials. It models the first two Fibonacci
arrivals as one coherently overlapping window with weight
$\gamma+\gamma^2$; linear spacing remains only a control. Generate v3 with
`python3 analysis/echo_spacing_benchmark.py --output-prefix results/track_a_echo_spacing_v3`.
The summary retains the unchanged v2 results beside v3, and the comparison CSVs
give the exact trial counts and Fibonacci SNR=4 values:

The v2 leakage arose because its coincidence, amplitude-ratio, and phase
checks were computed from one selected scalar matched-filter value rather than
the waveform residuals across all echo windows. Independent transient
glitches could therefore pass after one scalar projection happened to meet
those checks.

| Spin | Stress condition | Final false alarms v2 to v3 | Fibonacci power v2 to v3 | Mean logL delta, all trials | Accepted-event mean logL delta v2 to v3 |
|---:|---|---:|---:|---:|---:|
| 0.67 | clean | 0/1000 to 0/1000 | 0.792 to 0.673 | 4.035119 | 4.346886 to 5.091427 |
| 0.67 | single-detector glitch | 0/1000 to 0/1000 | 0.136 to 0.001 | 4.355069 | 7.954771 to 14.401633 |
| 0.67 | near-coincident glitch | 122/1000 to 0/1000 | 0.235 to 0.000 | 3.133219 | 4.038949 to n/a |
| 0.67 | ringdown mismatch | 10/1000 to 7/1000 | 0.722 to 0.668 | 3.872134 | 4.314675 to 4.606917 |
| 0 | clean | 0/1000 to 0/1000 | 0.792 to 0.672 | 4.035119 | 4.346886 to 5.105048 |
| 0 | single-detector glitch | 0/1000 to 0/1000 | 0.136 to 0.002 | 4.355069 | 7.954771 to 24.225049 |
| 0 | near-coincident glitch | 122/1000 to 0/1000 | 0.235 to 0.000 | 3.133219 | 4.038949 to n/a |
| 0 | ringdown mismatch | 15/1000 to 12/1000 | 0.713 to 0.638 | 4.043927 | 4.517175 to 5.038217 |

The veto removes the observed near-coincident glitch leakage in these 1,000
trials, at a substantial power cost: clean SNR=4 power falls by about 12
percentage points, and most SNR=4 injections combined with simulated glitches
are rejected. This is a synthetic efficacy/power tradeoff, not a detector-
calibrated or observational false-alarm rate. In the workflow path detector,
Track C output generation is restricted to Track C inputs/scripts and workflow
changes (or explicit dispatch); Track A-only changes do not request the slow
galaxy fits.

The optional `--galaxy-holdout` mode of
`track_c_galaxies/density_first_comparison.py` fits the shared base on a
deterministic galaxy split, then fits held-out galaxies' nuisance parameters
on their calibration radii and scores their remaining radii. It also refits
the shared base after each galaxy is omitted. Four-point curves remain in
training but cannot contribute radial holdouts. This mode is computationally
expensive and needs at least three galaxies, including two with five or
more points; it is available as the
manual Actions `run_density` input, with results uploaded as an artifact.
The numerical falsification flag is exploratory: it uses a Wald interval and
raw scores, not a preregistered, trials-corrected credible-interval test.
Leave-one-galaxy-out shared-base refits now warm-start from the full-sample
fit, use a local refinement before a boundary/convergence-triggered global
fallback, and accept `--workers N` for deterministic parallel omissions.
The CLI default uses the available CPU count capped at eight; the workflow
dispatch uses two workers. On the available five-curve synthetic benchmark
(`max_nfev=200`), serial runtime decreased from 5.923 s to 2.845 s, and the
two-worker run took 2.668 s. SPARC benchmark files were not present for a
full-catalog runtime comparison.

## Repository structure

```text
THEORY.md                 Core mathematical framework and validation metrics
EXPLORATORY_NOTES.md      Prototype derivations and toy diagnostics
data/                     Observational data policy and optional SPARC files
simulation.py             Track A standard-library toy simulation
analysis/                 Track A gravitational-wave analyses and plots
track_b_detectors/        Track B detector simulations, tests, and plot
track_c_galaxies/         Track C galaxy simulations, tests, and plot
results/                  Checked-in numerical summaries for all tracks
.github/workflows/        GitHub Actions validation and output generation
```

See [data/README.md](data/README.md) for the dataset layout, SPARC download
helper and data-hygiene rules. The plots remain alongside their existing scripts;
no imports or CI paths have been moved. `results/` contains Track A toy,
catalog, and injection summaries, historical analysis summaries, and the
Track B and C CSVs described below.

## Cross-scale tracks

The tracks are isolated: `analysis/` contains the existing Track A
gravitational-wave analyses; `track_b_detectors/` contains synthetic detector
spectra and timing templates; and `track_c_galaxies/` compares local SPARC or
synthetic rotation curves. Install `requirements.txt` for these analyses;
the root simulation and its tests remain standard-library-only.

```sh
python3 -m unittest discover -s track_b_detectors
python3 -m unittest discover -s track_c_galaxies
python3 track_b_detectors/fvs_detector_predictions.py
python3 track_c_galaxies/galaxy_rotation_test.py
```

Track B writes `results/track_b_detector_summary.csv` and
`track_b_detectors/fvs_detector_predictions.png`. Its 30-day combined
sidereal/solar signal does **not** resolve the two periods: their frequency
separation is about 0.00274 cycles/day versus a 1/30 cycles/day window
resolution. The separate three-year noiseless example demonstrates spectral
separation, not experimental significance. Its Gaussian responses and
exponential background are illustrative, not detector calibrations or a
complete WIMP model.

![Synthetic Track B recoil spectra, timing signal, and solar/sidereal periodograms](track_b_detectors/fvs_detector_predictions.png)

The current [detector summary](results/track_b_detector_summary.csv) gives:

| Synthetic target | Recoil energy (keVnr) | Gaussian $\sigma$ (keV) |
| --- | ---: | ---: |
| Argon-40 | 75.810 | 5 |
| Germanium-74 | 140.249 | 5 |
| Xenon-131 | 248.278 | 5 |

Track C reads SPARC Rotmod-style `.dat` files from `data/sparc/`.
Place one galaxy per file, with whitespace-separated `Rad` (kpc), `Vobs`,
`errV`, `Vgas`, `Vdisk`, and `Vbul` (km/s) as the first six columns.
Additional columns and `#` comments are ignored; radii and errors must be
positive. The analysis does not download data. If there are no `.dat` files, it
automatically fits deterministic synthetic $z=6,11$ profiles generated
from the existing NFW benchmarks and exact-disk baryons with fixed 5 km/s
errors; these are not observations and intentionally favor the generating
model. Changing the fitted baryon model leaves these benchmark data fixed.

```sh
python3 track_c_galaxies/galaxy_rotation_test.py
# For synthetic profiles only, reproduce the spherical baryon approximation:
python3 track_c_galaxies/galaxy_rotation_test.py --baryon-model spherical
# Fit all four independent/global and smooth/ripple configurations:
python3 track_c_galaxies/galaxy_rotation_test.py --fit-ripple
python3 track_c_galaxies/galaxy_rotation_test.py --fit-mode global
python3 track_c_galaxies/galaxy_rotation_test.py --fit-mode global --fit-ripple
python3 track_c_galaxies/galaxy_rotation_test.py --all-modes
# Compare the zero-parameter Version 5 spiral with fitted FVS and NFW:
python3 track_c_galaxies/galaxy_rotation_test.py --fit-mode zero-param
```

For synthetic profiles, the default `--baryon-model disk` uses the exact
thin exponential-disk potential with modified Bessel functions. SPARC
instead supplies its own baryonic velocity templates; the spherical option
is rejected for SPARC because the six columns do not determine the disk
mass and scale. The global fixed stellar mass-to-light ratios are 0.5
(disk) and 0.7 (bulge); the gas template, including its sign, is used as
provided. CI caches the full SPARC data (175 galaxies) and downloads the
archive when needed; the downloader tries the
[Zenodo mirror](https://zenodo.org/records/16284118/files/Rotmod_LTG.zip?download=1)
first. CI fails if it cannot obtain the full sample and checks that each
mode contains all 175 galaxies and uses SPARC data. Global fits require at least
two SPARC galaxies. Routine CI regenerates the per-galaxy, per-galaxy+ripple,
and zero-parameter outputs; existing global CSVs and plots are left untouched.
The global modes are regenerated only by manually dispatching the workflow
with the `run_global` input enabled. `--fast-modes` generates the three fast
outputs in one run and reuses identical fits; `--all-modes` does the same for
all five. Local runs still fall back to synthetic data when no SPARC files
are present.

The default `--fit-mode per-galaxy` independently fits each FVS amplitude
and core radius, with an additional $R$ for the cutoff model. It also fits
the two-parameter `fvs_spiral` standing-wave-inspired profile
$v_{\rm halo}^2=v_{\rm sol,\infty}^2[1-\sin\theta_\varphi/\theta_\varphi]$,
where $\theta_\varphi=\ln(1+r/r_c)/\ln\varphi$.
This spherical ansatz is included only in the per-galaxy comparisons, not
in the shared-density or zero-parameter modes. In `global`
mode at least two galaxies jointly fit the shared surface density
$\Sigma_0=v_{\rm sol,\infty}^2/(4\pi G r_c)$ in
$M_\odot/\mathrm{kpc}^2$, with one galaxy-specific $r_c$ each. The cutoff
model also fits a shared $R/r_c$. NFW always fits an independent amplitude
and scale radius per galaxy. `--fit-ripple` adds smooth-versus-ripple
comparisons, multiplying the halo $v^2$ by
$1+\epsilon\sin[2\pi\log_\varphi(r/r_c)]$ with $|\epsilon|\leq0.499$:
$\epsilon$ is independent per galaxy in the default mode and shared in
global mode. This is a phenomenological velocity modulation; positive
density is not guaranteed, and an uncut nonzero ripple has no strict
asymptotic velocity limit. The spherical spiral profile is a phenomenological
standing-wave analogy, not a derived vortex or observed spiral structure.

`--fit-mode zero-param` is Version 5, a phenomenological Fibonacci-time
spiral-like soliton prescription with no fitted parameters:

$$
B=\max_r |v_{\rm baryon}^2(r)|,\quad
r_{\rm char}=\operatorname*{arg\,max}_r |v_{\rm baryon}^2(r)|,\quad
v_{\rm sol,0}^2=v_{\rm floor}^2\frac{B}{B+\eta_{\rm geom}v_{\rm floor}^2},
$$
$$
\theta_\varphi(r)=\frac{\ln(1+r/r_{\rm char})}{\ln\varphi},\quad
h(r)=\eta_{\rm geom}|v_{\rm baryon}^2(r)|
+v_{\rm sol,0}^2\left[1-\frac{\sin\theta_\varphi(r)}{\theta_\varphi(r)}\right],
\quad v_{\rm halo}^2(r)=\max(h(r),-v_{\rm baryon}^2(r)),
$$
$$
v_{\rm floor}=c\varphi^{-17},\qquad
\eta_{\rm geom}=\frac{212}{248\varphi},\quad
\varphi=\frac{1+\sqrt5}{2}.
$$

With $c=299792.458\,{\rm km/s}$, $v_{\rm floor}\simeq83.952\,{\rm km/s}$.
The phase is evaluated with the Taylor limit
$1-\sin\theta/\theta\simeq\theta^2/6$ near zero. The characteristic radius
is the sampled peak's radius; if it is zero, the smallest positive sampled
radius is used, or 1 kpc if none exists. The maximum is the minimum positivity
correction: the stated spiral profile alone gives negative total $v^2$ at two
UGC01281 points in the checked-in catalog. The sinc-shaped phase profile is
continuous and has damped oscillations in log radius; it is not literally
non-smooth. Its soliton term approaches $v_{\rm sol,0}^2$ at large radius,
but the total curve need not be monotonic at finite radii. The prescription
compares against independently fitted uncut/cutoff FVS and NFW on the same
data, while retaining $k=0$. It uses the selected fixed baryonic inputs (synthetic
disk or SPARC templates, including adopted stellar mass-to-light ratios),
not parameters fitted to the rotation curve, and cannot be combined with
`--fit-ripple`. Baryonic and observational uncertainties are not included.
This remains a phenomenological ansatz, not a derived phase-lag law or an
independently validated prediction.

The earlier normalization using total baryonic mass and disk scale is
**not imposed** on the fitted models. The shared law is estimated on the
same galaxies it describes, not validated on held-out galaxies. The uncut
soliton has divergent total mass; the smooth cutoff variant has finite mass.

For the soliton, the fitted amplitude is $v_{\rm sol,\infty}$ in the
uncut profile (the same density normalization is used for the cutoff
profile). For NFW it is $\sqrt{4\pi G\rho_s r_s^2}$ and the fitted scale is
$r_s$. The amplitude bounds are $10^{-3}$ to $100$ times the largest of
$\max V_{\rm obs}$, $\sqrt{\max|v_{\rm baryon}^2|}$, and 1 km/s;
radius bounds are $10^{-3}r_{\min}$ to $10^3r_{\max}$. The global
optimizer emits a warning if it does not converge. Global fits use the
same bounds on each radius, a shared surface-density search range derived
from the sample, and $R/r_c\in[10^{-3},10^3]$. Their joint differential
evolution search is limited to 40 iterations with population multiplier 4,
followed by sparse least-squares refinement (limited to 200 evaluations for
catalogs over 20 galaxies). A warning signals a budget-limited result, which
may not be converged. If a resulting galaxy has negative total velocity
squared, its core is adjusted at fixed shared parameters to find a physical
prediction and a warning is emitted.

The script writes per-galaxy and combined fit metrics to
[`results/track_c_galaxy_summary.csv`](results/track_c_galaxy_summary.csv)
and plots up to the first four galaxies in
`track_c_galaxies/galaxy_rotation_comparison.png`. Optional modes append
`_global`, `_ripple`, `_global_ripple`, or `_zero_param` to both filenames.
The checked-in summaries and plots use all 175 real SPARC galaxies
(`source=sparc`) and 3,391 velocity measurements. The Version 5 results use
the public [Rotmod mirror at commit 84b581a](https://github.com/carsondowns-cte/Rotmod_LTG/tree/84b581a5a197975ee7b21314a82e843d1e748a07).
The combined objective sums
per-galaxy $\chi^2$ values; `ALL` rows count every fitted
parameter once. For $N$ galaxies, global uncut and cutoff fits use $N+1$
and $N+2$ parameters respectively, plus one for a shared ripple; NFW uses
$2N$. A per-galaxy ripple adds $N$ parameters. Individual shared-fit rows
leave parameter counts, reduced $\chi^2$, AIC and BIC blank because shared
parameters cannot be uniquely assigned to one galaxy. AIC is $\chi^2+2k$,
BIC is $\chi^2+k\ln n$, and reduced
$\chi^2$ is $\chi^2/(n-k)$; the information criteria omit a common
data-dependent likelihood constant and are comparable only on the same
data. They assume independent Gaussian errors with fixed variances and do
not include distance, inclination, baryonic, or correlated-error
uncertainties. A fitted cutoff at a search bound is not a measurement.
These exploratory benchmarks do not confirm a dark-matter replacement.

### Primary spiral-base comparison

This separate in-sample comparison varies the **primary** phase
$\theta_b=\ln(1+r/r_c)/\ln b$ for $b=\varphi,\sqrt2,2$ with no ripple.
The factor $1/\ln b$ is a constant phase-frequency scale on
$\ln(1+r/r_c)$, not a separately established physical effect. All bases
fit the same two halo parameters, SPARC baryonic templates and point errors;
distance, inclination and mass-to-light ratios are not fitted. Each uses
the existing smooth-fit bounds and six differential-evolution seeds
42, 44, 46, 48, 50 and 52, with identical local refinement; the lowest
physical locally converged result is retained. The multi-start search
differs from the single-start fits in the existing result tables.

| Primary base | Total $\chi^2$ | Median galaxy $\chi^2$ | 10%-trimmed mean $\chi^2$ | Fits at bounds |
| --- | ---: | ---: | ---: | ---: |
| $\varphi$ | 16936.215 | 9.935 | 27.471 | 10 |
| $\sqrt2$ | 19765.171 | 9.968 | 31.161 | 9 |
| $2$ | 15665.138 | 9.991 | 26.521 | 10 |

The trimmed mean removes 17 galaxies from each tail. All 3,150 global
searches reported convergence; one $\varphi$ local refinement for UGC01281
failed its tolerance, and a different successful start was selected. A fit
is at a bound if a log parameter is within $10^{-4}$ of its bound range.
Convergence does not prove a global optimum: additional seeds changed
individual fits, and the reported values depend on this search budget.

Paired $\varphi$ vs $\sqrt2$ wins/losses/ties are 73/100/2, and
$\varphi$ vs $2$ are 111/62/2. Two-sided Wilcoxon signed-rank statistics
are 7442 ($p=0.8993$) and 6454 ($p=0.1043$), respectively. Differences
within $10^{-8}\max(1,|\chi^2_\varphi|,|\chi^2_b|)$ are treated as ties;
the Wilcoxon test excludes these zeros. The p-values are unadjusted for
multiple comparisons. These are exploratory, in-sample comparisons, not
preregistered evidence for a preferred physical base.

For leave-one-galaxy-out totals, define $\Delta=\chi^2_\varphi-\chi^2_b$.
The full $\Delta$ is -2828.956 vs $\sqrt2$ and +1271.076 vs $2$; removing
any one galaxy gives ranges [-3019.724, -1912.783] and [820.949, 1500.569],
respectively. UGC02953 is most influential in both comparisons: removing it
gives -1912.783 and +820.949. Removing UGC06787 gives -2506.886 and
+1120.122; removing UGC09133 gives -2377.093 and +1038.303. Negative
$\Delta$ favors $\varphi$ in total $\chi^2$. The results do not consistently
favor one base across totals, robust summaries and paired tests.

The [per-galaxy fits](results/track_c_primary_base_comparison/per_galaxy.csv)
and [summary](results/track_c_primary_base_comparison/summary.json) cover
175 galaxies and 3,391 points. The run used Python 3.12.3, NumPy 2.5.5
and SciPy 1.18.1 with one BLAS thread, and the public Rotmod mirror at
[`carsondowns-cte/Rotmod_LTG` commit `84b581a`](https://github.com/carsondowns-cte/Rotmod_LTG/tree/84b581a5a197975ee7b21314a82e843d1e748a07).
Its 175 single-seed $\varphi$ fit scores agree with the existing SPARC
table within $10^{-5}$ relative/absolute tolerance. Reproduce using the
same local catalog (the output directory must not already exist):

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 track_c_galaxies/primary_base_comparison.py \
  --data-dir /path/to/Rotmod_LTG --output-dir /tmp/primary-base-results
```

### Ripple-period controls

For an exploratory test of the **ripple's** logarithmic period, run
`track_c_galaxies/ripple_controls.py` with local SPARC curves and the
published SPARC 2016 galaxy metadata table:

```sh
python3 track_c_galaxies/ripple_controls.py \
  --data-dir data/sparc --metadata /path/to/SPARC_Lelli2016c.mrt \
  --output results/track_c_ripple_controls.csv
```

It compares no ripple with fixed ripple bases $\varphi$, $\sqrt2$, and $2$,
using the same spiral profile, independently fitted ripple amplitudes, and
the same nuisance constraints for each model. The $\varphi$ in the
underlying spiral phase remains fixed in **all** controls: this tests the
ripple period, not whether the entire spiral requires $\varphi$. Distances
and inclinations use Gaussian constraints from the SPARC metadata; disk and
bulge mass-to-light ratios use illustrative Gaussian constraints
$0.5\pm0.1$ and $0.7\pm0.14$. The code profiles these nuisance parameters
rather than marginalizing them. It treats point errors as independent and
keeps the published baryonic template shapes fixed. Distance scales radii
and baryonic $v^2$, and inclination changes the predicted projected speed.
The predicted total $v^2$ is kept nonnegative through a derived minimum halo
amplitude, without clipping the prediction; that does not establish a
positive halo density.
The score is the velocity $\chi^2$ plus the four squared constraint
residuals, not an ordinary $\chi^2$, AIC, BIC, p-value, or Bayesian
evidence. The no-ripple model has one fewer free parameter per galaxy;
raw score wins do not penalize this difference. The population bounds and
optimization budget, local optima, approximate nuisance treatment, and
per-galaxy ripple amplitudes all limit interpretation. Each fit uses two
differential-evolution searches (seeds 42 and 44, population multiplier 8,
up to 240 iterations each), followed by local refinement. The output marks
whether either search met its tolerance and which parameters are at bounds;
meeting the tolerance does not prove a global optimum.

For the 175 galaxies and 3,391 points in the checked-in
[`track_c_ripple_controls.csv`](results/track_c_ripple_controls.csv):

| Ripple period base | Sum of constrained scores | Fits with neither search meeting tolerance |
| --- | ---: | ---: |
| None | 7225.44 | 12/175 |
| $\varphi$ | 6557.80 | 23/175 |
| $\sqrt2$ | 6692.98 | 24/175 |
| $2$ | 5993.76 | 24/175 |

Using lower individual constrained scores, $\varphi$ beats $\sqrt2$ in
91/175 galaxies and $2$ in 67/175; $2$ beats $\varphi$ in 108/175. The
$2$ model's total-score advantage over $\varphi$ is 564.04, of which
UGC06787 and UGC09133 contribute 482.58. UGC06787's fitted distance hits
its search bound. A post-hoc 600-iteration, population-12 search on these
two galaxies, UGC02487 and NGC2403 reproduced the earlier scores to two
decimals except for a worse $\varphi$ minimum on UGC09133, despite meeting
the search tolerance. This highlights sensitivity to individual galaxies
and local minima, not an independently validated preference. The no-ripple
fit is nested within each ripple fit and uses one fewer parameter, so a
lower ripple score alone does not demonstrate a real ripple.

These are exploratory in-sample comparisons, not preregistered or independent
validation: SPARC already informed the model. The control periods do not
exhaust possible alternatives, and no significance or false-alarm rate has
been calibrated. Correlated errors, possible double counting of inclination
uncertainty in published velocity errors, and changes in baryonic template
shape with inclination are not modeled. Inputs and provenance are described
in [`data/README.md`](data/README.md).

Regenerate the overview figure from the checked-in CSVs with
`python3 track_c_galaxies/plot_readme_overview.py`. The script validates that
the plotted models and controls cover the same galaxies and point count.

Combined results from the checked-in `ALL` rows (rounded to two decimals;
$k$ counts fitted parameters across all galaxies):

<details>
<summary>Historical per-galaxy, global, and zero-parameter V5 fit table</summary>

| Mode | Model | $k$ | $\chi^2$ | $\chi^2_{\rm red}$ | AIC | BIC | Galaxies with lower $\chi^2$ than NFW |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Per-galaxy | FVS uncut | 350 | 14715.43 | 4.84 | 15415.43 | 17560.54 | 137/175 |
| Per-galaxy | FVS spiral | 350 | 21263.77 | 6.99 | 21963.77 | 24108.88 | 126/175 |
| Per-galaxy | FVS cutoff | 525 | 13304.38 | 4.64 | 14354.38 | 17572.05 | 150/175 |
| Per-galaxy + ripple | FVS uncut + ripple | 525 | 13815.58 | 4.82 | 14865.58 | 18083.24 | 146/175 |
| Per-galaxy + ripple | FVS spiral + ripple | 525 | 15686.29 | 5.47 | 16736.29 | 19953.95 | 137/175 |
| Per-galaxy + ripple | FVS cutoff + ripple | 700 | 12764.78 | 4.74 | 14164.78 | 18454.99 | 153/175 |
| Global | FVS uncut | 176 | 104697.01 | 32.57 | 105049.01 | 106127.69 | 20/175 |
| Global | FVS cutoff | 177 | 91992.62 | 28.62 | 92346.62 | 93431.43 | 24/175 |
| Global + ripple | FVS uncut + ripple | 177 | 102595.78 | 31.92 | 102949.78 | 104034.59 | 20/175 |
| Global + ripple | FVS cutoff + ripple | 178 | 93925.01 | 29.23 | 94281.01 | 95371.95 | 27/175 |
| Zero-param V5 | Fibonacci-time spiral | 0 | 636717.67 | 187.77 | 636717.67 | 636717.67 | 3/175 |
| All comparisons | NFW (two parameters per galaxy) | 350 | 20325.75 | 6.68 | 21025.75 | 23170.86 | — |

</details>

Win counts compare each galaxy's raw $\chi^2$ with its NFW fit; they do not
penalize extra parameters. The smooth spiral beats the smooth uncut FVS in
60/175 galaxies, and the ripple spiral beats the uncut ripple in 70/175.
The smooth spiral has higher combined $\chi^2$, AIC and BIC than uncut FVS
and NFW; the ripple spiral is better than NFW on these combined metrics but
worse than uncut FVS with ripple. The ripple fits use one additional
parameter per galaxy. The fitted uncut and cutoff
variants have lower combined $\chi^2$, AIC and BIC than NFW, while these
budget-limited global fits are substantially worse. Oscillatory fit objectives
can have multiple minima; the searches do not establish global optima.
The CI reported global-search iteration and
local-refinement limits for both FVS models; the results do not establish a
global optimum. The cutoff ratios are near the upper search bound, and
UGC01281 required a core adjustment for physical predictions. In particular,
the worse reported global cutoff-with-ripple result does not imply that
adding a parameter intrinsically worsens the optimum.

For UGC01281 at 0.08 and 0.23 kpc, the uncorrected Version 5 total
$v^2$ is $-15.44$ and $-11.77\,({\rm km/s})^2$; the positivity correction
sets both to zero. Version 5 beats NFW on raw $\chi^2$ in 3/175 galaxies.
Neither the fitted shared law nor the phenomenological prescription is
independently validated.

Each updated plot shows the first four galaxies, not the entire catalog;
linked CSVs contain all 175 and the combined metrics.

<details>
<summary>Historical fit tables and plots retained for legacy scripts and CI</summary>

| Mode and summary | Checked-in comparison plot |
| --- | --- |
| [Per-galaxy](results/track_c_galaxy_summary.csv) | ![Per-galaxy SPARC fits](track_c_galaxies/galaxy_rotation_comparison.png) |
| [Per-galaxy + ripple](results/track_c_galaxy_summary_ripple.csv) | ![Per-galaxy SPARC fits with ripple](track_c_galaxies/galaxy_rotation_comparison_ripple.png) |
| [Global](results/track_c_galaxy_summary_global.csv) | ![Global SPARC fits](track_c_galaxies/galaxy_rotation_comparison_global.png) |
| [Global + ripple](results/track_c_galaxy_summary_global_ripple.csv) | ![Global SPARC fits with ripple](track_c_galaxies/galaxy_rotation_comparison_global_ripple.png) |
| [Zero-parameter V5 spiral](results/track_c_galaxy_summary_zero_param.csv) | ![Zero-parameter Version 5 SPARC comparison](track_c_galaxies/galaxy_rotation_comparison_zero_param.png) |

</details>

<details>
<summary>Historical seed-496 injection summary</summary>

The checked-in [injection summary](results/injection_summary.csv) records the
post-fix seed-496 run: 10/200 null and 42/200 echo trials at $p\le0.05$.

</details>

The catalog summary contains exploratory fixed-bin results, not calibrated
detection significances.

The GitHub Actions workflow runs the slow Track A gravitational-wave and
injection analyses only when manually dispatched with `run_gw` enabled
(default: false). It caches GWpy strain downloads, but GWOSC metadata and
data-quality requests still need network access. The workflow reports
online-analysis failures in its job summary without failing the offline
checks; inspect those step logs for network errors or analysis defects.

## Simulation results

The checked-in CSV files contain illustrative, dimensionless toy-model
outputs generated with the commands below:

| Output | Observations |
| --- | --- |
| [`operator_results.csv`](results/operator_results.csv) | Periodic centered-mirror toy with explicit Binet pairing, ten Fibonacci intervals with `dt_unit = 0.1`; the final unpaired partial-sum RMS is about 7.748 and paired RMS about 8.545. |
| [`waveform_results.csv`](results/waveform_results.csv) | The smooth and folded envelopes are sampled from 0 to 10 in steps of 0.1, with $\tau_0=1$, $\sigma=0.1$, and 10 terms. The smooth envelope reaches 2 at $t=1$ because the first two Fibonacci arrivals coincide; later sampled peaks at $t=2,3,5,8$ are approximately 1. |
| [`emergence_results.csv`](results/emergence_results.csv) | Two-mode coupling and phase sweep; peak candidates scored in both linear time and $u_{\text{exact}}$. |

Regenerate these files from the repository root with:

```sh
python3 simulation.py --mode operator --boundary periodic --binet-pairing --csv results/operator_results.csv
python3 simulation.py --mode waveform --csv results/waveform_results.csv
python3 simulation.py --mode emergence --sweep
```

The operator defaults to `--boundary open` and retains its previous
two-component output. The periodic option samples even and odd modes on a
64-point circle and applies the centered mirror $m s(\theta)=-s(-\theta)$.
Here `dt_unit` is the operator's $\tau_0$; `--tau-0` applies to waveform
mode. It records the spatial RMS of $\mathcal C_N$, the weighted increment
RMS, their ratio to the sum of increment norms, and wrapped reflected-phase
RMS (excluding near-zero amplitudes). The last increment is 5.5 and the
normalized sum is about 0.542; neither demonstrates convergence. An even
state cancels by construction. `--binet-pairing` adds a same-state
negative-index partner using $F_{-n}=(-1)^{n+1}F_n$: even-index pairs
cancel by construction, while odd-index pairs double. The CSV compares
paired and unpaired norms relative to cumulative increment norms; these
finite-sequence ratios are not proof of convergence or evidence for
negative-index dynamics. For the default ten steps the paired RMS is 8.545
with ratio 0.777, versus the unpaired RMS 7.748 and ratio 0.542.

`--mode emergence` tests a folded two-mode toy with prescribed
$A\to AB$, $B\to A$ intervals $\tau_0$ and $\varphi\tau_0$. The uncoupled
control's amplitudes relax but its phases drift with beat period
$\varphi^3\tau_0\approx4.236\tau_0$. Its original event-only detector has
0/37 matches: in fact, no eligible event can be within $0.25\tau_0$ of any
target, regardless of the dynamics.

The optional Kerr-type cubic term and folded, interval-dependent mode
exchange are a phenomenological nonlinear dimer, not a derived physical
mechanism. `--nonlinear-coupling 0.5` runs the uncoupled and selected
coupled case together; `--sweep` instead runs couplings
$g=(0,0.25,0.5,1,2)$ at initial offsets $(0,\pi/2,\pi,3\pi/2)$.
`--steps`, `--tau-0`, `--damping`, and `--csv PATH` set the substitution
generations, time scale, non-positive radial rate, and output path;
`--emergence-step` controls the maximum dimensionless integration step
(default 0.02). The default without either coupling option runs only the
uncoupled zero-offset case.

Both event-only and dense-sampled detectors use the same normalized
interference threshold 0.8 and strict neighboring-sample maxima, before
comparison to the 11 distinct in-window Fibonacci targets within
$0.25\tau_0$. $F_1=F_2=1$ counts once. The CSV's `sample_kind=event`
rows include every event; `continuous_peak` rows include the dense-sampled
peak candidates. `peak_count` and `matched_peak_count` describe event
peaks, while the `continuous_` columns describe dense peaks; summaries
repeat per run. Matched rows include their nearest target, time residual,
and phase offset. These are interference maxima, not measured escape flux.

The dense-sampled matched/total candidate counts for the four phase
offsets, in the order above, are:

| $g$ | $0$ | $\pi/2$ | $\pi$ | $3\pi/2$ |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 5/42 | 1/42 | 1/42 | 1/42 |
| 0.25 | 0/41 | 3/42 | 3/42 | 0/41 |
| 0.5 | 0/40 | 0/41 | 0/41 | 0/40 |
| 1 | 2/45 | 4/54 | 0/48 | 1/45 |
| 2 | 1/61 | 2/105 | 1/92 | 1/93 |

The five baseline coincidences come with 37 extra peaks; the imposed
golden-ratio beat itself has Fibonacci-related near-integer multiples.
They do not establish a Fibonacci-only sequence. Some $g=1,2$ counts
change when the integration step is halved, so these runs are not
converged; no chaos diagnosis was performed. Self-trapping and physical
escape remain unproven. See the emergence diagnostics in
[EXPLORATORY_NOTES.md](EXPLORATORY_NOTES.md).

The same peaks are also scored using the exact piecewise Fibonacci ruler
$u_{\text{exact}}$: individual matches satisfy
$|u_{\text{exact}}-\operatorname{round}(u_{\text{exact}})|\le0.25$.
Dense-sampled matched/scored counts are shown below; parentheses count
adjacent peak pairs whose individual matches advance by one integer:

| $g$ | $0$ | $\pi/2$ | $\pi$ | $3\pi/2$ |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 22/42 (1) | 23/42 (0) | 22/42 (1) | 23/42 (0) |
| 0.25 | 21/41 (0) | 22/42 (0) | 24/42 (1) | 20/41 (0) |
| 0.5 | 22/40 (2) | 21/41 (1) | 21/41 (1) | 19/40 (0) |
| 1 | 25/45 (3) | 29/54 (1) | 23/48 (0) | 24/45 (0) |
| 2 | 31/61 (1) | 56/105 (1) | 49/92 (1) | 48/92 (1) |

The last run excludes one peak before $\tau_0$, where the ruler is
undefined. The zero-offset uncoupled control's 22 matches cover seven
distinct knots, with just 1/41 adjacent pairs matching successive
integers. A warped match admits a growing physical-time window, so more
individual matches do not establish a Fibonacci-spaced sequence.
With the step halved to 0.01, the zero-offset warped counts change from
25/45 to 26/44 at $g=1$ and from 31/61 to 37/66 at $g=2$.
The checked-in results use step 0.02; strong-coupling estimates are not
converged.

The CSV records `u_exact`, `nearest_u_integer`, signed `u_residual` and
`u_match` for each eligible peak, plus `u_spacing`, its residual from
one, and flags for unit spacing and for two individually matched peaks
advancing one integer. The two pair criteria are distinct. Fields are
blank for non-peaks, pre-$\tau_0$ peaks, or the first eligible peak's
spacing. Repeated `event_u_` and `continuous_u_` summary columns use only
eligible peaks and adjacent eligible pairs; `matched_knot_count` counts
distinct integer knots. The ruler can use the next knot outside the
observation window, whereas the linear metric only uses in-window targets.
The 0.25 tolerance covers half of each coordinate unit; comparisons are
not calibrated for chance matches or repeated correlated peaks.

## GW150914 comparison

![Gated GW150914 H1 strain and Fibonacci template, lag correlations with background thresholds, and off-source peak histograms](analysis/gw150914_comparison.png)

The optional analysis requires network access to download the public Hanford
(H1) strain data. Install its dependencies and run it from the repository root:

```sh
python3 -m pip install -r requirements.txt
python3 analysis/compare_gw150914.py
```

The script whitens the 32-second strain segment, applies a 35–350 Hz
bandpass, and saves `analysis/gw150914_comparison.png`. It compares the
gated interval 0.015–0.115 seconds after GPS 1126259462.4 with oscillating
Fibonacci and periodic echo templates, evaluated at those same times
relative to the merger. The templates use $\tau_0 = GM/c^3$ for a 62-solar-mass remnant,
$\sigma = 2\tau_0$, $f_{\rm qnm}=250$ Hz, $\gamma=0.7$, and 13 terms,
with zero phase and the merger as time origin. The first two Fibonacci
arrivals coincide ($F_1=F_2=1$).

The same filtered segment supplies 50 non-overlapping off-source windows,
starting every 0.2 seconds from $t=-12$ to $t=-2.2$ seconds relative to the
merger. Each has the same number of samples as the on-source gate (410
samples at 4,096 Hz). Both templates are scanned over the same full set of
lags in every window. The reported background mean and sample standard
deviation describe the resulting peak *absolute* correlations; dashed lines
in the middle panel show their per-template 95th percentiles. The empirical
per-template p-value is $(1 + k)/51$, where $k$ is the number of background
peaks greater than or equal to the on-source peak. Its minimum is $1/51$;
only 50 nearby windows are used, so its resolution is coarse and its validity
depends on the off-source noise being representative of the on-source noise.

The correlation curves use mean-subtracted signals and full-window norms
at every lag, with zero padding outside the window. Positive lag means
the strain is delayed relative to the template. The waveform plot scales
each series independently. These normalized correlations are not calibrated
matched-filter SNRs: the templates are not PSD-whitened, and the merger is not
subtracted. Filtering the full segment can also leak merger power into the
gate, so gating alone does not guarantee isolation. The background accounts
for this fixed lag scan per template, but not for selecting between models,
choosing parameters after inspecting data, or other trials. Filtering may
also correlate neighboring noise windows. This is illustrative, not evidence
for echoes. The main `simulation.py` uses only the Python standard library.

**Periodic-template limitation:** With these parameters all 13 periodic
echo centers precede the gate (the last is at approximately 0.0040 s). Its
maximum unnormalized amplitude within the gate is only $2.37\times10^{-146}$,
versus $2.80\times10^{-2}$ for Fibonacci. Normalization magnifies this
near-zero Gaussian tail into a boundary-dominated shape; the periodic
comparison is therefore not a meaningful test of periodic echoes in the gate.

The checked-in figure was generated from the 4,096 Hz H1 LOSC V2 32-second
file [`H-H1_LOSC_4_V2-1126259446-32.hdf5`](https://github.com/farr/ringdown/blob/master/H-H1_LOSC_4_V2-1126259446-32.hdf5),
SHA-256 `6e6976e932074a3b4e4a398ed02c62e30fcaa2781811762caea04937133583f6`.
For that file:

<details>
<summary>Historical fixed-gate GW150914 comparison</summary>

| Template | Zero-lag Pearson $r$ | Peak absolute correlation | Peak lag (s) | Signed peak | Background mean | Background sample std | 95th percentile | Empirical p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Fibonacci | 0.048633 | 0.307045 | +0.002686 | -0.307045 | 0.251525 | 0.031434 | 0.290652 | 0.058824 |
| Periodic | 0.138997 | 0.200145 | +0.010986 | -0.200145 | 0.138008 | 0.017239 | 0.170761 | 0.019608 |

</details>

The normal script fetches the available GWOSC data, which may have a
different release version.

## Fibonacci time-warp test

> Historical tables below use the earlier fixed gate and sign-corrected
> statistic. They are **not** results from the adaptive delay-scanned pipeline.

![Detector-aligned GW150914 H1 and L1 warped strains, individual power spectra and paired coincidence spectrum](analysis/gw150914_fib_warp.png)

The table below is from the historical
[19 December 2026 analysis workflow](https://github.com/synthesis496/FTF-BH/actions/runs/50452716972),
using GWOSC open data and per-window data-quality checks. The figure is
refreshed by the workflow and may reflect a later analysis.

Run the independent analysis after installing `requirements.txt`:

```sh
python3 analysis/fibonacci_time_warp.py
# Or use local GWOSC-format HDF5 or text.gz files with at least 128 seconds:
python3 analysis/fibonacci_time_warp.py --h1-data /path/to/H1.hdf5 --l1-data /path/to/L1.hdf5
# Skip online GWOSC flag queries for offline workflows:
python3 analysis/fibonacci_time_warp.py --skip-dq
# Run the analysis tests:
python3 -m unittest discover -s analysis
```

For each detector the script fetches GWOSC data unless a local file is
specified, then uses the common 128-second GPS interval 1126259350–1126259478.
The 32-second files used for the earlier H1 comparison are too short. Ringdown
subtraction and quality masks are anchored to each detector's own merger GPS
(H1: 1126259462.4000; L1: 1126259462.3931), with a zero delay range for each
quality mask. Both `scan_windows` calls retain 1126259462.4000 (H1) as their
shared reference so the detectors use the same warped grid; the joint
analysis scans the L1 delay relative to H1. The strain panel shows zero
delay. Each detector is whitened, a damped sinusoid is subtracted, and the
residual is bandpassed at 35–350 Hz. The fit precedes the bandpass so that high-QNM
events such as GW151226 are not fitted after their ringdown frequency has
been filtered away. The predictor uses detector-frame mass and spin:

$$f_{\rm qnm}={c^3\over2\pi GM_{\rm det}}
 [1.5251-1.1568(1-\chi)^{0.1292}], \qquad
 M_{\rm det}=M_{\rm source}(1+z).$$

The frequency bounds are $0.65$–$1.35\,f_{\rm qnm}$; the 3–25 ms fit
window and 1–20 ms damping bounds are scaled by the event's Kerr timescale
relative to the 62-solar-mass, spin-0.67 reference. The gate starts at
$0.015\,\tau_{\rm Kerr}/\tau_{\rm ref}$ seconds and spans five exact
Fibonacci coordinates. It is Tukey-tapered ($\alpha=0.1$) and upsampled
eightfold; a denser warped grid is low-pass filtered before decimation to
$\Delta u=0.005$. Frequencies above the final 100 cycles/$u$ Nyquist are
therefore suppressed, not recovered.

Up to 500 paired pre-merger windows start at $-104$ s. Their spacing is at
least 0.2 s and increases to prevent overlapping the entire $\pm10$ ms
delay-scanned gate; high-mass events therefore use fewer windows. Their spectra define
the mean and pointwise 95th- and 99th-percentile backgrounds after a paired
five-sigma RMS/peak-amplitude veto. The on-source window and each paired
background use the same thresholds, estimated symmetrically from the
quality-passing windows and the on-source window; a failed on-source veto
aborts that event rather than reporting a p-value. For L1, the largest RMS
and peak over the complete delay scan are used. When fetching open data, both the
detector's `DATA` and `NO_CBC_HW_INJ` flags must cover the on-source fit
interval and the entire scanned gate. Each off-source window must be covered
by both flags in both detectors over the full scan range;
otherwise its paired trial is excluded before the glitch veto. Strain must
cover the full requested segment without nonfinite values or gaps.
`--skip-dq` bypasses online flag checks; local files are not checked against
GWOSC flags. Filtering the whole segment can still spread nearby bad data
into an otherwise clean gate.

The coordinate is an exact piecewise-linear ruler, not a logarithm:
distinct physical arrivals $F_n\tau_{\rm Kerr}=(1,2,3,5,8,13,\ldots)\tau_{\rm Kerr}$ map to
integer coordinates $u_{\rm exact}=1,2,3,4,5,6,\ldots$. The physical arrival
sequence itself remains $F_n=(1,1,2,3,5,8,\ldots)$; $F_1=F_2=1$ is retained
as two coincident contributions at the first arrival. Only the interpolation
knots are deduplicated because a monotonic coordinate cannot assign two
different positions to the same physical time. The plot marks arrivals in
the gated interval as $F_{10}=55$, $F_{11}=89$, $F_{12}=144$, $F_{13}=233$,
and $F_{14}=377$ in the historical fixed-gate figure.

The historical run had 955 warped samples spanning 0.015000–0.149991 s.
The nearest Fourier bin to $k_u=1$ is 1.047120 cycles/$u$ (bin spacing
0.209424); all 500 paired background windows survived the quality and
glitch vetoes.

<details>
<summary>Historical fixed-gate, pre-delay-scan GW150914 statistics</summary>

| Statistic | On-source | Background mean | 95th percentile | 99th percentile | Exceedances | Empirical p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| H1 normalized PSD | 4.72270 | 1.00000 | 2.75302 | 4.53252 | 4/500 | 5/501 = 0.009980 |
| L1 normalized PSD | 5.45453 | 1.00000 | 3.12925 | 4.50259 | 1/500 | 2/501 = 0.003992 |
| H1+L1 coherent CSD z-score | 7.18119 | 0.00000 | 1.64308 | 2.62959 | 0/500 | 1/501 = 0.001996 |

</details>

Each detector's power is a mean-subtracted, Hann-windowed one-sided PSD
divided by its off-source mean. The joint value is in off-source standard
deviations.
The historical joint statistic was the sign-corrected cross spectrum
$-\operatorname{Re}[F_{\rm H1}(k_u)F_{\rm L1}^*(k_u)]$, centered on and
divided by its paired off-source standard deviation. H1/L1 power is still
normalized by the corresponding off-source mean. The current pipeline
instead maximizes $|\operatorname{Re}[F_{\rm H1}F_{\rm L1}^{*}]|$ over
21 physical L1 time shifts from $-10$ to $+10$ ms, separately at each
frequency. The same scan and normalization are used for each paired
background trial. This is phase-sensitive and allows either relative
polarity, but it does not fit the detectors' full sky-dependent antenna
responses or arbitrary phase offsets. The fixed-bin empirical
p-value is $(1+k)/(N_{\rm clean}+1)$, where $k$ is the number of retained
paired windows at least as large as on-source and $N_{\rm clean}$ is the
number left after the paired glitch veto. These catalog p-values still
depend on the off-source windows representing the fitted on-source noise;
the synthetic end-to-end calibration below does not calibrate catalog data.

**Methodological controls and limits:** The adaptive start gate, fitted
ringdown subtraction, and Tukey taper reduce direct merger contamination and
edge transients; imperfect fitting and leakage introduced by
whitening/bandpass filtering can still leave residuals. The piecewise ruler places every *distinct*
Fibonacci arrival exactly one coordinate unit after the previous one from
the first knot, avoiding the asymptotic error of the logarithmic
approximation. The coincident $F_1=F_2$ physical contributions remain intact.
Eightfold resampling improves interpolation before nonlinear warping but
does not add measured information. At $\Delta u=0.005$, the uniform-grid
Nyquist is 100 cycles/$u$; the adaptive warp is low-pass filtered before
decimation, which suppresses higher warped frequencies rather than retaining
them.
Data-quality/hardware-injection flags and a paired five-sigma RMS/peak veto
are now applied, although the finite clean-window background may still be
non-representative. The H1–L1 statistic scans a bounded relative delay and either sign. Finite window
resolution, residual filtering/ringdown leakage, imperfect data-quality
coverage for supplied local files, and uncorrected searches over frequencies,
windows, parameters, or tests remain limitations. This is an exploratory
diagnostic, not evidence for echoes or a calibrated detection significance.

## Multi-Event Stacking Test

![Individual event H1+L1 warped spectra, four-event stack and 95th/99th percentile background thresholds](analysis/multi_event_comparison.png)

The unified scanner below uses approximations derived from GWTC-2.1
source-frame remnant masses and redshifts, together with remnant spins. The
timescale is the Kerr value
$\tau_{\rm Kerr}=\frac{GM}{c^3}\left(1+\sqrt{1-\chi^2}\right)$
(see [THEORY.md](./THEORY.md)); $\chi=0$ recovers a Schwarzschild scale of
$2GM/c^3$, i.e. twice the earlier $\tau_0=GM/c^3$ convention.

The **historical** figure and table show the same
[19 December 2026 workflow run](https://github.com/synthesis496/FTF-BH/actions/runs/50452716972);
the full-precision values are in
[`results/archive/multi_event_summary.csv`](results/archive/multi_event_summary.csv). Each
event's statistic is the coherent cross-spectrum z-score, with the retained
background count shown after the data-quality and glitch vetoes.

<details>
<summary>Historical fixed-gate multi-event table</summary>

| Event | Remnant mass ($M_\odot$) | Spin $\chi$ | $\tau_{\rm Kerr}$ (s) | $k_u$ bin | On-source | Background mean | 95th pct. | 99th pct. | Exceedances | Empirical p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GW150914 | 62.0 | 0.67 | 0.000532083 | 1.043841 | 4.263906 | 0.000000 | 1.603898 | 2.695159 | 0/500 | 0.001996 |
| GW151226 | 20.8 | 0.74 | 0.000171359 | 1.052632 | 1.762503 | 0.000000 | 1.600829 | 3.070112 | 20/498 | 0.042084 |
| GW170104 | 48.7 | 0.64 | 0.000424183 | 1.047120 | 1.185107 | 0.000000 | 1.631108 | 2.767364 | 40/500 | 0.081836 |
| GW170814 | 53.2 | 0.70 | 0.000449167 | 1.052632 | -0.113824 | 0.000000 | 1.741969 | 3.032250 | 288/499 | 0.578000 |
| Four-event stack | — | — | — | 1.043841 | 1.760902 | -0.001397 | 0.831622 | 1.292774 | 1/497 | 0.004016 |

</details>

Fisher's combined result for the four individual event p-values is
$X^2=24.871810$ (8 degrees of freedom), $p=0.001634$. It is an approximate
combination: the empirical p-values are discrete, and their independence is
not established.

The stack includes GW150914, the event that motivated the test, so the
other-event results are the relevant generalization check. This fixed-bin
test is exploratory and does not account for prior choices or searches.

The unified scanner analyzes the initial four events and GW190521,
GW190519_153544, GW190706_222641 and GW190828_063405. It reports separate
initial, O3 and combined stacks in
[`results/catalog_summary.csv`](results/catalog_summary.csv) and
[`analysis/catalog_comparison.png`](analysis/catalog_comparison.png).

![Adaptive delay-scanned event spectra and three catalog stacks](analysis/catalog_comparison.png)

The checked-in catalog summary gives the following results at
$k_u=0.999001$ (values rounded to six decimal places):

| Event or stack | z-score | Clean windows | Empirical p |
| --- | ---: | ---: | ---: |
| GW150914 | 1.915097 | 500 | 0.035928 |
| GW151226 | -1.024364 | 500 | 0.880240 |
| GW170104 | 0.286138 | 500 | 0.301397 |
| GW170814 | -1.149069 | 499 | 0.924000 |
| GW190521 | 0.815385 | 171 | 0.232558 |
| GW190519_153544 | -1.225133 | 292 | 0.969283 |
| GW190706_222641 | -1.177157 | 245 | 0.959350 |
| GW190828_063405 | 7.654011 | 498 | 0.002004 |
| Initial four | 0.006951 | 499 | 0.480000 |
| O3 four | 1.516777 | 169 | 0.017647 |
| Combined eight | 0.761864 | 169 | 0.035294 |

These are exploratory fixed-bin results, not detection significances. The
approximate Fisher p-values are 0.304651, 0.050326 and 0.070673 for the three
stacks respectively.

Supply local GWOSC-format HDF5 files named
`EVENT_H1.hdf5` and `EVENT_L1.hdf5` if desired; each must cover the 128-second
interval starting 112 seconds before the integer part of the reference GPS.
The O3 catalog GPS lookup still requires network access.

```sh
python3 -m pip install -r requirements.txt
python3 analysis/catalog_scanner.py
# Or: python3 analysis/catalog_scanner.py --data-dir /path/to/strain
# Skip online GWOSC flag queries for offline workflows:
python3 analysis/catalog_scanner.py --skip-dq
python3 -m unittest discover -s analysis
```

The CSV reports each event's reference times, data interval, mass, spin, $\tau_{\rm Kerr}$,
test bin, statistic, background percentiles, exceedances and empirical
p-value, plus the stacked and Fisher results. GWOSC's default release may
change; retain the exact input files and software versions for reproduction.

Each event uses the preceding single-event procedure, including up to 500 paired
pre-merger windows, data-quality flags for fetched data, ringdown subtraction,
the same whitening and bandpass, adaptive gate, Tukey taper, eightfold
upsampling and $\Delta u=0.005$. Its on-source H1+L1 statistic is the
delay-scanned absolute real cross-spectrum normalized by its paired background
standard deviation. Each individual p-value uses the nearest native FFT bin
to $k_u=1$ and $(1+\text{exceedances})/(N_{\rm clean}+1)$.
The differing masses produce slightly different native frequency grids:
for each stack, on-source spectra and every paired trial are linearly
interpolated onto its first event's FFT grid within their shared frequency range.
The stack averages the event statistics, pairing clean background
windows by their window indices across events (the physical offsets can
differ); its p-value uses the same exceedance formula at the first event's
grid bin nearest $k_u=1$. The Fisher statistic
$-2\sum\log p_i$ combines the individual native-bin p-values, with
a chi-square tail with twice the number of events reported separately.

The Fisher tail is approximate: it assumes independent continuous uniform
null p-values, whereas these empirical p-values are discrete and their
independence is not established. The stack likewise assumes the chosen
background windows represent on-source noise despite the data-quality checks
and glitch veto. GW150914 motivated the test, so
including it in the combined statistics is not an independent replication,
and these results do not account for prior choices or other searches.
Residuals from imperfect ringdown fitting and filtering can still leak power
into the gate. In the historical fixed-gate runs the 100 cycles/$u$ Nyquist was above the estimated
mapped 350 Hz band edges (about 26.82 cycles/$u$ for the GW150914 Kerr-scale
analysis and 21.38 for GW170104), addressing the previous grid-aliasing limitation. The analysis is
exploratory, not a calibrated detection claim.

## Synthetic null and injection validation

```sh
python3 analysis/injection_test.py
```

The deterministic study uses 200 paired noise realizations per condition
(seed 496), independent Gaussian H1/L1 noise, a known 6.9 ms detector delay
and opposite sign. A 250 Hz, 4 ms ringdown is added before the ringdown fit,
35–350 Hz bandpass, adaptive warp and glitch veto.
The injected peak ringdown amplitude is 5 times the pre-bandpass noise
standard deviation (optimal white-noise SNR approximately 10.85 per
detector). The echo condition adds Gaussian packets at $F_n\tau_{\rm Kerr}$
with width $2\tau_{\rm Kerr}$, amplitudes $5(0.7)^n$, and carrier 250 Hz.
This tests one phenomenological waveform, not all GR ringdowns or echoes.
The finite width $\sigma=2\tau_{\text{Kerr}}$ and damping $\gamma^n$
spread the warped-template spectrum: the noiseless, bandpassed and warped
echo template generated by `analysis/injection_test.py` has about 46% of
its power in $k_u\in[0.2,1)$, with its largest bin near $k_u=0.60$.
This is a property of the injected waveform and processing, not a result
from observed gravitational-wave data. Section 6 of
[`THEORY.md`](THEORY.md) describes the implemented broadband integration
over $k_u\in[0.2,1.5]$; independent preregistered calibration remains
necessary.
For each trial the first 100 off-source windows estimate the two PSDs and
the five-sigma RMS/peak thresholds. The thresholds are applied to both the
on-source window and the remaining paired background windows. PSD estimates
and veto thresholds are shared by the on-source and held-out scores; the
window sets do not overlap, although filtering the full segment can correlate
them. In each detector the complex Hann-windowed Fourier data are projected
against the conjugate of the known warped echo template with inverse-PSD
weights over available bins in $k_u\in[0.2,1.5]$. The statistic is minus the
real part of the product of the H1 projection and conjugate L1 projection,
normalized by the template norms. This includes cross-bin phase information;
the plot's fixed-delay CSD spectrum is only a diagnostic.

The off-source scores give a per-trial z-score. Because ringdown fitting is
performed at the on-source time but not in the off-source windows, those
windows alone need not calibrate that score. The study generates 500
independent, end-to-end null realizations, including ringdown injection and
fitting, and uses the surviving null z-scores to calculate
$p=(1+\mathrm{exceedances})/(1+N_{\rm calibration})$ for separate evaluation
trials. This propagates finite PSD-estimation variation through the same
pipeline rather than assuming a Student distribution. A vetoed evaluation
trial counts as a non-detection; z-score summaries exclude vetoed trials.
The statistic uses the **known injected echo waveform** and detector delay,
not a blind delay or waveform search. The reference ensemble is specific
to the simulated noise and ringdown model.

The optional `--parity-diagnostic` reports an odd-versus-even warped-template
cross-projection contrast. It is an exploratory test of a proposed pattern,
not evidence that negative-index partners exist: Binet's identity alone
does not imply the required state or phase relation, and the two templates
can overlap. The optional dimer surrogate modulates each echo's $\gamma^n$
amplitude by the interpolated `mode_1_amplitude` and its phase by the
unwrapped `phase_lock_residual_rad` of a selected emergence run, interpolated
in units of that run's $\tau_0$. Event-sampled phases can alias, and this
prescription is a toy coupling, not a derived gravitational waveform.
The profile must cover all included echo arrivals; select a run explicitly
when the CSV contains multiple couplings:

```sh
python3 simulation.py --mode emergence --steps 12 --nonlinear-coupling 1 --csv /tmp/emergence.csv
python3 analysis/injection_test.py --dimer-profile /tmp/emergence.csv --dimer-coupling 1 --parity-diagnostic
```

The optional run writes separate `injection_dimer_summary.csv` and
`injection_dimer_results.png` files, leaving the default results untouched.

![Null and echo injection z-score distributions and mean spectra](analysis/injection_test_results.png)

<details>
<summary>Historical seed-496 injection baseline counts</summary>

The post-fix deterministic run (seed 496; 200 evaluation trials per
condition; 500 calibration trials) yielded **10/200 null** trials at
$p\le0.05$ (5.0%; 95% exact-binomial interval [0.024, 0.090]) and **42/200
echo** trials (21.0%; [0.156, 0.273]). The calibration retained 495/500
null realizations; 0 null and 1 echo evaluation trial were vetoed and
counted as non-detections. These intervals condition on the shared simulated
calibration sample. For comparison, the pre-fix run yielded 16/200 null
(8.0%; [0.046, 0.127]) and 48/200 echo (24.0%; [0.183, 0.305]) trials,
with 4 null and 3 echo trials vetoed. These are historical pre-fix results;
the checked-in [`results/injection_summary.csv`](results/injection_summary.csv)
now contains the post-fix values above.

This single-seed synthetic run hits 10/200 null trials (5.0%), but does not
calibrate observational catalog data or blind searches; its recovery
fraction is not a detection significance or an unbiased sensitivity
estimate. The method uses a fixed synthetic waveform and known delay; the
statistic and band were motivated by earlier injections, so this is not a
preregistered blind-search calibration. Independent Gaussian noise,
fitted ringdown subtraction, finite off-source and calibration windows, and
this single injected waveform limit generalization. The exact checked-in
summary artifact is linked above.

</details>

## Out-of-sample O3 catalog diagnostic

The O3 stack is produced by `analysis/catalog_scanner.py` alongside the
initial and combined stacks. Inputs below are GWTC-2.1 source-frame remnant
mass and redshift point estimates, multiplied to approximate detector-frame
mass, with the published final-spin point estimate. Products of marginal
medians need not equal detector-frame posterior medians; uncertainties and
correlations are not propagated. See the
[GWTC-2.1 event pages](https://gwosc.org/eventapi/html/GWTC-2.1-confident/).

| Event | Source remnant mass ($M_\odot$) | Redshift | Spin |
| --- | ---: | ---: | ---: |
| GW150914 | 61.5 | 0.10 | 0.68 |
| GW151226 | 20.7 | 0.10 | 0.75 |
| GW170104 | 47.5 | 0.22 | 0.67 |
| GW170814 | 53.2 | 0.13 | 0.72 |
| GW190521 | 147.4 | 0.56 | 0.62 |
| GW190519_153544 | 100.0 | 0.45 | 0.79 |
| GW190706_222641 | 107.3 | 0.60 | 0.78 |
| GW190828_063405 | 54.3 | 0.38 | 0.74 |

GWOSC `event_gps` supplies one catalog reference time, **not** individual
detector arrival times. This diagnostic uses that same time for both
detectors as the starting point and scans their relative delay, without
fitting a common geocentric-to-detector offset or event-specific antenna
responses. The ringdown fit itself is anchored to that common reference,
not refitted per trial delay; residual merger leakage remains possible.
Timing precision, response, ringdown modeling and mass uncertainties can
affect the outcome. The events and results are publicly known, so
this is an out-of-sample check, **not a genuinely blinded study**. As above,
background representativeness, trials and Fisher's independence assumptions
limit interpretation.

The **historical** [19 December 2026 workflow run](https://github.com/synthesis496/FTF-BH/actions/runs/50456019711)
generated the following pre-scan exploratory output. **The reported p-values are not
calibrated detection significances** given the timing, phase, waveform and
selection limitations above.

![Out-of-sample event spectra and stack](analysis/blind_gwtc3_comparison.png)

<details>
<summary>Historical pre-scan O3 event table</summary>

| Event | $k_u$ bin | Cross-spectrum z-score | Exceedances | Empirical p |
| --- | ---: | ---: | ---: | ---: |
| GW190521 | 1.051525 | 16.356625 | 0/499 | 0.002000 |
| GW190519_153544 | 1.044932 | -0.078562 | 284/497 | 0.572289 |
| GW190706_222641 | 1.048218 | 0.765120 | 80/499 | 0.162000 |
| GW190828_063405 | 1.052632 | 13.128397 | 0/499 | 0.002000 |
| Four-event stack | 1.051525 | 7.555580 | 0/494 | 0.002020 |

</details>

Fisher's approximate combination gives $X^2=29.614972$ and $p=0.000247$.
Full-precision results, background thresholds and GPS references are in
[`results/archive/blind_gwtc3_summary.csv`](results/archive/blind_gwtc3_summary.csv).


## Citation

Use [`CITATION.cff`](CITATION.cff) or GitHub's **Cite this repository**
interface for `v1.1.1`. The DOI below is version-specific; the Zenodo
concept DOI is `10.5281/zenodo.25391224`.

Bunloed, C. (2026). FTF-BH: Fibonacci-Time Black Hole (Version v1.1.1) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25587298

The archived version-specific DOI for `v1.1.0` is
[`10.5281/zenodo.25493882`](https://doi.org/10.5281/zenodo.25493882).
The [`v1.0.0` superseded baseline archive](https://doi.org) remains distinct
from the current concept DOI and archived `v1.1.0` version DOI.
