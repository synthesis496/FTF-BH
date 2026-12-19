# FTF-BH (Fibonacci-Time Black Hole)

FTF-BH explores a hypothesis that post-merger black hole gravitational-wave
echoes could have Fibonacci-spaced arrival times. This repository provides
toy simulations and an illustrative comparison with GW150914 strain data.

**Scientific disclaimer:** This is an exploratory, speculative model, not an
established description of black holes or evidence that echoes exist.

See [THEORY.md](./THEORY.md) for the full mathematical formulation and
working equations.

## Quick Start / Usage

From the repository root, run the simulations or the standard-library tests:

```sh
python3 simulation.py --mode operator
python3 simulation.py --mode waveform
python3 -m unittest discover
```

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

| Template | Zero-lag Pearson $r$ | Peak absolute correlation | Peak lag (s) | Signed peak | Background mean | Background sample std | 95th percentile | Empirical p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Fibonacci | 0.048633 | 0.307045 | +0.002686 | -0.307045 | 0.251525 | 0.031434 | 0.290652 | 0.058824 |
| Periodic | 0.138997 | 0.200145 | +0.010986 | -0.200145 | 0.138008 | 0.017239 | 0.170761 | 0.019608 |

The normal script fetches the available GWOSC data, which may have a
different release version.

## Fibonacci time-warp test

![Detector-aligned GW150914 H1 and L1 warped strains, individual power spectra and paired coincidence spectrum](analysis/gw150914_fib_warp.png)

The figure and results below are from the
[19 December 2026 analysis workflow](https://github.com/synthesis496/FTF-BH/actions/runs/50452716972),
using GWOSC open data and the current per-window data-quality checks.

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
The 32-second files used for the earlier H1 comparison are too short. H1 is
aligned to GPS 1126259462.4000 and L1 to GPS 1126259462.3931, 6.9 ms earlier.
L1 is sign-inverted in the strain plot; the joint spectrum applies the
corresponding sign correction.
Each detector is whitened and bandpassed at 35–350 Hz, gated at 0.015–0.150 s
relative to its own merger time, Tukey-tapered ($\alpha=0.1$), and upsampled
8x before interpolation onto a uniform $\Delta u=0.005$ grid. A bounded
damped sinusoid is fit over 3–25 ms after merger (with frequency 200–300 Hz
and damping time 1–20 ms) and subtracted from all post-merger samples before
warping.

The same processing is applied to 500 paired, non-overlapping pre-merger
windows using offsets $-104.0,-103.8,\ldots,-4.2$ s relative to each
detector's merger time, with the same 0.015–0.150 s gate applied at each
offset. Thus the last window ends about 4.05 s before merger. Windows are
aligned across detectors using the same 6.9 ms delay, and their spectra define
the mean and pointwise 95th- and 99th-percentile backgrounds after a paired
five-sigma RMS/peak-amplitude veto. When fetching open data, both the
detector's `DATA` and `NO_CBC_HW_INJ` flags must cover the entire on-source
gate. Each off-source window must be covered by both flags in both detectors;
otherwise its paired trial is excluded before the glitch veto. Strain must
cover the full requested segment without nonfinite values or gaps.
`--skip-dq` bypasses online flag checks; local files are not checked against
GWOSC flags. Filtering the whole segment can still spread nearby bad data
into an otherwise clean gate.

The coordinate is an exact piecewise-linear ruler, not a logarithm:
distinct physical arrivals $F_n\tau_0=(1,2,3,5,8,13,\ldots)\tau_0$ map to
integer coordinates $u_{\rm exact}=1,2,3,4,5,6,\ldots$. The physical arrival
sequence itself remains $F_n=(1,1,2,3,5,8,\ldots)$; $F_1=F_2=1$ is retained
as two coincident contributions at the first arrival. Only the interpolation
knots are deduplicated because a monotonic coordinate cannot assign two
different positions to the same physical time. The plot marks arrivals in
the gated interval as $F_{10}=55$, $F_{11}=89$, $F_{12}=144$, $F_{13}=233$,
and $F_{14}=377$.

The latest run has 955 warped samples spanning 0.015000–0.149991 s.
The nearest Fourier bin to $k_u=1$ is 1.047120 cycles/$u$ (bin spacing
0.209424); all 500 paired background windows survived the quality and
glitch vetoes.

| Statistic | On-source | Background mean | 95th percentile | 99th percentile | Exceedances | Empirical p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| H1 normalized PSD | 4.72270 | 1.00000 | 2.75302 | 4.53252 | 4/500 | 5/501 = 0.009980 |
| L1 normalized PSD | 5.45453 | 1.00000 | 3.12925 | 4.50259 | 1/500 | 2/501 = 0.003992 |
| H1+L1 coherent CSD z-score | 7.18119 | 0.00000 | 1.64308 | 2.62959 | 0/500 | 1/501 = 0.001996 |

Each detector's power is a mean-subtracted, Hann-windowed one-sided PSD
divided by its off-source mean. The joint value is in off-source standard
deviations.
The current joint statistic is the sign-corrected cross spectrum
$-\operatorname{Re}[F_{\rm H1}(k_u)F_{\rm L1}^*(k_u)]$, centered on and
divided by its paired off-source standard deviation. H1/L1 power is still
normalized by the corresponding off-source mean. The fixed-bin empirical
p-value is $(1+k)/(N_{\rm clean}+1)$, where $k$ is the number of retained
paired windows at least as large as on-source and $N_{\rm clean}$ is the
number left after the background glitch veto.

**Methodological controls and limits:** The 15 ms start gate, fitted
ringdown subtraction, and Tukey taper reduce direct merger contamination and
edge transients; imperfect fitting and leakage introduced by
whitening/bandpass filtering can still leave residuals. The piecewise ruler places every *distinct*
Fibonacci arrival exactly one coordinate unit after the previous one from
the first knot, avoiding the asymptotic error of the logarithmic
approximation. The coincident $F_1=F_2$ physical contributions remain intact.
Eightfold resampling improves interpolation before nonlinear warping but
does not add measured information. At $\Delta u=0.005$, the uniform-grid
Nyquist is 100 cycles/$u$, above the approximately 26.82 cycles/$u$ mapped
350 Hz edge for the GW150914 Kerr-scale stack (the single-event
$\tau_0=GM/c^3$ mapping is approximately 24.90 cycles/$u$), addressing the
previous passband aliasing concern.
Data-quality/hardware-injection flags and a paired five-sigma RMS/peak veto
are now applied, although the finite clean-window background may still be
non-representative. The H1–L1 statistic is phase-coherent and uses the
opposite sign expected for this event's detector orientation. Finite window
resolution, residual filtering/ringdown leakage, imperfect data-quality
coverage for supplied local files, and uncorrected searches over frequencies,
windows, parameters, or tests remain limitations. This is an exploratory
diagnostic, not evidence for echoes or a calibrated detection significance.

## Multi-Event Stacking Test

![Individual event H1+L1 warped spectra, four-event stack and 95th/99th percentile background thresholds](analysis/multi_event_comparison.png)

The fixed four-event catalog uses published remnant masses, remnant
dimensionless spins and detector merger times, with no parameter fitting. The
timescale is the Kerr value
$\tau_{\rm Kerr}=\frac{GM}{c^3}\left(1+\sqrt{1-\chi^2}\right)$
(see [THEORY.md](./THEORY.md)); $\chi=0$ recovers a Schwarzschild scale of
$2GM/c^3$, i.e. twice the earlier $\tau_0=GM/c^3$ convention.

The figure and table show the same
[19 December 2026 workflow run](https://github.com/synthesis496/FTF-BH/actions/runs/50452716972);
the full-precision values are in
[`results/multi_event_summary.csv`](results/multi_event_summary.csv). Each
event's statistic is the coherent cross-spectrum z-score, with the retained
background count shown after the data-quality and glitch vetoes.

| Event | Remnant mass ($M_\odot$) | Spin $\chi$ | $\tau_{\rm Kerr}$ (s) | $k_u$ bin | On-source | Background mean | 95th pct. | 99th pct. | Exceedances | Empirical p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GW150914 | 62.0 | 0.67 | 0.000532083 | 1.043841 | 4.263906 | 0.000000 | 1.603898 | 2.695159 | 0/500 | 0.001996 |
| GW151226 | 20.8 | 0.74 | 0.000171359 | 1.052632 | 1.762503 | 0.000000 | 1.600829 | 3.070112 | 20/498 | 0.042084 |
| GW170104 | 48.7 | 0.64 | 0.000424183 | 1.047120 | 1.185107 | 0.000000 | 1.631108 | 2.767364 | 40/500 | 0.081836 |
| GW170814 | 53.2 | 0.70 | 0.000449167 | 1.052632 | -0.113824 | 0.000000 | 1.741969 | 3.032250 | 288/499 | 0.578000 |
| Four-event stack | — | — | — | 1.043841 | 1.760902 | -0.001397 | 0.831622 | 1.292774 | 1/497 | 0.004016 |

Fisher's combined result for the four individual event p-values is
$X^2=24.871810$ (8 degrees of freedom), $p=0.001634$. It is an approximate
combination: the empirical p-values are discrete, and their independence is
not established.

The stack includes GW150914, the event that motivated the test, so the
other-event results are the relevant generalization check. This fixed-bin
test is exploratory and does not account for prior choices or searches.

Run the analysis with access to GWOSC, or provide local GWOSC-format HDF5
files named `GW150914_H1.hdf5`, `GW150914_L1.hdf5`, and so on for all four
events. Each file must cover the 128-second interval starting 112 seconds
before the integer part of that event's H1 merger GPS time.

```sh
python3 -m pip install -r requirements.txt
python3 analysis/multi_event_stack.py
# Or: python3 analysis/multi_event_stack.py --data-dir /path/to/strain
# Skip online GWOSC flag queries for offline workflows:
python3 analysis/multi_event_stack.py --skip-dq
python3 -m unittest discover -s analysis
```

After a successful run the script writes
`analysis/multi_event_comparison.png` and `results/multi_event_summary.csv`.
The CSV reports each event's detector times, data interval, mass, spin, $\tau_{\rm Kerr}$,
test bin, statistic, background percentiles, exceedances and empirical
p-value, plus the stacked and Fisher results. GWOSC's default release may
change; retain the exact input files and software versions for reproduction.

Each event uses the preceding single-event procedure, including 500 paired
pre-merger windows, data-quality flags for fetched data, ringdown subtraction,
the same whitening and bandpass, 15–150 ms gate, Tukey taper, eightfold
upsampling and $\Delta u=0.005$. Its on-source H1+L1 statistic is the
sign-corrected coherent cross-spectrum normalized by its paired background
standard deviation. Each individual p-value uses the nearest native FFT bin
to $k_u=1$ and $(1+\text{exceedances})/(N_{\rm clean}+1)$.
The differing masses produce slightly different native frequency grids:
for the stack, on-source spectra and every paired trial are linearly
interpolated onto the GW150914 FFT grid within their shared frequency range.
The stack averages the four event statistics, pairing clean background
windows by their shared offset indices across events; its p-value uses the
same exceedance formula at the GW150914 grid bin nearest $k_u=1$. The Fisher statistic
$-2\sum\log p_i$ combines the four individual native-bin p-values, with
an eight-degree-of-freedom chi-square tail reported separately.

The Fisher tail is approximate: it assumes independent continuous uniform
null p-values, whereas these empirical p-values are discrete and their
independence is not established. The stack likewise assumes the chosen
background windows represent on-source noise despite the data-quality checks
and glitch veto. GW150914 motivated the test, so
including it in the combined statistics is not an independent replication,
and these results do not account for prior choices or other searches.
Residuals from imperfect ringdown fitting and filtering can still leak power
into the gate. The revised 100 cycles/$u$ Nyquist is above the estimated
mapped 350 Hz band edges (about 26.82 cycles/$u$ for the GW150914 Kerr-scale
analysis and 21.38 for GW170104), addressing the previous grid-aliasing limitation. The analysis is
exploratory, not a calibrated detection claim.

## Synthetic null and injection validation

```sh
python3 analysis/injection_test.py
```

The deterministic study uses 50 paired noise realizations per condition
(seed 496), independent Gaussian H1/L1 noise, a 6.9 ms detector delay and
opposite sign. A 250 Hz, 4 ms ringdown is added before the same 35–350 Hz
bandpass, ringdown fit, warp, glitch veto and fixed-bin coherent statistic.
The injected peak ringdown amplitude is 5 times the pre-bandpass noise
standard deviation (optimal white-noise SNR approximately 10.85 per
detector). The echo condition adds Gaussian packets at $F_n\tau_{\rm Kerr}$
with width $2\tau_{\rm Kerr}$, amplitudes $5(0.7)^n$, and carrier 250 Hz.
This tests one phenomenological waveform, not all GR ringdowns or echoes.

![Null and echo injection z-score distributions and mean spectra](analysis/injection_test_results.png)

The current fixed-seed run yielded **0/50 null** and **1/50 echo** trials
with empirical $p\le0.05$. The corresponding exact binomial 95% intervals
are [0, 0.071] and [0.0005, 0.106]. These results do **not** establish
sensitivity to this weak echo train or prove the absence of false positives;
50 trials provide limited statistical precision. The full summary is in
[`results/injection_summary.csv`](results/injection_summary.csv).

## Out-of-sample O3 catalog diagnostic

```sh
python3 analysis/blind_gwtc3_test.py
# Or: python3 analysis/blind_gwtc3_test.py --data-dir /path/to/strain
# Skip online quality flags: add --skip-dq
```

The fixed catalog excludes the initial four events and uses GW190521,
GW190519_153544, GW190706_222641 and GW190828_063405 with the requested
mass/spin inputs (142/0.72, 106/0.79, 99/0.78, 54.9/0.75). These are
fixed approximate inputs, not verified detector-frame remnant estimates;
redshift and catalog uncertainties are not propagated. For example, the
[GWTC-2.1 event page](https://gwosc.org/eventapi/html/GWTC-2.1-confident/GW190519_153544/v2/)
lists a source-frame final mass of approximately 100 solar masses for
GW190519_153544, not the requested 106. Each 128-second
segment begins 112 seconds before the integer part of the catalog GPS time
to preserve the locked off-source windows. `--data-dir` expects files named
`EVENT_H1.hdf5` and `EVENT_L1.hdf5`; catalog GPS lookup still requires
network access.

GWOSC `event_gps` supplies one catalog reference time, **not** individual
detector arrival times. This diagnostic uses that same time for both
detectors and the GW150914 opposite-sign convention without event-specific
sky delays or antenna responses. It is therefore not a calibrated coherent
replication; timing precision, phase response, 250 Hz ringdown fit and mass
frame can affect the outcome. The events and results are publicly known, so
this is an out-of-sample check, **not a genuinely blinded study**. As above,
background representativeness, trials and Fisher's independence assumptions
limit interpretation.

The [19 December 2026 workflow run](https://github.com/synthesis496/FTF-BH/actions/runs/50456019711)
generated the following exploratory output. **The reported p-values are not
calibrated detection significances** given the timing, phase, waveform and
selection limitations above.

![Out-of-sample event spectra and stack](analysis/blind_gwtc3_comparison.png)

| Event | $k_u$ bin | Cross-spectrum z-score | Exceedances | Empirical p |
| --- | ---: | ---: | ---: | ---: |
| GW190521 | 1.051525 | 16.356625 | 0/499 | 0.002000 |
| GW190519_153544 | 1.044932 | -0.078562 | 284/497 | 0.572289 |
| GW190706_222641 | 1.048218 | 0.765120 | 80/499 | 0.162000 |
| GW190828_063405 | 1.052632 | 13.128397 | 0/499 | 0.002000 |
| Four-event stack | 1.051525 | 7.555580 | 0/494 | 0.002020 |

Fisher's approximate combination gives $X^2=29.614972$ and $p=0.000247$.
Full-precision results, background thresholds and GPS references are in
[`results/blind_gwtc3_summary.csv`](results/blind_gwtc3_summary.csv).
