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

The previously checked-in plot and numerical table below are from the
earlier power-only analysis; the current workflow regenerates them with the
ringdown subtraction and coherent statistic described here. The plotted
legacy result uses the 4,096 Hz, 4,096-second LOSC V2 text files
[`H1`](https://github.com/rangib/gwosc/blob/main/H-H1_LOSC_4_V2-1126257414-4096.txt.gz)
and [`L1`](https://github.com/rangib/gwosc/blob/main/L-L1_LOSC_4_V2-1126257414-4096.txt.gz).
Their compressed-file SHA-256 hashes are respectively
`cc3804a20a3824f08143be9bbbf06f73428d9abe88332e7352296873152f0cc8` and
`73b1797f63a4dda485b23a04c82c8acd614c78bfccfd8ba02cb7292b9871ae5c`.
The 32-second overlapping samples agree with the corresponding LOSC V2 HDF5
files to within $1.6\times10^{-29}$ strain. The legacy gated warp had 239 samples spanning
$u_{\rm exact}=8.719955$ to 13.479955 (physical time 0.015–0.149279 s).

| Statistic | On-source | Background mean | 95th percentile | 99th percentile | Empirical p |
| --- | ---: | ---: | ---: | ---: | ---: |
| H1 PSD | 0.129583 | 0.0275068 | 0.0757372 | 0.124599 | 5/501 = 0.009980 |
| L1 PSD | 0.0964431 | 0.0175043 | 0.0548183 | 0.0788163 | 2/501 = 0.003992 |
| H1+L1 coincidence | 5.09467 | 0.793786 | 1.89027 | 2.65514 | 2/501 = 0.003992 |

Each detector's power is a mean-subtracted, Hann-windowed one-sided PSD.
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
Nyquist is 100 cycles/$u$, above the approximately 26.82 cycles/$u mapped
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

The checked-in Kerr run below predates the processing updates and is retained
as a historical baseline; the workflow regenerates it with the coherent
statistic and revised grid. The latest historical Kerr run was generated by
GitHub Actions and is also recorded in
[`results/multi_event_summary.csv`](results/multi_event_summary.csv). The
table reports the fixed-bin statistic and its 500-window background;
empirical p-values use $(1+\text{exceedances})/501$. New runs report the
post-veto background count and use it in the empirical p-value denominator.

| Event | Remnant mass ($M_\odot$) | Spin $\chi$ | $\tau_{\rm Kerr}$ (s) | $k_u$ bin | On-source | Background mean | 95th pct. | 99th pct. | Exceedances | Empirical p |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| GW150914 | 62.0 | 0.67 | 0.000532083 | 1.041667 | 3.395881 | 0.790628 | 1.893441 | 2.531489 | 2/500 | 0.005988 |
| GW151226 | 20.8 | 0.74 | 0.000171359 | 1.050420 | 1.422323 | 0.802216 | 1.971632 | 2.779370 | 73/500 | 0.147705 |
| GW170104 | 48.7 | 0.64 | 0.000424183 | 1.046025 | 0.948610 | 0.797528 | 2.041410 | 2.924397 | 143/500 | 0.287425 |
| GW170814 | 53.2 | 0.70 | 0.000449167 | 1.050420 | 0.095818 | 0.713273 | 1.822843 | 2.608345 | 471/500 | 0.942116 |
| Four-event stack | — | — | — | 1.041667 | 1.457428 | 0.775979 | 1.284696 | 1.756131 | 12/500 | 0.025948 |

Fisher's combined result for the four individual event p-values is
$X^2=16.673909$ (8 degrees of freedom), $p=0.033690$. It is an approximate
combination: the empirical p-values are discrete, and their independence is
not established.

For comparison, the earlier **Schwarzschild-baseline** run
($\tau_0=GM/c^3$, $\chi$ ignored) gave:

| Event | $\tau_0$ (s) | H1+L1 on-source | Empirical p |
| --- | ---: | ---: | ---: |
| GW150914 | 0.000305380 | 5.0947 | 0.003992 |
| GW151226 | 0.000102450 | 1.2105 | 0.219561 |
| GW170104 | 0.000239871 | 1.1557 | 0.209581 |
| GW170814 | 0.000262036 | 0.0267 | 0.994012 |
| Stack | | 1.8620 | 0.009980 (Fisher $\chi^2=17.22$, p = 0.0279) |

Both analyses include GW150914, the event that motivated the test, so the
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
