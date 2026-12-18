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

![GW150914 strain in Fibonacci time and its warped power spectrum compared with off-source background](analysis/gw150914_fib_warp.png)

Run the independent analysis after installing `requirements.txt`:

```sh
python3 analysis/fibonacci_time_warp.py
# Or use a local GWOSC-format H1 file:
python3 analysis/fibonacci_time_warp.py --hdf5 /path/to/H-H1_LOSC_4_V2-1126259446-32.hdf5
# Run the analysis tests:
python3 -m unittest discover -s analysis
```

The script automatically uses that named HDF5 file in the current directory,
repository root, or `analysis/` if present; otherwise it fetches GWOSC H1
data. It whitens and bandpasses the 32-second segment, gates $0.015$–$0.150$
s after the merger, applies a Tukey taper ($\alpha=0.1$), and upsamples each
gated segment 4x before interpolation onto a uniform $\Delta u=0.02$ grid.
The same processing is applied to 50 non-overlapping pre-merger windows
starting every 0.2 s from $-12$ to $-2.2$ s. Their spectra define the
background mean and pointwise 95th-percentile curve.

The coordinate is an exact piecewise-linear ruler, not a logarithm:
distinct physical arrivals $F_n\tau_0=(1,2,3,5,8,13,\ldots)\tau_0$ map to
integer coordinates $u_{\rm exact}=1,2,3,4,5,6,\ldots$. The physical arrival
sequence itself remains $F_n=(1,1,2,3,5,8,\ldots)$; $F_1=F_2=1$ is retained
as two coincident contributions at the first arrival. Only the interpolation
knots are deduplicated because a monotonic coordinate cannot assign two
different positions to the same physical time. The plot marks arrivals in
the gated interval as $F_{10}=55$, $F_{11}=89$, $F_{12}=144$, $F_{13}=233$,
and $F_{14}=377$.

For the H1 LOSC V2 file and SHA-256 identified above, the gated warp has 239
samples spanning $u_{\rm exact}=8.719955$ to 13.479955 (physical time
0.015–0.149279 s). The nearest Fourier bin to $k_u=1$ is 1.046025
cycles/$u$ (bin spacing 0.209205). Its on-source power is 0.117520,
compared with an off-source mean of 0.0283417 and 95th percentile of
0.0776597 in the same normalization. The fixed-bin empirical p-value is
1/51 = 0.019608, calculated as
$(1+\#\{\text{off-source powers}\geq\text{on-source power}\})/51$.

**Methodological controls and limits:** The 15 ms start gate and Tukey taper
reduce direct merger contamination and edge transients, but cannot undo
leakage introduced by whitening/bandpass filtering or remove merger ringdown;
the merger is not subtracted. The piecewise ruler places every *distinct*
Fibonacci arrival exactly one coordinate unit after the previous one from
the first knot, avoiding the asymptotic error of the logarithmic
approximation. The coincident $F_1=F_2$ physical contributions remain intact.
Fourfold resampling improves interpolation of the band-limited sampled
series before nonlinear warping; it does not add measured information. At
$\Delta u=0.02$, the uniform-grid Nyquist is 25 cycles/$u$; the 350 Hz
passband maps to at most approximately 24.904 cycles/$u$ over this gate
under the piecewise-linear map. This leaves little margin for the real
filter's finite transition band and spectral leakage at slope changes, so
aliasing is reduced but cannot be ruled out. The Tukey taper controls
window-edge leakage. Residual aliasing, finite window resolution, and the
50-window background remain limitations. The fixed-bin
test does not correct for searching other frequencies, windows, parameters,
or tests. This is an exploratory diagnostic, not evidence for echoes or a
calibrated detection significance.
