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
