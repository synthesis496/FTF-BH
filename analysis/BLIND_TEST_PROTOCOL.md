# Track A v3: prospective blind-test protocol

## Status and scope

This is a **locked prospective protocol proposal**, not a claim that a
blind search has been performed or formally registered. Freeze this document,
the implementation commit, dependency versions and event-selection rule in
an immutable, independently timestamped registration before the eligible
events are released. Once the cohort is public, append and independently
timestamp its event manifest, data releases and checksums before any eligible
event is scored. Any subsequent change requires a new version and new,
previously unexamined events; do not relabel an exploratory run as blind.

**Unblinding is blocked.** The current
`analysis/echo_spacing_benchmark.py` v3 calculates its pulse-window features
from separately simulated complex coefficients, not from the detector data
that produce its scalar scores. It is not an observational end-to-end search
and does not implement the time-slide calibration, signal-versus-linear
likelihood test, or familywise correction specified below. The synthetic v3
glitch results cannot establish an observational false-alarm rate. Implement
the requirements below and pass independent blinded injection, noise and
software validation before recording a final event manifest or examining
on-source scores. Failure to satisfy any required condition means **no
unblinding and no detection claim**.

The primary hypothesis is Fibonacci time,
$t_n=F_n\tau_{\rm Kerr}$, with $F_1=F_2=1$ and
$q=\gamma=0.85$. The head-to-head control is uniform linear spacing,
$t_n=n\tau_{\rm Kerr}$; it is not the primary hypothesis. A separate null is
ringdown plus detector noise, with no echo train. Use ten terms, identical
amplitude, phase, arrival and processing assumptions across the two trains,
and the exact piecewise-linear ruler $u_{\rm exact}(t)$ through the distinct
Fibonacci knots. The first Fibonacci window combines the two coincident
amplitudes $\gamma+\gamma^2$; do not remove either pulse.

## Frozen v3 settings and gates

Use the constants in `BLIND_CONFIG_V3` at commit `81965ed` and record their
serialized values with the run. In particular:

| Quantity | Locked value |
| --- | --- |
| Echo width | $0.15\tau_{\rm Kerr}$ |
| Terms and damping | 10; $q=\gamma=0.85$ |
| Maximum H1-L1 coincidence lag | 0.010 s |
| Scalar coherence | phase difference $\le 0.5$ rad, smaller/larger detector amplitude $\ge 0.5$, coherent energy fraction $\ge 0.8$ |
| Pulse-window fitted phase | H1-L1 absolute phase difference $\le 0.8$ rad |
| Pulse-window fitted amplitude ratio | smaller/larger $\ge 0.25$; reciprocal $\le 4$ |
| Reduced complex $\chi^2$ | $\le 1.6283115139357518$ for ten coefficient windows: 99th percentile of Gamma(shape 18, scale 1) divided by 18 |

Use the selected spacing template for the same scalar and pulse-window
coherence checks. The chi-square is the sum of squared complex residuals in
both detectors after fitting one complex amplitude per detector, divided by
$2(10-1)=18$. The threshold is derived from the ideal independent
complex-Gaussian null; it was not fitted to held-out events. The 1% tail is
not the overall search false-alarm probability. The phase and amplitude
cutoffs are the fixed synthetic v3 settings, not validated observational
cutoffs. Apply the same frozen settings to on-source, slides and injections.

Before any scoring, require complete, finite strain and both detectors'
GWOSC `DATA` and `NO_CBC_HW_INJ` flags over the ringdown-fit interval,
all filter padding and the complete delay-scanned gate. Estimate the
per-detector RMS and absolute-peak glitch thresholds from the first 100
quality-passing, non-overlapping off-source windows, excluding all on-source
data: threshold is the calibration mean plus five sample standard deviations
of each measure. Apply both thresholds in both detectors to the complete
candidate window and all tested delay positions before scoring. A failed
on-source gate is a vetoed, unscored event; missing data, fewer than 100
calibration windows, zero or nonfinite calibration variance, or a failed
ringdown fit is an explicit invalid event, never a zero score or an imputed
pass. Record these outcomes and do not replace events after inspecting them.
Off-source and slide windows use the same gate and thresholds.

## Independent event cohort and background

The cohort is the first 10 confirmed compact-binary-coalescence events whose
GWOSC catalog entries and both H1 and L1 strain data become public after the
independently timestamped registration. Order by public release timestamp,
breaking ties by increasing geocentric merger GPS time and then event name.
This rule uses catalog availability only, not the contents or quality of the
strain; wait for ten eligible releases rather than filling the cohort with
older events. Fix $N=10$ in the multiple-testing calculation even if any
event later proves vetoed or invalid.

Select events solely from public catalog metadata before examining strain or
scores. Exclude every event used in prior analyses, including
GW150914, GW151226, GW170104, GW170814, GW190521, GW190519_153544,
GW190706_222641 and GW190828_063405. Audit the full repository history and
previous run manifests for additional previously examined events; exclude
them too. The timestamped manifest must name each event, source release,
detector-frame mass and spin estimate, GPS times, data checksums, and
pre-specified eligibility and missing-data rules. Do not select or replace
events by their echo scores, glitch behavior, or model preference.

Use at least 4,096 s of quality-assessed H1/L1 data per event and at least
10,000 valid nonzero H1-L1 time-slide pairs per event, with absolute offsets
greater than 10 ms and no overlap between the paired detector windows. Fix the
offset list, padding, window selection and veto policy in the registration.
Exclude the on-source region, hardware injections and all identified
astrophysical events from the background. At least 1,000 distinct
non-overlapping source windows per detector must contribute; slide pairs
that reuse data are **not independent trials** and must not be presented as
such. Refit/subtract ringdown, apply data-quality and glitch gates, warp,
scan, and compute statistics identically for the on-source and background.
Use independent time blocks to check background stability and uncertainty
under window reuse. If the required clean baseline, coverage, or validation
is unavailable, report the event as inconclusive rather than lowering the
requirements after seeing its score.

For upper-tail statistics, report the plus-one empirical tail
$(1+N_{\ge})/(1+N_{\rm slide})$, the slide count, the number of unique
windows and the time baseline. Slides alone break cross-detector coincidence;
they do not automatically reproduce on-source ringdown-subtraction errors
or correlated environmental glitches. Validate those separately with
pre-unblinding end-to-end injections, including the fixed v3 mismatch and
glitch families and independent, realistic detector data. Demonstrate
background exchangeability and account for reuse and nonstationarity before
using an empirical tail as a calibrated probability. No claim follows from
zero exceedances alone.

## Comparison, trials correction and decisions

For each fixed event, evaluate Fibonacci and linear templates on the same
data and gates, at network SNR grid $0,2,4,6,8$, and retain
$\Delta=\log L_F-\log L_{\rm linear}$ as well as each model's likelihood
against the no-echo null. Use the same noise weighting, ringdown handling,
data-quality selection and frozen nuisance grid for each model. Maximize over
the SNR grid and the fixed delay scan of $-10$ to $+10$ ms in 1 ms steps;
apply the *same entire scan* to all calibration trials. The registered
implementation must specify the likelihood normalization and detector
projection so that the resulting statistic is reproducible and is measured
on the same strain for both hypotheses.

Let $N$ be the number of events fixed in the manifest, including events later
vetoed or invalid. Control the familywise error at 0.01 with a conservative
Bonferroni threshold $0.01/(2N)$ for each of the two required one-sided
comparisons, retaining the factor of two for the Fibonacci/linear alternatives.
Include the SNR, template and delay maxima in every null and control trial,
not as unaccounted post-selection. Event-level empirical tails must have
enough valid background and independent-block validation to resolve that
threshold; if $1/(N_{\rm slide}+1)>0.01/(2N)$, the result is inconclusive.

1. **Fibonacci support:** an eligible event must pass all gates and v3 vetoes,
   have $\Delta>0$, exceed the Fibonacci-versus-null threshold calibrated by
   the full time-slide search, and have a Fibonacci-versus-linear upper-tail
   probability for $\Delta$ at or below $0.01/(2N)$. Calibrate the latter
   using independent end-to-end linear injections over the locked SNR and
   nuisance grid; use the largest tail probability over that grid. Both
   tests must pass. Report event counts and all model scores, not just
   selected winners.
2. **Head-to-head falsification in the tested family:** an eligible event
   must pass the same gates, have $\Delta<0$, exceed the corresponding
   linear-versus-null threshold, and yield a linear-versus-Fibonacci tail
   probability at or below $0.01/(2N)$ using independent Fibonacci injections
   and the same conservative grid rule. This rejects the specified
   ten-term, fixed-width and fixed-$\gamma$ Fibonacci signal family under
   the stated calibration assumptions, not every Fibonacci-time model.
3. **Null or inconclusive:** otherwise report the calibrated null-compatible
   result or inconclusive status. Absence of significant support alone does
   not falsify Fibonacci timing. Quantitative exclusion of an amplitude
   requires a separately preregistered sensitivity and coverage calculation;
   do not infer exclusion from nondetection.

Publish all event eligibility and veto counts, calibrated p-values and
uncertainties, both template likelihoods, the corrected decision thresholds,
the spin-zero control, injection recovery and known limitations. The checked-in
v3 synthetic calibration at SNR 4 shows that the veto suppresses
near-coincident glitch leakage from 122/1,000 to 0/1,000 but also rejects
all 1,000 Fibonacci injections combined with those simulated glitches.
Clean Fibonacci power falls from 0.792 to 0.673 at spin 0.67 and to 0.672
at spin zero. A zero count is not proof of zero leakage, and this severe
sensitivity loss must remain visible in any observational-readiness decision.
