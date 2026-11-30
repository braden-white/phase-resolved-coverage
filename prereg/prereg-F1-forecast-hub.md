# Pre-registration F1 — Filter Law and scheduled correction on the COVID-19 Forecast Hub ensemble
*Written 2026-11-03 before any data contact. Predictions and kill criteria are sealed here.*

## What is being tested
The forcing half of the theory on a real, high-profile forecasting system: the COVID-19 Forecast Hub ensemble published weekly prediction intervals (50% and 95%) for incident cases and deaths, US national and states, 2020–2023. The ensemble is a forecaster, not a performative calibrator (no claim that its intervals changed behavior is made or needed), so this is a test of Theorem 3 (Filter Law, forcing case), the distribution-free episodic law (Lemma B′), and the feedforward fix, on real intervals from real forecasters. It is NOT a test of Λ, τ, or the probe.

## Data
`reichlab/covid19-forecast-hub`: `data-processed/COVIDhub-4_week_ensemble/*.csv` (quantile forecasts, horizons 1–4 weeks) and `data-truth/truth-Incident Cases.csv`, `truth-Incident Deaths.csv`. Targets: "N wk ahead inc case" and "N wk ahead inc death". Locations: the 50 states + DC (replicates); national reported separately.

## Definitions
- Miss: truth outside the interval. 95% PI from quantiles 0.025/0.975; 50% PI from 0.25/0.75.
- Phase: local growth rate g = log(truth_t / truth_{t-2}) / 2 computed on the 3-week centered smoothed truth at the forecast's target date, binned into 4 bins by quantiles pooled over all state-weeks: strong decline, mild decline, mild growth, strong growth.
- Swing: max − min of miss rate across the four phase bins.
- Train/test split for the fix: forecast dates before 2022-01-01 (train) / on or after (test).

## Predictions
**F1-A (slow horn, in phase).** For every horizon h = 1..4, the 95% PI miss rate in the strong-growth bin exceeds the miss rate in the strong-decline bin, pooled over states. PASS if true at ≥ 3 of 4 horizons for cases AND for deaths. KILL otherwise.

**F1-B (horizon = effective cadence).** The phase swing of the 95% PI miss rate increases with horizon: swing(h=4) > swing(h=1) for both targets. PASS if true for both; KILL if false for either. (Rationale: a longer horizon is a slower effective update relative to the wave, so more of the cycle leaks.)

**F1-C (the fix transfers out of sample).** Learn a per-phase-bin, per-horizon width multiplier on the train period (the factor that would have given 95% coverage in that bin), apply it to the test period's intervals. PASS if the test-period phase swing falls by ≥ 50% relative to the unadjusted ensemble at h = 1 and h = 4 for cases, and the test-period aggregate coverage moves toward 95% (|cov − 0.95| decreases). KILL if swing reduction < 50% at either horizon, or aggregate moves away.

**F1-D (forecasters are not trackers).** The miss sequence (national, h = 1, 95% PI) has long-run-variance ratio > 1 (misses cluster), unlike a bounded tracker whose ratio tends to 0 (anti-bursting identity). PASS if ratio > 1 with block-bootstrap 90% interval excluding 1. This is a sanity check that the identity discriminates the two architectures on real data.

## Confounds acknowledged in advance
Variants and policy changes drive waves; the phase binning is agnostic to cause. Reporting artifacts (holiday dumps) affect cases more than deaths; deaths are the cleaner target. States are pooled as replicates; bootstrap is by state. Prior art: Cramer et al. (PNAS 2022) reported hub coverage below nominal, worse at longer horizons and during rapid change; F1-A/B sharpen that to a phase-resolved, cadence-linked prediction; F1-C is new.

## Decision rule
Kills are final. A killed prediction is reported as a named negative result in the worklog and, if the study is written up, in the paper.
