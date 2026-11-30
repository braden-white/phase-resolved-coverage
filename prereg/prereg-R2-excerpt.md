# Pre-registration R2 — five checks before reformatting
*Written 2026-11-05, before any data or simulation contact for the items below. Predictions and kill criteria are sealed here. Kills are final and reported as named negative results.*

## FS — Replication of F1 on the CDC FluSight ensemble (flu hospitalizations)

**Data.** Primary: `cdcepi/Flusight-forecast-data`, `data-forecasts/Flusight-ensemble/*.csv` (quantile forecasts, targets "N wk ahead inc flu hosp", N = 1..4, forecast dates 2022-01-10 to 2023-05), truth `data-truth/truth-Incident Hospitalizations.csv` (final values, not real-time vintages; disclosed). Secondary: `cdcepi/FluSight-forecast-hub`, `model-output/FluSight-ensemble/*.csv` (hubverse format, horizons 0–3 from a Saturday reference date; horizon h ≡ "h wk ahead"), truth `target-data/target-hospital-admissions.csv`, seasons 2023–24, 2024–25, 2025–26 (through whatever is in the clone today). Locations: the 50 states + DC; national separately.

**Definitions.** Miss: truth outside the 95% PI (q 0.025 / 0.975). **Phase at forecast time (causal, primary this time):** g_f = [log T(d) − log T(d − 2 wk)]/2 on the unsmoothed truth, d = last target_end_date ≤ forecast date, T clipped at 1. Four bins by quartiles of g_f **computed on the training period only** and applied unchanged to all test periods. Swing = max − min of the 95% miss rate across the four bins. Train = primary-repo forecast dates before 2022-08-01 (the 2021–22 season); test-1 = primary-repo dates on/after 2022-08-01 (the 2022–23 season); test-2 = the secondary repo (three later seasons), with multipliers learned on **all** primary-repo data.

**FS-A (slow horn, in phase).** On the primary repo pooled, 95% miss rate in strong-growth > strong-decline at ≥ 3 of 4 horizons. KILL otherwise.
**FS-B (horizon = cadence).** swing(h=4) > swing(h=1) on the primary repo. KILL if false.
**FS-C (causal fix, one season out).** Per-bin 95% width multipliers learned on train, applied to test-1. PASS if swing falls ≥ 50% at h=1 and ≥ 25% at h=4, and aggregate coverage at h=1 moves toward 95%. KILL otherwise.
**FS-D (transfer across the format change and three seasons).** Multipliers learned on all primary-repo data applied to test-2, h=1 (and h=3 reported). PASS if swing falls ≥ 25% in at least 2 of the 3 seasons at h=1 with coverage moving toward 95% in those seasons. KILL otherwise. Caveat recorded now: NHSN reporting was voluntary for part of 2024 and changed definitions; a kill confined to 2024–25 will be reported with that note but still counts as a kill of FS-D.
**FS-E (clustering sanity, low power).** National h=1 miss sequence over both repos concatenated: LRV ratio (K=8) > 1 with block-bootstrap 90% interval excluding 1. Expected underpowered (≈ 150 weeks, few misses); a KILL here is recorded as "underpowered" only if the number of misses is < 10, else as a plain kill.


## [Sections withheld from this excerpt]

Sections PD, TT, MB, SG and LIT of the sealed file (lines 16–47) pre-register results that are not reported in this paper and are reserved for a separate manuscript. They are omitted here verbatim-preserving everything else. The complete sealed file has SHA-256
`219fcc1adb3c9e20c79df0458e55884d7bfd39733b4b40a4911717982030824f`
and will be released unchanged with that manuscript, so this excerpt can be verified against it.

## Addendum (2026-11-05, after FS results, before any contact with the vintage data) — FS-V and FS-R

**FS-V (real-time vintages).** The new hub's `target-data/time-series.csv` holds weekly `as_of` snapshots from 2023-09-23. Redo FS-D's phase classification with the growth computed from the latest snapshot with as_of ≤ reference date (the information actually available at forecast time); multipliers unchanged (final 2022–23 data, edges from train). PASS if swing reduction at h=1 stays ≥ 25% in ≥ 2 of 3 seasons with coverage toward nominal in those, and the share of state-weeks whose phase bin changes between vintage and final classification is < 25%. KILL otherwise.

**FS-R (rolling relearn, deployable).** For each forecast date in the new hub, relearn the per-bin multipliers on the trailing 52 weeks of forecasts whose target_end_date ≤ that forecast date (both repos concatenated, h matched), falling back to the fixed 2022–23 multipliers when a bin has < 50 training rows. PASS if, relative to the fixed multipliers, aggregate coverage at h=1 ends closer to 95% in ≥ 2 of 3 seasons while the swing reduction stays ≥ 25% in those seasons. KILL otherwise. (Motivated by the over-widening in 2023–24.)

## Addendum 2 (2026-11-05, before data contact) — CP: reactive trackers vs the phase schedule on the same panels

**Motivation.** Angelopoulos, Candès & Tibshirani (NeurIPS 2023, "Conformal PID control") run quantile tracking (P), an integrator (I) and a forward-looking "scorecaster" (D) on top of the COVID hub ensemble (CA deaths, 4 wk) and report marginal and trailing-window coverage only. The filter law predicts that P and PI remove the mean error and leave the in-phase horn; a feedforward term keyed to phase is what removes the horn. Test on our panels.

**Setup.** Base forecaster: the hub ensemble's 95% interval (center c = midpoint, half-width hw). Normalized score s_t = |y_t − c_t|/hw_t. Online per state, per horizon h, in forecast-date order; feedback for a forecast made at date f arrives only when its target week has ended (target_end_date ≤ current forecast date), so the tracker sees errors with a delay of h weeks. Trackers: **P** q_{t+1} = q_t + η(err_t − 0.05) with err_t = 1{s_t > q_t}, q_0 = 1, η ∈ {0.02, 0.05, 0.1} (report the best); **PI** adds an integral term q_t + K_I · tan-saturated cumulative error as in the paper (K_I = 0.1·range, range = 2); **AR-D** (a simple scorecaster) replaces q_t with the 0.95-quantile forecast from an AR(3) on past scores plus the P correction. **Phase schedule** = the per-phase multiplier from FS/F1 (train/test as before). **Schedule+P** = multiplier applied first, P tracker on top of the scheduled interval. Metrics on the test periods only (COVID: forecast dates ≥ 2022-01-01; flu: 2022–23 season and the new hub), by causal phase: aggregate coverage, swing.

**CP-1.** On COVID cases h=4 and flu h=3 (new hub pooled), the best P tracker reaches aggregate coverage within ±3 pts of 95% but reduces the phase swing by < 50% relative to the published ensemble. KILL if either panel's swing reduction ≥ 50%.
**CP-2.** PI changes the swing by < 10 pts relative to P on both panels (the integrator fixes the mean, not the phase). KILL if |Δswing| ≥ 10 pts on either.
**CP-3.** The phase schedule's swing reduction exceeds P's and PI's on both panels at the long horizon and at h=1. KILL if P or PI beats the schedule on any of the four (panel × horizon) cells.
**CP-4.** Schedule+P achieves swing reduction ≥ schedule alone − 10 pts and aggregate coverage closer to 95% than schedule alone, on both panels at the long horizon. KILL otherwise.
**CP-5 (exploratory, no kill).** Report AR-D.

## Addendum 3 (2026-11-05, before contact) — L (horizon-as-cadence lemma, fitted) and TX (taxi re-run)

**Lemma L (to be written out).** A tracker of rate a that updates on the score observed at time t and whose state q_t is used for the target t+h has deviation transfer H_h(ω) = 1 − H_lp(ω)e^{−iωh}, H_lp = a/(e^{iω} − (1−a)); h = 0 recovers the filter law. |H_h|² = 1 + |H_lp|² − 2|H_lp| cos(ω(h + L)), L = arg(−H_lp)/ω the tracker's lag, so the swing is increasing and concave in h while ω(h+L) < π.
**L-1.** Fit swing(h) = K·|H_h(ω; a)| to the four horizons (h=1..4) for COVID cases, COVID deaths, and flu hospitalizations (whole-period swings of the 95% miss rate across causal phase bins), with ω fixed per target from the data as 2π/(4 × first zero-crossing lag of the pooled state-week growth autocorrelation), K and a free. PASS if the fitted a ∈ (0, 1) and R² ≥ 0.9 for all three targets. KILL otherwise.
**L-2 (concavity).** The increments swing(h+1) − swing(h) are non-increasing in h for COVID cases and deaths (flu already seen: 6.2, 5.2, 3.2; it is not counted). PASS if both; KILL otherwise.

**TX (taxi re-run, hourly, 60 zones, 2023).** Errors e = log1p(y_t) − log1p(y_{t−168}); tracker band w_{t+1} = w_t(1 + η(m_t − 0.1)), η = 0.1, pooled across zones; phase = eight 3-hour blocks (known in advance, so causal by construction). Train = Jan–Jun 2023, test = Jul–Dec 2023. Schedule: per-block multiplier m_b = 90% quantile of |e|/w over the train period, applied multiplicatively to the tracker band in test; the tracker continues to run on the scheduled band's misses ("schedule+tracker"), and a pure schedule (fixed train-period width × m_b) is reported too.
**TX-1.** Tracker alone, test half: coverage 90 ± 2%; 3-hour-block miss ratio max/min ≥ 3. KILL otherwise.
**TX-2.** Schedule+tracker, test half: coverage 90 ± 2% and block ratio ≤ 1.5. KILL otherwise.
**TX-3.** At matched 90% test coverage (one global scalar per method), the schedule+tracker's swing (max − min, pts) ≤ one third of the tracker's. KILL otherwise.
**TX-4.** The hour-of-day schedule changes the day-of-week ratio by less than 0.3× (it fixes the cycle it is keyed to and no other). KILL otherwise.
