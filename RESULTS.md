# Results

The pre-registered scorecard and the headline numbers for the README. All of the predictions below were sealed with their kill criterion before contact with the data it concerns (`prereg/`); outcomes are as reproduced by `analysis/repro/run_all.py` on 2026-11-05 (21 of 21 sealed outcomes reproduced; logs in `analysis/repro/logs/`). Kills are kept as written; where post-hoc analysis is reported it is labelled.

## Scorecard

| Set | Prediction | Criterion (abridged) | Outcome | Note |
|---|---|---|---|---|
| F1-A | In-phase horn, COVID-19 | growth-bin miss rate > decline-bin at ≥3 of 4 horizons, cases and deaths | **pass** | |
| F1-B | Horizon, COVID-19 | swing(h=4) > swing(h=1), both targets | **pass** | |
| F1-C | Correction, COVID-19 | swing −50% at h=1 and h=4 out of sample | **pass** | sealed with the phase at the target date (not available at forecast time); retired in favour of the forecast-time definition used everywhere else |
| F1-D | Anti-clustering | national h=1 miss sequence, long-run-variance ratio > 1, bootstrap excludes 1 | **kill** | 6 misses; underpowered |
| FS-A | In-phase horn, influenza | as F1-A | **pass** | 4/4 horizons |
| FS-B | Horizon, influenza | as F1-B | **pass** | 17.3 → 23.5 → 28.7 → 31.9 pts |
| FS-C | Correction, one season out | −50% at h=1, −25% at h=4, coverage toward nominal | **kill** | −49% at h=1; missed the bar by one point |
| FS-D | Correction, three later seasons, new data format | −25% in ≥2 of 3 seasons at h=1, coverage toward nominal | **pass** | −81 / −60 / −82% |
| FS-E | Anti-clustering, influenza | as F1-D | **kill** | ratio 2.59, 90% interval [0.72, 3.53] |
| FS-V | Real-time data vintages | performance holds and <25% of phase bins revised | **kill** | 26.9% of bins revised; performance unchanged (86 / 59 / 91%) |
| FS-R | Rolling relearn | coverage closer to nominal in ≥2 of 3 seasons at h=1 | **pass** | worse at h=3 in two seasons |
| CP-1 | P tracker leaves the horn | swing reduction <50% at the long horizon, both panels | **kill** | 75% on COVID cases, at 98% coverage; a coverage-mismatch artefact, see below |
| CP-2 | Integral term | changes the swing by <10 pts relative to P | **pass** | <1 pt |
| CP-3 | Schedule beats P and PI | all four panel × horizon cells | **pass** | |
| CP-4 | Schedule + P | coverage closer to nominal than schedule alone | **kill** | both 99.5% on COVID cases h=4 |
| TX-1 | Taxi, tracker alone | coverage 90 ± 2%, block miss ratio ≥3× | **pass** | 89.8%, 4.1× |
| TX-2 | Taxi, schedule + tracker | coverage 90 ± 2%, ratio ≤1.5× | **pass** | 89.9%, 1.4× |
| TX-3 | Taxi, matched coverage | schedule swing ≤ 1/3 of tracker's | **pass** | 14.9 → 3.4 pts |
| TX-4 | Taxi, weekday untouched | day-of-week ratio changes <0.3× | **pass** | 1.46× both |
| L-1 | Horizon transfer fit | a ∈ (0,1), R² ≥ 0.9, three targets | **kill** | cases R² = 0.891; deaths 0.57 |
| L-2 | Concavity in horizon | increments non-increasing, cases and deaths | **kill** | deaths |

**13 passed, 8 failed.** Two of the kills are substantive on their own terms: the anti-clustering identity is not testable at this sample size (F1-D, FS-E), and on COVID-19 deaths the law is not resolvable from forecast-time information (L-1, L-2), because the growth of deaths observable at issue is too weak a proxy for the phase at the target. Two are thresholds missed by a hair (FS-C by one point; L-1 on cases by 0.009). Two are comparisons I registered at unequal coverage (CP-1, CP-4); the matched-coverage comparison below is post hoc and is the registered form for any new panel. One is a wrong guess about the size of data revisions (FS-V), with the substantive clause passing.

## Headline numbers

| Quantity | Value | Script |
|---|---|---|
| Influenza, 95% misses, strong decline vs strong growth, 1 wk | 5.5% vs 22.8% | `fs_flu.py` |
| Influenza, same, 4 wk | 6.0% vs 37.9% | `fs_flu.py` |
| COVID-19 cases, same, 1 wk / 4 wk (forecast-time phase) | 7.5% vs 19.9% / 11.2% vs 31.9% | `l_fit.py` |
| Influenza swing by horizon, h = 1…4 | 17.3, 23.5, 28.7, 31.9 pts | `fs_flu.py` |
| Correction learned on 2022–23, applied to 2023–24 / 2024–25 / 2025–26, 1 wk | −81% / −60% / −82% | `fs_flu.py` |
| Same, 3 wk | −88% / −85% / −96% | `fs_flu.py` |
| Phase bins changed by real-time revisions; performance change | 26.9%; none | `fs_vint.py` |
| Matched-coverage swing, COVID cases 4 wk: published / P / PI / scorecaster / schedule | 8.5 / 8.2 / 8.4 / 3.6 / 1.3 pts | `cp_post.py` |
| Matched-coverage swing, influenza 3 wk: same | 13.4 / 13.9 / 13.8 / 13.4 / 5.6 pts | `cp_post.py` |
| Taxi, out of sample: tracker vs schedule + tracker | 4.1× (15.1 pts) vs 1.4× (3.5 pts) | `tx_taxi.py` |
| Fitted effective update rate, influenza / COVID cases | 0.44 / wk (R² 0.99) / 0.35 / wk (R² 0.89) | `l_fit.py` |
| Error-scale cycle amplitude ε, cases / influenza / deaths | 0.30–0.46 / 0.33–0.66 / ≈0.1 | `eps_leak.py` |

## The deaths panel

Under the forecast-time phase, COVID-19 deaths show no horizon structure and a swing of 3–4 points at every horizon (11.1 / 7.6 / 9.1 / 11.5% across bins at h=1). Under the look-ahead phase (growth at the target date), the same panel showed 8% vs 20%. The structure exists at the target and is not recoverable from the growth of deaths observable at issue, because deaths lag the cases that drive them. Deaths are reported as the case where the forecast-time proxy fails, not as a confirmation.

## Robustness

Restricting the COVID-19 panel to the 50 states and DC (to match the influenza panel) changes no phase-bin miss rate by more than 1.0 point and no swing by more than 0.6 (`j51.py`). All numbers above are from the public hub data and the taxi array in `data/`; nothing is simulated.
