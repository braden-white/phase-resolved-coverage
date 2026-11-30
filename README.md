# Phase-Resolved Coverage of Calibrated Forecasters

**Braden White · Independent research, 2026 · Manuscript in preparation**

Online calibration guarantees that a forecaster's prediction intervals achieve their nominal coverage in the long run for any sequence of outcomes (Dawid, 1982; Foster & Vohra, 1998; Gibbs & Candès, 2021). However, this guarantee is about the average. This project is about what it leaves open: *when* the misses occur. I show that they are not scattered at random but concentrated in phase with whatever cycles the forecaster cannot follow, that the size and timing of that concentration follow from a single parameter, and that the pattern is present, large, and correctable on six years of public epidemic forecasts.

As a note, I am still writing a corresponding paper and working on some separate results that extend this work. This repo was originally for myself, then I tried connecting it with my paper, then later took my paper out of the picture, so it is a bit messy and there may be some missing files/dropped references that I missed when cleaning it up. I apologize for any confusion this may cause!

## 1. The result

A calibrator that adjusts its threshold after each outcome is, after linearization, a first-order tracker with update rate *a*. Driven by an environment whose error scale cycles at frequency ω, the gap between scale and threshold follows the transfer function

> H(ω) = iω / (a + iω),  |H| = ω / √(a² + ω²),

a high-pass filter with corner frequency *a*. Cycles slower than the update rate are absorbed; faster cycles pass into the miss rate in phase, with amplitude approaching the full cycle. Because the long-run average is pinned by construction, this structure is invisible to any aggregate coverage statistic. A corollary: a forecaster whose state at time *t* serves a target *h* steps ahead has transfer 1 − H_lp(ω)e^(−iωh), increasing and concave in *h*, so a longer horizon behaves as a slower calibrator. The derivation, with the exact discrete form and the stochastic remainder, is in [`derivation/filter-law.md`](derivation/filter-law.md); an interactive version is in [`derivation/filter_law.ipynb`](derivation/filter_law.ipynb).

## 2. Evidence

I tested the law on the COVID-19 Forecast Hub ensemble (Cramer et al., 2022) and the CDC FluSight ensemble (Mathis et al., 2024), 56 and 51 jurisdictions, 2020–2026, with phase defined as the growth rate of the target series observable at forecast time.

- **In-phase miscoverage.** Published 95% intervals missed 5–8% of the time in strong decline and 20–38% in strong growth, monotonically across phase bins at every horizon. Aggregate coverage was near nominal throughout.
- **Horizon as cadence.** The phase swing rose from 17 to 32 points between one- and four-week horizons for influenza, concave in *h*; fitting the transfer gives effective update rates of 0.35–0.44 per week, i.e., ensembles that behave like trackers with two-to-three-week time constants (R² = 0.99 for influenza, 0.89 for cases).
- **A feedforward correction.** A per-phase width multiplier learned on one season, using only forecast-time information, reduced the swing by 60–96% in three subsequent seasons, across a change in the hub's data format, and was unaffected by data revisions that reassigned 27% of state-weeks between phase bins.
- **Reactive correction does not substitute.** At matched coverage, the proportional and integral conformal trackers of Angelopoulos, Candès & Tibshirani (2023), re-implemented with the operational feedback delay, left the swing essentially where the published ensemble had it (13.9 vs 13.4 points at three weeks; the phase schedule: 5.6). Integral action corrects the level and leaves the phase, as the filter law predicts.
- **A non-epidemic system.** Hourly NYC taxi demand, out of sample: a reactive tracker's miss rate varied 4.1× across the day; with an hour-of-day schedule, 1.4×, at identical aggregate coverage.

![Miss rate by phase and horizon](figures/f2_horns.png)
*Figure 1. Published 95% intervals, miss rate by growth phase at forecast time. Cases and influenza hospitalizations show the in-phase horn at every horizon. Deaths do not: the growth of deaths observable at forecast time is a weak proxy for the phase at the target, a limitation discussed in RESULTS.md.*

![The filter law in a café](figures/cafe_filter_law.png)
*Figure 2. The same law in a simpler setting. A manager who sets tomorrow's batch from today's sales absorbs the annual season and leaks the weekly cycle; a weekday schedule removes it at the same yearly mean (`derivation/cafe_example.py`).*

## 3. Method

Every quantitative prediction was pre-registered with an explicit kill criterion before contact with the data it concerns; the sealed files, with their dates and SHA-256 hashes, are in [`prereg/`](prereg/). Of twenty-one predictions, **nine failed and are reported as failures**, including one target (COVID-19 deaths) on which the law is not resolvable from forecast-time information and two thresholds missed by less than a point. The complete scorecard is in [`RESULTS.md`](RESULTS.md). A single command, [`analysis/repro/run_all.py`](analysis/repro/run_all.py), re-executes every analysis against the public data and checks each verdict against the sealed record; the most recent full run reproduced 21 of 21.

## 4. Scope

The environments studied here cycle exogenously. Nothing in this repository concerns forecasters whose outcomes react to the forecast itself; that setting, the measurement of its feedback, and the controller built on it are the subject of a separate manuscript, whose pre-registration is sealed but withheld (hash in `prereg/HASHES.txt`).

## 5. Relation to prior work

The average-coverage guarantee is due to Dawid (1982) and Foster & Vohra (1998), in its modern conformal form to Gibbs & Candès (2021, 2024), with extensions by Zaffran et al. (2022) and Bhatnagar et al. (2023). Angelopoulos, Candès & Tibshirani (2023) brought proportional, integral and forward-looking control terms to online conformal prediction and evaluated them on the same COVID-19 hub; they report marginal and trailing-window coverage. Cramer et al. (2022) and Lopez et al. (2024) documented that hub coverage degrades during periods of rapid change, Lopez et al. by an R_t-based phase classification for one target. What this project adds to that record is the mechanism and its single parameter, the horizon law and its fit, a second pathogen and three further seasons, a phase variable that uses only forecast-time information, the correction tested out of sample, and the demonstration that reactive trackers do not remove the structure.

## 6. Reproduce

```
pip install -r requirements.txt
# clone the four public data repositories as described in data/README.md, then:
export PRC_DATA=/path/to/clones
cd analysis/repro && python3 run_all.py      # exits non-zero on any disagreement with the sealed record
python3 ../test_trackers.py                   # synthetic tests of the tracker and delay bookkeeping
```

## 7. Status, citation, license

Independent verification of the statistical pipeline is in progress; see [`STATUS.md`](STATUS.md). Until a DOI is minted, cite this repository [`CITATION.cff`](CITATION.cff). Code is released under the MIT License; text, figures and the pre-registration files under CC BY 4.0.

**References.** Angelopoulos, A. N., Candès, E. J., & Tibshirani, R. J. (2023). Conformal PID control for time series prediction. *NeurIPS*. · Bhatnagar, A., Wang, H., Xiong, C., & Bai, Y. (2023). Improved online conformal prediction via strongly adaptive online learning. *ICML*. · Cramer, E. Y., et al. (2022). Evaluation of individual and ensemble probabilistic forecasts of COVID-19 mortality in the United States. *PNAS*, 119(15). · Dawid, A. P. (1982). The well-calibrated Bayesian. *JASA*, 77(379). · Foster, D. P., & Vohra, R. V. (1998). Asymptotic calibration. *Biometrika*, 85(2). · Gibbs, I., & Candès, E. (2021). Adaptive conformal inference under distribution shift. *NeurIPS*. · Gibbs, I., & Candès, E. (2024). Conformal inference for online prediction with arbitrary distribution shifts. *JMLR*, 25. · Lopez, V. K., et al. (2024). Challenges of COVID-19 case forecasting in the US, 2020–2021. *PLoS Computational Biology*, 20(5). · Mathis, S. M., et al. (2024). Evaluation of FluSight influenza forecasting in the 2021–22 and 2022–23 seasons. *Nature Communications*, 15. · Zaffran, M., et al. (2022). Adaptive conformal predictions for time series. *ICML*.