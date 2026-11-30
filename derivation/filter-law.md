# The filter law derivation

A calibrator that keeps its long-run coverage on target by changing itself after each result is right on average and wrong in phase with any cycle it cannot follow. The size and timing of the in-phase error follow from the calibrator's update rate through a first-order high-pass filter. The companion notebook (`filter_law.ipynb`) and script (`cafe_example.py`) let you move the update rate and watch the leak change.

The pinned-average result in §1 is not new: it is the online-calibration guarantee of Foster & Vohra (1998) and, in its modern conformal form, Gibbs & Candès (2021). What follows from §2 on is what that guarantee leaves open.

---

## 0. Setting

A forecaster publishes an interval and a calibrator keeps a threshold *q* (a width, or a quantile level) and after each outcome moves it (up after a miss or down after a hit). Write the outcome's *score* as *s* (the error in units of the width), so a miss is *s > q*, and write the miss indicator as *e ∈ {0,1}* with target rate *α*. The simplest calibrator is:

    q(t+1) = q(t) + η · (e(t) − α)                                   (0.1)

Adaptive conformal inference (ACI), quantile tracking, and "re-fit the model every *m* steps" will all have this same shape after linearization; the only thing that differs between them is the effective rate *a* defined in §2.

## 1. The average is pinned and isn't informative

Sum (0.1) over *t < T*:

    q(T) − q(0) = η · Σ_{t<T} (e(t) − α)                              (1.1)

The threshold is bounded (it is clipped to a range, or it would be useless), so the left side is bounded, so

    (1/T) · Σ_{t<T} e(t) → α.                                         (1.2)

No assumption needs to be made about the sequence of outcomes. It can be adversarial, cyclic, or even shaped by the calibrator's own past behavior; (1.2) holds and is a guarantee. It is also why the aggregate miss rate is the one statistic that can never reveal when the misses happen since it is pinned by construction.

## 2. Linearize about the operating point

Let the score *scale* cycle with the environment:

    s̄(t) = s̄ · (1 + ε cos ωt),     ε small, ω = 2π / period.          (2.1)

Near the operating threshold *q̄* (the one at which the long-run miss rate is exactly *α*), the miss probability responds to the gap between scale and threshold with slope *f·q̄*, where *f* is the score density at the threshold. Linearizing (0.1) gives a first-order tracker on the relative deviations δq, δs:

    δq(t+1) = (1 − a) · δq(t) + a · δs(t),       a = η f q̄ / s̄.          (2.2)

*a* is the **update rate** (fraction of the gap closed per step). For a re-fit every *m* steps, *a ≈ 1/m*.

## 3. The transfer function

Drive (2.2) with a sinusoid, δs(t) = ε·Re[e^{iωt}], and look for the steady response δq(t) = ε·Re[H·e^{iωt}]:

    H e^{iω} = (1 − a) H + a    ⟹    H_lp(ω) = a / (e^{iω} − (1 − a)).     (3.1)

This is how much of the cycle the threshold manages to follow (a low-pass). What the misses see is the *gap* (scale minus threshold) whose transfer is:

    H_p(ω) = 1 − H_lp(ω) = (e^{iω} − 1) / (e^{iω} − (1 − a)).            (3.2)

For ω small compared to 1 (cycles longer than a few steps), e^{iω} ≈ 1 + iω and

    H_p(ω) ≈ iω / (a + iω),      |H_p| = ω / √(a² + ω²),      arg H_p = arctan(a/ω).   (3.3)

> **This is the filter law.** The calibrator is a first-order high-pass filter on its environment with corner frequency *a*.

## 4. Gap to miss rate

To first order in ε the phase-resolved miss rate is

    p(φ) − α = f q̄ ε · Re[ H_p(ω) e^{iφ} ],                             (4.1)

where φ is the phase of the cycle. Two limits:

- **World slower than the calibrator (ω ≪ a):** |H_p| ≈ ω/a → 0, and the phase of H_p → 90°. The cycle is absorbed; what little leaks is in quadrature (not lined up with the cycle).
- **World faster than the calibrator (ω ≫ a):** |H_p| → 1 and the phase → 0. The whole cycle leaks into the miss rate and in phase with it. The peak-to-peak swing between the two halves of the cycle is (4/π)·f q̄·ε; for Gaussian-type scores at a 90% target, f q̄ ≈ 0.34 and the swing is ≈ 0.43 ε.

So, the threshold always reflects the recent past. For a slow cycle the recent past is the present. For a fast cycle it is the wrong phase, and a correction that is right in size and wrong in timing is indistinguishable from no correction.

## 5. Horizon as cadence

If the threshold set at *t* is used for a target *h* steps later, the gap at the target is δs(t+h) − δq(t), with transfer

    H_h(ω) = 1 − H_lp(ω) · e^{−iωh},                                   (5.1)
    |H_h|² = 1 + |H_lp|² − 2 |H_lp| cos( ω (h + L) ),   L = arctan(ω/a) / ω.   (5.2)

*L* is the tracker's own lag. |H_h| is increasing and concave in *h* on ω(h+L) < π. So a longer horizon is a slower calibrator, and the in-phase swing grows and flattens with horizon. On the COVID-19 and FluSight Forecast Hub ensembles this fits with effective rates *a* ≈ 0.35–0.44 per week (see Fig. 2).

## 6. Two currencies (i.e., why you can't "just update faster")

With Bernoulli feedback of variance *v = α(1−α)*, the same recursion driven by noise has stationary variance proportional to *a/(2−a)*. Faster tracking -> threshold that jitters for every result. Combined with |H_p| falling in *a*, the trade is: raising *a* buys down the in-phase error and pays in jitter. There isn't a setting that minimizes both. A cycle that you already know about should therefore be *scheduled* from previous cycles, not reacted to; so this is the correction being tested.

## 7. What is proved, what is shown, what is not claimed

- Proved: (1.2), (3.2)–(4.1) to first order in ε, (5.2), and the exact-remainder and stochastic versions in the paper's Appendix A.
- Shown on data: the in-phase horn, its growth with horizon, the fitted rates, and the scheduled correction out of sample (paper §5).
- Not claimed here: anything about systems whose outcomes *react* to the forecast. The environments in the paper cycle on their own. The reacting case is a separate manuscript.

## References

- Foster, D. P. & Vohra, R. V. (1998). Asymptotic calibration. *Biometrika* 85(2).
- Gibbs, I. & Candès, E. (2021). Adaptive conformal inference under distribution shift. *NeurIPS*.
- Angelopoulos, A. N., Candès, E. J. & Tibshirani, R. J. (2023). Conformal PID control for time series prediction. *NeurIPS*.
