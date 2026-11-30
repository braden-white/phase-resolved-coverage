"""Synthetic tests for trackers.run_trackers: (1) delay bookkeeping against a hand-computed sequence; (2) pinned coverage on a stationary panel;
(3) the horizon lemma's lag: a tracker serving h-ahead targets lags a slow cycle by about L + h. Run: python3 test_trackers.py"""
import os as _os; HERE = _os.path.dirname(_os.path.abspath(__file__)); DATA = _os.environ.get('PRC_DATA', _os.path.join(HERE, '..', 'data-external'))
import sys, numpy as np, pandas as pd; sys.path.insert(0, HERE); from trackers import run_trackers

def panel(scores, h, start="2022-01-01", loc="X"):
    """one location; forecast k issued week k for target week k+h; ensemble interval = center 0, half-width 1, so score = |truth|."""
    fd = pd.date_range(start, periods=len(scores), freq="7D")
    return pd.DataFrame({"location": loc, "forecast_date": fd, "target_end_date": fd + pd.Timedelta(weeks=h), "h": h,
                         "q025": -1.0, "q975": 1.0, "truth": np.asarray(scores, float), "phase": 0, "train": False})

# (1) delay bookkeeping: h = 2, eta = 0.1. Feedback for forecast k arrives when a forecast with forecast_date >= target(k) = k+2 is processed.
s = [2.0, 0.5, 2.0, 0.5, 0.5, 2.0, 0.5, 0.5]            # miss iff s > q
d = run_trackers(panel(s, 2), 2, 0.1, mode="P").sort_values("forecast_date")
q = 1.0; pending = []; expect = []
for k in range(len(s)):
    while pending and pending[0][0] <= k: _, sc, qq = pending.pop(0); q += 0.1*(float(sc > qq) - 0.05)
    expect.append(max(q, 0.0)); pending.append((k + 2, s[k], max(q, 0.0)))
assert np.allclose(d.q_tr.values, expect), (d.q_tr.values, expect)
# the first two forecasts must use q = 1 (no feedback can have arrived), the third sees exactly one update (forecast 0's miss)
assert d.q_tr.values[0] == 1.0 and d.q_tr.values[1] == 1.0 and np.isclose(d.q_tr.values[2], 1.0 + 0.1*(1 - 0.05))
print("test 1 (delay bookkeeping): ok", np.round(d.q_tr.values, 3))

# (2) pinned coverage: stationary |N(0,1)| scores, long panel; coverage within 1 pt of 95% for eta = 0.05
rng = np.random.default_rng(0); n = 20000; d = run_trackers(panel(np.abs(rng.standard_normal(n)), 1), 1, 0.05, mode="P")
cov = 1 - d.miss_tr.mean(); assert abs(cov - 0.95) < 0.01, cov; print(f"test 2 (pinned coverage): ok, coverage {cov:.3f}")

# (3a) delay of response: scale steps from 1 to 3 at week 600; q must not move before the first post-step outcome can have arrived (week 600 + h)
T = 1200; sc = np.abs(rng.standard_normal(T))*np.where(np.arange(T) >= 600, 3.0, 1.0); h = 4
d = run_trackers(panel(sc, h), h, 0.1, mode="P").sort_values("forecast_date"); qp = d.q_tr.values
pre = qp[560:600 + h]; assert np.all(qp[600 + h + 10:600 + h + 40] > pre.max()), "q should rise only after the delayed feedback arrives"
first_rise = int(np.argmax(qp[600:] > pre.max() + 1e-9)); assert first_rise >= h, first_rise
print(f"test 3a (response delay): ok, first rise {first_rise} weeks after the step (horizon {h})")

# (3b) horizon lemma on a linear scale tracker (independent of run_trackers): q_{t+1} = q_t + a (s_t - q_t), state at t serves target t + h.
a, h = 0.3, 4; T = 52*60; t = np.arange(T); w = 2*np.pi/52; scale = 1 + 0.2*np.cos(w*t); q = np.ones(T)
for i in range(T - 1): q[i + 1] = q[i] + a*(scale[i] - q[i])
dev = scale[h:] - q[:-h]; tt = t[:-h]                      # deviation at the target
X = np.c_[np.cos(w*(tt + h)), np.sin(w*(tt + h))]; b = np.linalg.lstsq(X, dev[:], rcond=None)[0]; amp = np.hypot(*b)/0.2
Hlp = a/(np.exp(1j*w) - (1 - a)); Hh = abs(1 - Hlp*np.exp(-1j*w*h))
assert abs(amp - Hh) < 0.02, (amp, Hh); print(f"test 3b (horizon lemma): ok, deviation amplitude {amp:.3f} vs |H_h| {Hh:.3f}")
print("all tracker tests passed")
