"""Online conformal trackers (P, PI, AR-D) on top of a hub ensemble, with h-week feedback delay. Shared by cp_trackers.py and test_trackers.py."""
import numpy as np, pandas as pd

def run_trackers(df, h, eta, KI=0.2, mode="P", base_mult=None):
    """online per state; feedback arrives when target_end_date <= current forecast_date. Returns miss indicator per row."""
    d = df[df.h == h].sort_values(["location", "forecast_date"]).copy()
    ctr = ((d.q025 + d.q975)/2).values; hw = ((d.q975 - d.q025)/2).values
    if base_mult is not None: hw = hw*d.phase.map(base_mult).values                         # schedule first, tracker on top
    s = np.abs(d.truth.values - ctr)/np.maximum(hw, 1e-9); miss = np.zeros(len(d), bool); qs = np.zeros(len(d))
    for loc, idx in d.groupby("location").indices.items():
        fd = d.forecast_date.values[idx]; ted = d.target_end_date.values[idx]; q = 1.0; integ = 0.0; hist = []; past = []
        for j, i in enumerate(idx):
            # process all feedback that has arrived by this forecast date (targets ended <= fd[j]) and not yet used
            while hist and hist[0][0] <= fd[j]:
                _, sc, qq = hist.pop(0); err = float(sc > qq)
                integ += err - 0.05; q = q + eta*(err - 0.05)
                if mode == "PI": q = max(q, 0.0)
                past.append(sc) if mode == "ARD" else None
            if mode == "PI": qq = q + KI*np.tan(np.clip(integ*np.pi/(2*50), -1.5, 1.5))       # saturating integrator over ~50 steps
            elif mode == "ARD" and len(past) >= 8:
                X = np.array([past[k-3:k] for k in range(3, len(past))]); y = np.array(past[3:]); beta = np.linalg.lstsq(np.c_[np.ones(len(X)), X], y, rcond=None)[0]
                pred = beta[0] + beta[1:] @ np.array(past[-3:]); resid = y - (np.c_[np.ones(len(X)), X] @ beta); qq = pred + np.quantile(resid, 0.95) + (q - 1.0)
            else: qq = q
            qq = max(qq, 0.0); qs[i] = qq; miss[i] = s[i] > qq; hist.append((ted[j], s[i], qq))
    d["miss_tr"] = miss; d["q_tr"] = qs; return d
