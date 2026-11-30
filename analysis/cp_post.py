"""Post hoc (not pre-registered): compare methods at MATCHED 95% test coverage by a single global scalar on each method's half-widths."""
import os as _os; HERE = _os.path.dirname(_os.path.abspath(__file__)); DATA = _os.environ.get('PRC_DATA', _os.path.join(HERE, '..', 'data-external'))
import runpy, io, contextlib, numpy as np, pandas as pd
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(_os.path.join(HERE, 'cp_trackers.py'))
run_trackers, learn, panels = g['run_trackers'], g['learn'], g['panels']
def matched(d, qcol):
    """d has truth, ctr, hw (effective), q (multiplier per row). Find kappa so that coverage = 95%, return swing and rel swing."""
    need = d.s.values/np.maximum(d[qcol].values, 1e-9); kappa = np.quantile(need, 0.95); miss = need > kappa
    p = pd.Series(miss).groupby(d.phase.values).mean().reindex(range(4)).values; return np.ptp(p), kappa
for name, (df, H, train) in panels.items():
    df = df.copy(); df["train"] = train.values if hasattr(train, "values") else train
    for h in (1, H):
        te = df[(df.h == h) & ~df.train].copy(); te["s"] = np.abs(te.truth - (te.q025+te.q975)/2)/np.maximum((te.q975-te.q025)/2, 1e-9); te["one"] = 1.0
        out = {"published": matched(te, "one")}
        for mode in ("P", "PI", "ARD"):
            d = run_trackers(df, h, 0.1, mode=mode); d = d[~d.train].copy(); d["s"] = np.abs(d.truth - (d.q025+d.q975)/2)/np.maximum((d.q975-d.q025)/2, 1e-9); out[mode] = matched(d, "q_tr")
        m = learn(df[(df.h == h) & df.train]); te["msched"] = te.phase.map(m); out["schedule"] = matched(te, "msched")
        print(f"{name} h={h}: " + " | ".join(f"{k}: swing {v[0]*100:4.1f} pts (x{v[1]:.2f})" for k, v in out.items()))
