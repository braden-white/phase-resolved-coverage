"""epsilon from data: amplitude of the error-scale cycle across phase bins, the empirical sensitivity f q*, and the leak fraction swing/(2 f q* eps)."""
import os as _os; HERE = _os.path.dirname(_os.path.abspath(__file__)); DATA = _os.environ.get('PRC_DATA', _os.path.join(HERE, '..', 'data-external'))
import runpy, io, contextlib, numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(_os.path.join(HERE, 'l_fit.py'))
gC, causal, gF, targets, fit, H = g['gC'], g['causal'], g['gF'], g['targets'], g['fit'], g['H']
panels = {"COVID cases": causal(gC['A']['case'], gC['truth']['case'])[0], "COVID deaths": causal(gC['A']['death'], gC['truth']['death'])[0], "flu hosp": gF['A_old']}
for name, df in panels.items():
    df = df.copy(); df["s"] = np.abs(df.truth - (df.q025 + df.q975)/2)/np.maximum((df.q975 - df.q025)/2, 1e-9)
    sw, w, l0 = targets[name]; a, K, r2 = fit(sw, w); out = []
    for h in (1, 2, 3, 4):
        d = df[df.h == h]; qb = d.groupby("phase").s.quantile(0.95).reindex(range(4)).values      # scale by phase (95% quantile of normalized score)
        eps = (qb.max() - qb.min())/(qb.max() + qb.min())                                         # relative half-range of the scale across bins
        p = lambda k: (d.s > 1.0/k).mean(); fq = (p(1.1) - p(0.9))/np.log(1.1/0.9)                # empirical sensitivity d p / d log(scale) at the operating point
        full = 2*fq*eps                                                                            # swing if the whole scale cycle leaked (|H|=1)
        out.append((h, eps, fq, full, sw[h-1], sw[h-1]/full, H(h, w, a)))
    print(f"{name}: fitted a={a:.2f}, omega={w:.3f}")
    for h, eps, fq, full, s, leak, Hh in out: print(f"  h={h}: scale cycle eps={eps:.2f}, f q*={fq:.3f}, full-leak swing={full*100:4.1f} pts, observed {s*100:4.1f} pts, leak fraction {leak:.2f}, |H_h| from fit {Hh:.2f}")
