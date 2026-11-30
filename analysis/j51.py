"""51-vs-56 jurisdiction robustness for the COVID panels (causal phase)."""
import os as _os; HERE = _os.path.dirname(_os.path.abspath(__file__)); DATA = _os.environ.get('PRC_DATA', _os.path.join(HERE, '..', 'data-external'))
import runpy, io, contextlib, numpy as np
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(_os.path.join(HERE, 'l_fit.py'))
gC, causal, fit, omega_from, swings = g['gC'], g['causal'], g['fit'], g['omega_from'], g['swings']
for k in ('case', 'death'):
    df, gu = causal(gC['A'][k], gC['truth'][k]); st = df[df.location.str.isdigit() & (df.location.astype(int) <= 56)]
    print(f"{k}: all {df.location.nunique()} jurisdictions vs states+DC {st.location.nunique()}")
    for name, d in (("all56", df), ("51", st)):
        prof = {h: d[d.h == h].groupby('phase').miss95.mean().reindex(range(4)).values*100 for h in (1, 4)}
        sw = swings(d)*100; w, l0 = omega_from(gu, d.location.unique()); a, K, r2 = fit(sw/100, w)
        print(f"  {name}: h=1 " + " ".join(f"{v:5.1f}" for v in prof[1]) + " | h=4 " + " ".join(f"{v:5.1f}" for v in prof[4]) + f" | swings {np.round(sw,1)} | fit a={a:.2f} R2={r2:.2f}")
