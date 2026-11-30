"""L-1/L-2: fit the horizon-as-cadence transfer |H_h| to swing(h), three targets. Pre-registered in prereg-R2.md addendum 3."""
import os as _os; HERE = _os.path.dirname(_os.path.abspath(__file__)); DATA = _os.environ.get('PRC_DATA', _os.path.join(HERE, '..', 'data-external'))
import runpy, io, contextlib, numpy as np, pandas as pd
with contextlib.redirect_stdout(io.StringIO()):
    gC = runpy.run_path(_os.path.join(HERE, 'f1_hub.py')); gF = runpy.run_path(_os.path.join(HERE, 'fs_flu.py'))
def causal(A, truth):
    gu = (np.log(truth.clip(lower=1)) - np.log(truth.clip(lower=1).shift(2)))/2; df = A.copy(); gf = []
    for r in df.itertuples():
        d = r.target_end_date - pd.Timedelta(weeks=int(r.h)); gf.append(gu.at[d, r.location] if d in gu.index else np.nan)
    df["gf"] = gf; df = df.dropna(subset=["gf"]); edges = df[df.train].gf.quantile([0.25, 0.5, 0.75]).values; df["phase"] = np.digitize(df.gf, edges); return df, gu
def omega_from(gu, locs):
    acs = []
    for loc in locs:
        g = gu[loc].dropna().values; g = g - g.mean()
        if len(g) < 30: continue
        ac = np.array([np.sum(g[:-k]*g[k:])/np.sum(g*g) for k in range(1, 40)]); acs.append(ac)
    ac = np.mean(acs, 0); l0 = int(np.argmax(ac < 0)) + 1; return 2*np.pi/(4*l0), l0
def swings(df): return np.array([np.ptp(df[df.h == h].groupby("phase").miss95.mean().reindex(range(4)).values) for h in (1, 2, 3, 4)])
def H(h, w, a): Hlp = a/(np.exp(1j*w) - (1-a)); return abs(1 - Hlp*np.exp(-1j*w*h))
def fit(sw, w):
    best = None
    for a in np.linspace(0.005, 0.995, 400):
        x = np.array([H(h, w, a) for h in (1, 2, 3, 4)]); K = np.dot(x, sw)/np.dot(x, x); r = sw - K*x; sse = np.dot(r, r)
        if best is None or sse < best[0]: best = (sse, a, K)
    sse, a, K = best; r2 = 1 - sse/np.sum((sw - sw.mean())**2); return a, K, r2
targets = {}
for k in ("case", "death"):
    df, gu = causal(gC['A'][k], gC['truth'][k]); w, l0 = omega_from(gu, df.location.unique()); targets[f"COVID {k}s"] = (swings(df), w, l0)
A_old = gF['A_old']; T = gF['T']; gu = (np.log(T.clip(lower=1)) - np.log(T.clip(lower=1).shift(2)))/2
w, l0 = omega_from(gu.loc["2022-01-01":"2023-06-30"], A_old.location.unique()); targets["flu hosp"] = (swings(A_old), w, l0)
ok1 = ok2 = True
for name, (sw, w, l0) in targets.items():
    a, K, r2 = fit(sw, w); inc = np.diff(sw); conc = np.all(np.diff(inc) <= 1e-9)
    fitted = K*np.array([H(h, w, a) for h in (1, 2, 3, 4)])
    print(f"{name}: swings h=1..4 {np.round(sw*100,1)} pts | ACF zero-crossing {l0} wk -> period {4*l0} wk, omega {w:.3f}/wk | fit a = {a:.3f}, K = {K*100:.1f}, R^2 = {r2:.3f} | fitted {np.round(fitted*100,1)} | increments {np.round(inc*100,1)} concave: {conc} | tracker lag L = {np.angle(-a/(np.exp(1j*w)-(1-a)))/w:.1f} wk")
    ok1 &= (0 < a < 1) and r2 >= 0.9
    if name.startswith("COVID"): ok2 &= conc
print(f"L-1 {'PASS' if ok1 else 'KILL'}   L-2 {'PASS' if ok2 else 'KILL'}")
