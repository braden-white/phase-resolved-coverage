"""FS-V (real-time vintages for the phase) and FS-R (rolling relearn of the multipliers). Pre-registered in prereg-R2.md addendum."""
import os as _os; HERE = _os.path.dirname(_os.path.abspath(__file__)); DATA = _os.environ.get('PRC_DATA', _os.path.join(HERE, '..', 'data-external'))
import runpy, io, contextlib, numpy as np, pandas as pd
with contextlib.redirect_stdout(io.StringIO()): g = runpy.run_path(_os.path.join(HERE, 'fs_flu.py'))
A_old, A_new, profile, learn, apply, edges, NEW = g['A_old'], g['A_new'], g['profile'], g['learn'], g['apply'], g['edges'], g['NEW']
labels = ["strong decline", "mild decline", "mild growth", "strong growth"]

# ---------- FS-V ----------
ts = pd.read_csv(f"{NEW}/target-data/time-series.csv", dtype={"location": str}, usecols=["as_of", "target_end_date", "location", "observation"])
ts["as_of"] = pd.to_datetime(ts.as_of); ts["target_end_date"] = pd.to_datetime(ts.target_end_date)
vintages = np.sort(ts.as_of.unique())
def phase_vintage(df):
    out = df.copy(); gf = np.full(len(out), np.nan)
    for fd, idx in out.groupby("forecast_date").groups.items():
        v = vintages[vintages <= fd]
        if len(v) == 0: continue
        snap = ts[ts.as_of == v[-1]].pivot_table(index="target_end_date", columns="location", values="observation")
        gu = (np.log(snap.clip(lower=1)) - np.log(snap.clip(lower=1).shift(2)))/2
        last = gu.index[gu.index <= fd]
        if len(last) == 0: continue
        row = gu.loc[last[-1]]
        for i in idx:
            loc = out.at[i, "location"]
            if loc in row.index: gf[out.index.get_loc(i)] = row[loc]
    out["gf_v"] = gf; out = out.dropna(subset=["gf_v"]); out["phase_v"] = np.digitize(out.gf_v, edges); return out
V = phase_vintage(A_new)
changed = (V.phase_v != V.phase).mean()
print(f"FS-V: {len(V)} state-forecasts with a vintage; phase bin differs from final-data bin in {changed*100:.1f}% of rows; vintages {str(vintages[0])[:10]}..{str(vintages[-1])[:10]} ({len(vintages)})")
def report(te2, tag, col="phase"):
    pr = lambda c: te2.groupby(col)[c].mean().reindex(range(4)).values
    p0, p1 = pr("miss95"), pr("miss_adj"); sw0, sw1 = np.ptp(p0), np.ptp(p1); c0, c1 = 1-te2.miss95.mean(), 1-te2.miss_adj.mean()
    red = 1 - sw1/sw0 if sw0 > 0 else 0; toward = abs(c1-0.95) < abs(c0-0.95)
    print(f"  {tag}: unadjusted " + " ".join(f"{v*100:5.1f}%" for v in p0) + f" (swing {sw0*100:4.1f}, cov {c0*100:.1f}%) -> scheduled " + " ".join(f"{v*100:5.1f}%" for v in p1) + f" (swing {sw1*100:4.1f}, cov {c1*100:.1f}%)  reduction {red*100:.0f}%  toward: {toward}")
    return red, toward, c1
nV = 0
for h in (1, 3):
    m = learn(A_old[A_old.h == h])
    for s in ("2023-24", "2024-25", "2025-26"):
        te = V[(V.h == h) & (V.season == s)].copy(); te["phase"] = te.phase_v          # classify AND evaluate by the vintage phase
        red, toward, _ = report(apply(te, m), f"h={h} {s} vintage-phase (n={len(te)})")
        if h == 1: nV += (red >= 0.25) and toward
print("  FS-V:", "PASS" if (nV >= 2 and changed < 0.25) else "KILL", f"({nV}/3 seasons at h=1, {changed*100:.0f}% bins changed)")

# ---------- FS-R ----------
print("FS-R: rolling 52-week relearn (only forecasts whose target week had ended by the forecast date), vs fixed 2022-23 multipliers")
ALL = pd.concat([A_old.assign(season="2022-23"), A_new])
for h in (1, 3):
    m_fixed = learn(A_old[A_old.h == h]); pool = ALL[ALL.h == h]
    rows = []
    for fd, grp in A_new[A_new.h == h].groupby("forecast_date"):
        tr = pool[(pool.target_end_date <= fd) & (pool.forecast_date >= fd - pd.Timedelta(weeks=52))]
        m = learn(tr) if len(tr) else dict(m_fixed)
        for b in range(4):
            if (tr.phase == b).sum() < 50: m[b] = m_fixed[b]
        rows.append(apply(grp, m))
    R = pd.concat(rows); nR = 0
    for s in ("2023-24", "2024-25", "2025-26"):
        te = R[R.season == s]; te_fixed = apply(A_new[(A_new.h == h) & (A_new.season == s)], m_fixed)
        c_fixed = 1 - te_fixed.miss_adj.mean(); red, toward, c_roll = report(te, f"h={h} {s} rolling")
        closer = abs(c_roll - 0.95) < abs(c_fixed - 0.95); print(f"     fixed-multiplier coverage {c_fixed*100:.1f}% vs rolling {c_roll*100:.1f}% -> {'closer' if closer else 'not closer'}")
        if h == 1: nR += closer and (red >= 0.25)
    if h == 1: print("  FS-R:", "PASS" if nR >= 2 else "KILL", f"({nR}/3 seasons)")
