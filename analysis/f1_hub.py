"""F1: Filter Law and scheduled correction on the COVID-19 Forecast Hub 4-week ensemble. Pre-registered in spc-work/prereg-F1-forecast-hub.md."""
import os as _os; HERE = _os.path.dirname(_os.path.abspath(__file__)); DATA = _os.environ.get('PRC_DATA', _os.path.join(HERE, '..', 'data-external'))
import numpy as np, pandas as pd, glob, os, warnings
warnings.filterwarnings("ignore")
HUB = _os.path.join(DATA, "reichlab/covid19-forecast-hub/data-processed/COVIDhub-4_week_ensemble")
JHU = _os.path.join(DATA, "jhu/covid/csse_covid_19_data/csse_covid_19_time_series")
rng = np.random.default_rng(0)

# ---------- truth: weekly incident (Sun-Sat, target_end_date = Saturday), per state FIPS ----------
def weekly_truth(kind):
    f = f"{JHU}/time_series_covid19_{'confirmed' if kind=='case' else 'deaths'}_US.csv"
    df = pd.read_csv(f); datecols = [c for c in df.columns if "/" in c]
    st = df.groupby("Province_State")[datecols].sum()
    fips = pd.read_csv(f, usecols=["Province_State", "FIPS"]).dropna().groupby("Province_State")["FIPS"].min()
    # state FIPS = first two digits of county FIPS; use the hub's locations file for the mapping
    loc = pd.read_csv(_os.path.join(DATA, "reichlab/covid19-forecast-hub/data-locations/locations.csv")) if os.path.exists(_os.path.join(DATA, "reichlab/covid19-forecast-hub/data-locations/locations.csv")) else None
    cum = st.T; cum.index = pd.to_datetime(cum.index, format="%m/%d/%y")
    inc = cum.diff().fillna(0)
    wk = inc.resample("W-SAT").sum()                         # weekly incidence ending Saturday
    return wk, loc
wk_case, loc = weekly_truth("case"); wk_death, _ = weekly_truth("death")
if loc is None:
    os.system(f"cd {_os.path.join(DATA, 'reichlab/covid19-forecast-hub')} && git sparse-checkout add data-locations >/dev/null 2>&1")
    loc = pd.read_csv(_os.path.join(DATA, "reichlab/covid19-forecast-hub/data-locations/locations.csv"))
name2fips = {r.location_name: str(r.location).zfill(2) for r in loc.itertuples() if len(str(r.location)) <= 2}
states = {n: f for n, f in name2fips.items() if f != "US" and n in wk_case.columns}
truth = {}
for kind, wk in (("case", wk_case), ("death", wk_death)):
    T = wk[list(states)].rename(columns=states); truth[kind] = T

# ---------- forecasts: 95% and 50% PIs, horizons 1-4, inc case/death, states ----------
rows = []
for f in sorted(glob.glob(f"{HUB}/20*.csv")):
    d = pd.read_csv(f, dtype={"location": str})
    d = d[(d.type == "quantile") & d.target.str.contains("wk ahead inc") & d.location.isin(set(states.values()))]
    if d.empty: continue
    d = d[d["quantile"].isin([0.025, 0.25, 0.75, 0.975])]
    d["h"] = d.target.str.extract(r"(\d) wk").astype(int); d["kind"] = np.where(d.target.str.contains("case"), "case", "death")
    rows.append(d[["location", "kind", "h", "quantile", "forecast_date", "target_end_date", "value"]])
F = pd.concat(rows); F["target_end_date"] = pd.to_datetime(F.target_end_date); F["forecast_date"] = pd.to_datetime(F.forecast_date)
P = F.pivot_table(index=["location", "kind", "h", "forecast_date", "target_end_date"], columns="quantile", values="value").reset_index()
P.columns = ["location", "kind", "h", "forecast_date", "target_end_date", "q025", "q25", "q75", "q975"]

# ---------- attach truth and phase ----------
def attach(kind):
    Tk = truth[kind]; out = P[P.kind == kind].copy()
    tv = []; ph = []
    sm = Tk.rolling(3, center=True, min_periods=1).mean()
    g = (np.log(sm.clip(lower=1)) - np.log(sm.clip(lower=1).shift(2))) / 2          # local weekly growth rate
    for r in out.itertuples():
        d = r.target_end_date
        if d in Tk.index and r.location in Tk.columns: tv.append(Tk.at[d, r.location]); ph.append(g.at[d, r.location])
        else: tv.append(np.nan); ph.append(np.nan)
    out["truth"] = tv; out["growth"] = ph; out = out.dropna(subset=["truth", "growth"])
    out = out[out.truth >= 0]
    out["miss95"] = (out.truth < out.q025) | (out.truth > out.q975); out["miss50"] = (out.truth < out.q25) | (out.truth > out.q75)
    return out
A = {k: attach(k) for k in ("case", "death")}
# phase bins by pooled growth quantiles (sealed definition): 4 bins
for k in A:
    qs = A[k].growth.quantile([0.25, 0.5, 0.75]).values
    A[k]["phase"] = np.digitize(A[k].growth, qs)       # 0 strong decline ... 3 strong growth
    A[k]["train"] = A[k].forecast_date < "2022-01-01"

labels = ["strong decline", "mild decline", "mild growth", "strong growth"]
def profile(df, col="miss95"): return df.groupby("phase")[col].mean().reindex(range(4)).values
def boot_states(df, fn, n=300):
    sts = df.location.unique(); out = []
    for _ in range(n):
        pick = rng.choice(sts, len(sts)); sub = pd.concat([df[df.location == s] for s in pick]); out.append(fn(sub))
    return np.array(out)

print("=" * 90); print("F1-A: 95% PI miss rate, strong-growth vs strong-decline, by horizon (states pooled)")
passA = {}
for k in A:
    ok = 0
    for h in (1, 2, 3, 4):
        df = A[k][A[k].h == h]; p = profile(df); n = len(df)
        bs = boot_states(df, lambda s: profile(s)[3] - profile(s)[0], 200); lo, hi = np.percentile(bs, [5, 95])
        flag = p[3] > p[0]; ok += flag
        print(f"  {k:5s} h={h}: n={n:6d}  " + "  ".join(f"{l}: {v*100:5.1f}%" for l, v in zip(labels, p)) + f"  | growth-decline = {100*(p[3]-p[0]):+5.1f} pts [90% {100*lo:+.1f},{100*hi:+.1f}]  {'OK' if flag else 'no'}")
    passA[k] = ok >= 3
print("  F1-A:", "PASS" if all(passA.values()) else "KILL", passA)

print("=" * 90); print("F1-B: phase swing of 95% miss rate by horizon (max-min over 4 bins)")
passB = {}
for k in A:
    sw = {h: np.ptp(profile(A[k][A[k].h == h])) for h in (1, 2, 3, 4)}
    print(f"  {k:5s}: " + "  ".join(f"h={h}: {v*100:4.1f} pts" for h, v in sw.items()) + f"  | aggregate 95% coverage by h: " + " ".join(f"{(1-A[k][A[k].h==h].miss95.mean())*100:.1f}%" for h in (1,2,3,4)))
    passB[k] = sw[4] > sw[1]
print("  F1-B:", "PASS" if all(passB.values()) else "KILL", passB)

print("=" * 90); print("F1-C: scheduled width multiplier learned on train (<2022), applied on test (>=2022), cases, h=1 and h=4")
def apply_mult(df_tr, df_te):
    """per phase bin: multiplier m on half-widths (about the median of the interval) giving 95% coverage on train; apply to test."""
    mults = {}
    for b in range(4):
        tr = df_tr[df_tr.phase == b]
        if len(tr) < 50: mults[b] = 1.0; continue
        ctr = (tr.q025 + tr.q975)/2; hw = (tr.q975 - tr.q025)/2
        need = np.abs(tr.truth - ctr)/np.maximum(hw, 1e-9)                  # multiplier needed to cover each point
        mults[b] = float(np.quantile(need, 0.95))
    te = df_te.copy(); ctr = (te.q025 + te.q975)/2; hw = (te.q975 - te.q025)/2; m = te.phase.map(mults).values
    te["miss_adj"] = (np.abs(te.truth - ctr) > m*hw)
    return te, mults
passC = True
for h in (1, 4):
    df = A["case"][A["case"].h == h]; tr, te = df[df.train], df[~df.train]
    te2, mults = apply_mult(tr, te)
    p0, p1 = profile(te2, "miss95"), profile(te2, "miss_adj"); sw0, sw1 = np.ptp(p0), np.ptp(p1)
    cov0, cov1 = 1 - te2.miss95.mean(), 1 - te2.miss_adj.mean()
    red = 1 - sw1/sw0 if sw0 > 0 else 0; toward = abs(cov1 - 0.95) < abs(cov0 - 0.95)
    print(f"  cases h={h}: multipliers by phase {[round(mults[b],2) for b in range(4)]}")
    print(f"     test unadjusted: " + " ".join(f"{v*100:5.1f}%" for v in p0) + f"  swing {sw0*100:4.1f} pts, coverage {cov0*100:.1f}%")
    print(f"     test scheduled : " + " ".join(f"{v*100:5.1f}%" for v in p1) + f"  swing {sw1*100:4.1f} pts, coverage {cov1*100:.1f}%  | swing reduction {red*100:.0f}%  coverage toward nominal: {toward}")
    passC &= (red >= 0.5) and toward
print("  F1-C:", "PASS" if passC else "KILL")

print("=" * 90); print("F1-D: long-run-variance ratio of the national h=1 95% miss sequence (identity -> 0, iid -> 1, clustering -> >1)")
nat = []
for f in sorted(glob.glob(f"{HUB}/20*.csv")):
    d = pd.read_csv(f, dtype={"location": str}); d = d[(d.location == "US") & (d.type == "quantile") & (d.target == "1 wk ahead inc death") & d["quantile"].isin([0.025, 0.975])]
    if len(d) == 2: nat.append((pd.to_datetime(d.target_end_date.iloc[0]), d[d["quantile"] == 0.025].value.iloc[0], d[d["quantile"] == 0.975].value.iloc[0]))
nat = pd.DataFrame(nat, columns=["ted", "lo", "hi"]).drop_duplicates("ted").set_index("ted")
us = wk_death.sum(axis=1); nat["truth"] = [us.get(d, np.nan) for d in nat.index]; nat = nat.dropna()
e = ((nat.truth < nat.lo) | (nat.truth > nat.hi)).astype(float).values
def lrv_ratio(e, K=8):
    x = e - e.mean(); g0 = np.mean(x*x)
    return 1 + 2*sum(np.mean(x[:-k]*x[k:]) for k in range(1, K+1))/g0 if g0 > 0 else np.nan
rat = lrv_ratio(e); bs = []
for _ in range(1000):
    nb = len(e)//8; starts = rng.integers(0, len(e)-8, nb); bs.append(lrv_ratio(np.concatenate([e[s:s+8] for s in starts])))
lo, hi = np.nanpercentile(bs, [5, 95])
print(f"  national deaths h=1: n={len(e)} weeks, miss rate {e.mean()*100:.1f}%, LRV ratio {rat:.2f} [90% {lo:.2f},{hi:.2f}]  ->", "PASS (misses cluster; not a tracker)" if (rat > 1 and lo > 1) else "KILL")

print("=" * 90); print("SUPPLEMENT (not pre-registered): F1-C with phase known at FORECAST time (growth at forecast_date), the deployable version")
for k in ("case", "death"):
    Tk = truth[k]; sm = Tk.rolling(3, center=True, min_periods=1).mean(); g = (np.log(sm.clip(lower=1)) - np.log(sm.clip(lower=1).shift(2)))/2
    df = A[k].copy()
    # growth known at forecast date: use the last complete week before the forecast date (target_end_date - h weeks - 1 week), uncentered
    gu = (np.log(Tk.clip(lower=1)) - np.log(Tk.clip(lower=1).shift(2)))/2
    gf = []
    for r in df.itertuples():
        d = r.target_end_date - pd.Timedelta(weeks=int(r.h)); gf.append(gu.at[d, r.location] if d in gu.index else np.nan)
    df["gf"] = gf; df = df.dropna(subset=["gf"]); qs = df.gf.quantile([0.25, 0.5, 0.75]).values; df["phase"] = np.digitize(df.gf, qs)
    for h in (1, 4):
        dd = df[df.h == h]; tr, te = dd[dd.train], dd[~dd.train]; te2, mults = apply_mult(tr, te)
        p0, p1 = profile(te2, "miss95"), profile(te2, "miss_adj"); cov0, cov1 = 1-te2.miss95.mean(), 1-te2.miss_adj.mean()
        print(f"  {k:5s} h={h}: multipliers {[round(mults[b],2) for b in range(4)]} | test by forecast-time phase: unadjusted " + " ".join(f"{v*100:4.1f}%" for v in p0) + f" (swing {np.ptp(p0)*100:.1f}, cov {cov0*100:.1f}%) -> scheduled " + " ".join(f"{v*100:4.1f}%" for v in p1) + f" (swing {np.ptp(p1)*100:.1f}, cov {cov1*100:.1f}%)  reduction {100*(1-np.ptp(p1)/np.ptp(p0)):.0f}%")
