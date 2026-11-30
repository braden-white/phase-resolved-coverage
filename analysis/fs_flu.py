"""FS: F1 replication on the CDC FluSight ensemble (flu hospitalizations). Pre-registered in spc-work/prereg-R2.md (FS-A..E)."""
import os as _os; HERE = _os.path.dirname(_os.path.abspath(__file__)); DATA = _os.environ.get('PRC_DATA', _os.path.join(HERE, '..', 'data-external'))
import numpy as np, pandas as pd, glob, warnings
warnings.filterwarnings("ignore"); rng = np.random.default_rng(0)
OLD = _os.path.join(DATA, "cdcepi/flusight-forecast-data"); NEW = _os.path.join(DATA, "cdcepi/flusight-forecast-hub")
labels = ["strong decline", "mild decline", "mild growth", "strong growth"]

# ---------- truth (final values) ----------
def truth_old():
    t = pd.read_csv(f"{OLD}/data-truth/truth-Incident Hospitalizations.csv", dtype={"location": str})
    t["date"] = pd.to_datetime(t.date); return t.pivot_table(index="date", columns="location", values="value")
def truth_new():
    t = pd.read_csv(f"{NEW}/target-data/target-hospital-admissions.csv", dtype={"location": str})
    t["date"] = pd.to_datetime(t.date); return t.pivot_table(index="date", columns="location", values="value")
T_old, T_new = truth_old(), truth_new()
states = [c for c in T_old.columns if c.isdigit() and int(c) <= 56]          # 50 states + DC (FIPS <= 56), excludes PR/VI/US
# one truth table for everything: new-hub truth where it exists, else old
T = T_new.combine_first(T_old)

# ---------- forecasts ----------
def load_old():
    rows = []
    for f in sorted(glob.glob(f"{OLD}/data-forecasts/Flusight-ensemble/20*.csv")):
        d = pd.read_csv(f, dtype={"location": str}); d = d[(d.type == "quantile") & d["quantile"].isin([0.025, 0.975]) & d.location.isin(states + ["US"])]
        d["h"] = d.target.str.extract(r"(\d) wk").astype(int); rows.append(d[["location", "h", "quantile", "forecast_date", "target_end_date", "value"]])
    return pd.concat(rows)
def load_new():
    rows = []
    for f in sorted(glob.glob(f"{NEW}/model-output/FluSight-ensemble/20*.csv")):
        d = pd.read_csv(f, dtype={"location": str})
        d = d[(d.output_type == "quantile") & (d.target == "wk inc flu hosp") & d.location.isin(states + ["US"]) & (d.horizon >= 1)]
        d["output_type_id"] = d.output_type_id.astype(float); d = d[d.output_type_id.isin([0.025, 0.975])]
        d = d.rename(columns={"reference_date": "forecast_date", "horizon": "h", "output_type_id": "quantile"}); rows.append(d[["location", "h", "quantile", "forecast_date", "target_end_date", "value"]])
    return pd.concat(rows)
def pivot(F):
    F = F.copy(); F["target_end_date"] = pd.to_datetime(F.target_end_date); F["forecast_date"] = pd.to_datetime(F.forecast_date)
    P = F.pivot_table(index=["location", "h", "forecast_date", "target_end_date"], columns="quantile", values="value").reset_index()
    P.columns = ["location", "h", "forecast_date", "target_end_date", "q025", "q975"]; return P
P_old, P_new = pivot(load_old()), pivot(load_new())

# ---------- truth, miss, causal phase ----------
gu = (np.log(T.clip(lower=1)) - np.log(T.clip(lower=1).shift(2))) / 2        # uncentered 2-week growth on unsmoothed truth
def attach(P):
    out = P.copy(); tv, gf = [], []
    for r in out.itertuples():
        tv.append(T.at[r.target_end_date, r.location] if (r.target_end_date in T.index and r.location in T.columns) else np.nan)
        d = T.index[T.index <= r.forecast_date]                                   # last target_end_date <= forecast date
        gf.append(gu.at[d[-1], r.location] if (len(d) and r.location in gu.columns) else np.nan)
    out["truth"] = tv; out["gf"] = gf; out = out.dropna(subset=["truth", "gf"])
    out["miss95"] = (out.truth < out.q025) | (out.truth > out.q975); return out
A_old, A_new = attach(P_old[P_old.location != "US"]), attach(P_new[P_new.location != "US"])
A_old["train"] = A_old.forecast_date < "2022-08-01"
edges = A_old[A_old.train].gf.quantile([0.25, 0.5, 0.75]).values                   # bin edges from TRAIN only
for A in (A_old, A_new): A["phase"] = np.digitize(A.gf, edges)
A_new["season"] = np.where(A_new.forecast_date < "2024-08-01", "2023-24", np.where(A_new.forecast_date < "2025-08-01", "2024-25", "2025-26"))
print(f"old repo: {len(A_old)} state-forecasts, train {A_old.train.sum()}, test {(~A_old.train).sum()}; bin edges (growth/wk) {np.round(edges,3)}")
print(f"new hub: {len(A_new)} state-forecasts; by season: {A_new.groupby('season').size().to_dict()}; horizons {sorted(A_new.h.unique())}")

def profile(df, col="miss95"): return df.groupby("phase")[col].mean().reindex(range(4)).values
def boot_states(df, fn, n=200):
    sts = df.location.unique(); out = []
    for _ in range(n):
        pick = rng.choice(sts, len(sts)); out.append(fn(pd.concat([df[df.location == s] for s in pick])))
    return np.array(out)

print("=" * 100); print("FS-A: 95% PI miss rate by causal phase bin, primary repo pooled (2022-23 data)")
okA = 0
for h in (1, 2, 3, 4):
    df = A_old[A_old.h == h]; p = profile(df)
    bs = boot_states(df, lambda s: profile(s)[3] - profile(s)[0]); lo, hi = np.percentile(bs, [5, 95]); okA += p[3] > p[0]
    print(f"  h={h}: n={len(df):5d}  " + "  ".join(f"{l}: {v*100:5.1f}%" for l, v in zip(labels, p)) + f"  | growth-decline {100*(p[3]-p[0]):+5.1f} pts [90% {100*lo:+.1f},{100*hi:+.1f}]")
print("  FS-A:", "PASS" if okA >= 3 else "KILL", f"({okA}/4 horizons)")

print("=" * 100); print("FS-B: swing by horizon")
sw = {h: np.ptp(profile(A_old[A_old.h == h])) for h in (1, 2, 3, 4)}
print("  " + "  ".join(f"h={h}: {v*100:4.1f} pts" for h, v in sw.items()) + " | aggregate 95% coverage by h: " + " ".join(f"{(1-A_old[A_old.h==h].miss95.mean())*100:.1f}%" for h in (1,2,3,4)))
print("  FS-B:", "PASS" if sw[4] > sw[1] else "KILL")

def learn(df_tr):
    m = {}
    for b in range(4):
        tr = df_tr[df_tr.phase == b]
        if len(tr) < 50: m[b] = 1.0; continue
        ctr = (tr.q025 + tr.q975)/2; hw = (tr.q975 - tr.q025)/2; m[b] = float(np.quantile(np.abs(tr.truth - ctr)/np.maximum(hw, 1e-9), 0.95))
    return m
def apply(df_te, m):
    te = df_te.copy(); ctr = (te.q025 + te.q975)/2; hw = (te.q975 - te.q025)/2; te["miss_adj"] = np.abs(te.truth - ctr) > te.phase.map(m).values*hw; return te
def report(te2, tag):
    p0, p1 = profile(te2, "miss95"), profile(te2, "miss_adj"); sw0, sw1 = np.ptp(p0), np.ptp(p1); c0, c1 = 1-te2.miss95.mean(), 1-te2.miss_adj.mean()
    red = 1 - sw1/sw0 if sw0 > 0 else 0; toward = abs(c1-0.95) < abs(c0-0.95)
    print(f"  {tag}: unadjusted " + " ".join(f"{v*100:5.1f}%" for v in p0) + f" (swing {sw0*100:4.1f}, cov {c0*100:.1f}%) -> scheduled " + " ".join(f"{v*100:5.1f}%" for v in p1) + f" (swing {sw1*100:4.1f}, cov {c1*100:.1f}%)  reduction {red*100:.0f}%  toward nominal: {toward}")
    return red, toward

print("=" * 100); print("FS-C: multipliers from 2021-22 season, applied to 2022-23 season (causal phase)")
passC = True
for h in (1, 4):
    df = A_old[A_old.h == h]; m = learn(df[df.train]); te2 = apply(df[~df.train], m)
    print(f"  h={h} multipliers by phase {[round(m[b],2) for b in range(4)]}"); red, toward = report(te2, f"h={h}")
    passC &= (red >= (0.5 if h == 1 else 0.25)) and (toward if h == 1 else True)
print("  FS-C:", "PASS" if passC else "KILL")

print("=" * 100); print("FS-D: multipliers from all 2022-23 data, applied to the new hub, by season")
nD = 0
for h in (1, 3):
    m = learn(A_old[A_old.h == h]); print(f"  h={h} multipliers {[round(m[b],2) for b in range(4)]}")
    for s in ("2023-24", "2024-25", "2025-26"):
        te = A_new[(A_new.h == h) & (A_new.season == s)]
        if len(te) < 100: print(f"  h={h} {s}: only {len(te)} rows, skipped"); continue
        red, toward = report(apply(te, m), f"h={h} {s} (n={len(te)})")
        if h == 1: nD += (red >= 0.25) and toward
print("  FS-D:", "PASS" if nD >= 2 else "KILL", f"({nD}/3 seasons at h=1)")

print("=" * 100); print("FS-E: national h=1 miss sequence, both repos")
nat = pd.concat([attach(P_old[P_old.location == "US"]), attach(P_new[P_new.location == "US"])]); nat = nat[nat.h == 1].drop_duplicates("target_end_date").sort_values("target_end_date")
e = nat.miss95.astype(float).values
def lrv(e, K=8):
    x = e - e.mean(); g0 = np.mean(x*x); return 1 + 2*sum(np.mean(x[:-k]*x[k:]) for k in range(1, K+1))/g0 if g0 > 0 else np.nan
bs = []
for _ in range(1000):
    nb = len(e)//8; st = rng.integers(0, len(e)-8, nb); bs.append(lrv(np.concatenate([e[s:s+8] for s in st])))
lo, hi = np.nanpercentile(bs, [5, 95]); rat = lrv(e)
print(f"  n={len(e)} weeks, misses {int(e.sum())}, miss rate {e.mean()*100:.1f}%, LRV ratio {rat:.2f} [90% {lo:.2f},{hi:.2f}] ->", "PASS" if (rat > 1 and lo > 1) else ("KILL (underpowered: <10 misses)" if e.sum() < 10 else "KILL"))
