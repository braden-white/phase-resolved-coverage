"""CP: reactive conformal trackers (P, PI, AR-D) vs the per-phase schedule, on the COVID (cases) and flu panels. Pre-registered CP-1..5."""
import os as _os; HERE = _os.path.dirname(_os.path.abspath(__file__)); DATA = _os.environ.get('PRC_DATA', _os.path.join(HERE, '..', 'data-external'))
import runpy, io, contextlib, numpy as np, pandas as pd
with contextlib.redirect_stdout(io.StringIO()):
    gF = runpy.run_path(_os.path.join(HERE, 'fs_flu.py')); gC = runpy.run_path(_os.path.join(HERE, 'f1_hub.py'))
learn, apply = gF['learn'], gF['apply']
# ---------- panels with causal phase ----------
def covid_panel():
    A, truth = gC['A']['case'], gC['truth']['case']; Tk = truth; gu = (np.log(Tk.clip(lower=1)) - np.log(Tk.clip(lower=1).shift(2)))/2
    df = A.copy(); gf = []
    for r in df.itertuples():
        d = r.target_end_date - pd.Timedelta(weeks=int(r.h)); gf.append(gu.at[d, r.location] if d in gu.index else np.nan)
    df["gf"] = gf; df = df.dropna(subset=["gf"]); edges = df[df.train].gf.quantile([0.25, 0.5, 0.75]).values; df["phase"] = np.digitize(df.gf, edges); return df
COV = covid_panel()
FLU_old, FLU_new = gF['A_old'].copy(), gF['A_new'].copy()
FLU = pd.concat([FLU_old.assign(train=FLU_old.train), FLU_new.assign(train=False)])          # schedule trained on 2021-22 season only? no: FS-D used all of 2022-23 -> use old repo as train for the new hub
panels = {"COVID cases": (COV, 4, COV.train), "flu hosp": (FLU, 3, FLU.forecast_date < "2023-08-01")}

from trackers import run_trackers
def swing(d, col): p = d.groupby("phase")[col].mean().reindex(range(4)).values; return np.ptp(p), 1 - d[col].mean(), p

res = {}
for name, (df, H, train) in panels.items():
    df = df.copy(); df["train"] = train.values if hasattr(train, "values") else train
    for h in (1, H):
        te_mask = ~df.train
        base = df[(df.h == h) & te_mask]; sw0, cov0, p0 = swing(base, "miss95")
        line = {"published": (sw0, cov0)}
        for mode in ("P", "PI", "ARD"):
            best = None
            for eta in (0.02, 0.05, 0.1):
                d = run_trackers(df, h, eta, mode=mode); d = d[~d.train]; sw, cov, _ = swing(d, "miss_tr")
                if best is None or sw < best[0]: best = (sw, cov, eta)
            line[mode] = best
        m = learn(df[(df.h == h) & df.train]); d = apply(df[(df.h == h) & te_mask], m); sws, covs, _ = swing(d, "miss_adj"); line["schedule"] = (sws, covs)
        best = None
        for eta in (0.02, 0.05, 0.1):
            d = run_trackers(df, h, eta, mode="P", base_mult=m); d = d[~d.train]; sw, cov, _ = swing(d, "miss_tr")
            if best is None or sw < best[0]: best = (sw, cov, eta)
        line["schedule+P"] = best; res[(name, h)] = line
        print(f"{name} h={h} (test n={len(base)}): published swing {sw0*100:.1f} cov {cov0*100:.1f}% | " + " | ".join(f"{k}: swing {v[0]*100:.1f} ({(1-v[0]/sw0)*100:+.0f}%) cov {v[1]*100:.1f}%" + (f" eta={v[2]}" if len(v) > 2 else "") for k, v in line.items() if k != "published"))

def red(name, h, k): return 1 - res[(name, h)][k][0]/res[(name, h)]["published"][0]
long = [("COVID cases", 4), ("flu hosp", 3)]
cp1 = all(abs(res[c]["P"][1] - 0.95) <= 0.03 and red(*c, "P") < 0.5 for c in long)
cp2 = all(abs(res[c]["PI"][0] - res[c]["P"][0]) < 0.10 for c in long)
cp3 = all(red(n, h, "schedule") > max(red(n, h, "P"), red(n, h, "PI")) for n, H in (("COVID cases", 4), ("flu hosp", 3)) for h in (1, H))
cp4 = all(red(*c, "schedule+P") >= red(*c, "schedule") - 0.10 and abs(res[c]["schedule+P"][1] - 0.95) < abs(res[c]["schedule"][1] - 0.95) for c in long)
print(f"CP-1 {'PASS' if cp1 else 'KILL'}  CP-2 {'PASS' if cp2 else 'KILL'}  CP-3 {'PASS' if cp3 else 'KILL'}  CP-4 {'PASS' if cp4 else 'KILL'}")
