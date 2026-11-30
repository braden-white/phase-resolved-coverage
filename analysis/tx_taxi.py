"""TX: taxi re-run with train/test split, hour-of-day schedule, matched coverage. Pre-registered TX-1..4."""
import os as _os; HERE = _os.path.dirname(_os.path.abspath(__file__)); DATA = _os.environ.get('PRC_DATA', _os.path.join(HERE, '..', 'data-external'))
import numpy as np
Y = np.load(_os.path.join(HERE, '..', 'data', 'taxi_hourly_top60.npy'))            # 60 zones x 8760 hours, 2023, hour 0 = Jan 1 00:00 (Sunday)
L = np.log1p(Y); E = L[:, 168:] - L[:, :-168]; Z, T = E.shape; t0 = 168        # absolute hour of E column j is j + 168
hour = (np.arange(T) + t0) % 24; dow = ((np.arange(T) + t0)//24) % 7; blk = hour//3
train = (np.arange(T) + t0) < 24*181                                            # Jan-Jun (181 days)
alpha, eta = 0.10, 0.1
def tracker(E, mult=None):
    """pooled online tracker on |e| > w*mult[blk]; returns effective width per hour."""
    w = np.full(T, np.nan); w[0] = np.quantile(np.abs(E[:, :168]).ravel(), 1-alpha)
    for t in range(T-1):
        m = 1.0 if mult is None else mult[blk[t]]; miss = (np.abs(E[:, t]) > w[t]*m).mean(); w[t+1] = w[t]*(1 + eta*(miss - alpha))
    return w*(1 if mult is None else mult[blk])
def stats(wid, mask):
    miss = np.abs(E[:, mask]) > wid[mask]; b = blk[mask]; d = dow[mask]
    pb = np.array([miss[:, b == k].mean() for k in range(8)]); pd_ = np.array([miss[:, d == k].mean() for k in range(7)])
    return 1 - miss.mean(), pb, pd_
def matched(wid, mask):
    need = (np.abs(E[:, mask])/wid[mask]).ravel(); kappa = np.quantile(need, 1-alpha); miss = np.abs(E[:, mask]) > wid[mask]*kappa
    b = blk[mask]; pb = np.array([miss[:, b == k].mean() for k in range(8)]); return np.ptp(pb), kappa
test = ~train
w_tr = tracker(E); cov, pb, pd_ = stats(w_tr, test)
print(f"tracker alone, test half: coverage {cov*100:.1f}%, by 3h block " + " ".join(f"{v*100:4.1f}" for v in pb) + f" | ratio {pb.max()/pb.min():.2f}x, swing {np.ptp(pb)*100:.1f} pts | dow ratio {pd_.max()/pd_.min():.2f}x")
tx1 = abs(cov - 0.9) <= 0.02 and pb.max()/pb.min() >= 3
# schedule learned on train: per-block 90% quantile of |e|/w_tracker over the train period
mult = np.array([np.quantile((np.abs(E[:, train & (blk == k)])/w_tr[train & (blk == k)]).ravel(), 1-alpha) for k in range(8)])
print(f"per-block multipliers (train): {np.round(mult, 2)}")
w_st = tracker(E, mult); cov2, pb2, pd2 = stats(w_st, test)
print(f"schedule+tracker, test half: coverage {cov2*100:.1f}%, by block " + " ".join(f"{v*100:4.1f}" for v in pb2) + f" | ratio {pb2.max()/pb2.min():.2f}x, swing {np.ptp(pb2)*100:.1f} pts | dow ratio {pd2.max()/pd2.min():.2f}x")
w_fixed = np.full(T, np.quantile(np.abs(E[:, train]).ravel(), 1-alpha))*mult[blk]; cov3, pb3, pd3 = stats(w_fixed, test)
print(f"pure schedule (fixed train width x block mult), test: coverage {cov3*100:.1f}%, ratio {pb3.max()/pb3.min():.2f}x, swing {np.ptp(pb3)*100:.1f} pts")
tx2 = abs(cov2 - 0.9) <= 0.02 and pb2.max()/pb2.min() <= 1.5
s_tr, k1 = matched(w_tr, test); s_st, k2 = matched(w_st, test); s_fx, k3 = matched(w_fixed, test)
print(f"matched 90% coverage: tracker swing {s_tr*100:.1f} pts (x{k1:.2f}); schedule+tracker {s_st*100:.1f} (x{k2:.2f}); pure schedule {s_fx*100:.1f} (x{k3:.2f})")
tx3 = s_st <= s_tr/3
tx4 = abs(pd2.max()/pd2.min() - pd_.max()/pd_.min()) < 0.3
print(f"TX-1 {'PASS' if tx1 else 'KILL'}  TX-2 {'PASS' if tx2 else 'KILL'}  TX-3 {'PASS' if tx3 else 'KILL'}  TX-4 {'PASS' if tx4 else 'KILL'}")
