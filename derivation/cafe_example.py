"""The filter law in a cafe. A manager sets tomorrow's batch from today's result; the town has a weekly rhythm and a seasonal one.
Produces figures/cafe_filter_law.png: (1) the transfer |H_p| with the two rhythms marked, (2) the manager's leftovers by day of week,
(3) the same with a weekday schedule added. Run: python3 cafe_example.py [update_rate]   (default 0.3 per day)."""
import sys, os, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
a = float(sys.argv[1]) if len(sys.argv) > 1 else 0.3
rng = np.random.default_rng(0); days = 365*3; t = np.arange(days)
demand = 100*(1 + 0.5*np.cos(2*np.pi*(t % 7 - 5)/7)) * (1 + 0.25*np.cos(2*np.pi*(t - 200)/365)) * (1 + 0.08*rng.standard_normal(days))
def run(schedule=None):
    plan = np.full(days, 100.0); err = np.zeros(days)
    for i in range(days - 1):
        m = 1.0 if schedule is None else schedule[(i+1) % 7]
        err[i] = demand[i] - plan[i]
        base = plan[i] if schedule is None else plan[i]/schedule[i % 7]            # track the level, not the scheduled amount
        plan[i+1] = (base + a*(demand[i]/(1.0 if schedule is None else schedule[i % 7]) - base)) * m
    err[-1] = demand[-1] - plan[-1]; return plan, err
plan0, err0 = run()
sched = np.array([np.mean(demand[:365][(t[:365] % 7) == k]) for k in range(7)]); sched = sched/sched.mean()                 # weekday shape learned from year 1 only
plan1, err1 = run(sched)
w = np.logspace(-2.5, 0.5, 300); Hp = np.abs((np.exp(1j*w) - 1)/(np.exp(1j*w) - (1 - a)))
fig, ax = plt.subplots(1, 3, figsize=(12, 3.4)); plt.rcParams.update({'axes.spines.top': False, 'axes.spines.right': False})
ax[0].semilogx(w, Hp, color='#2b5fd9'); ax[0].axvline(a, ls='--', color='k', lw=0.8); ax[0].text(a*1.1, 0.1, f'update rate a={a}/day', fontsize=8)
for per, name in ((7, 'weekly'), (30, 'monthly'), (365, 'yearly')):
    ww = 2*np.pi/per; ax[0].plot(ww, np.abs((np.exp(1j*ww) - 1)/(np.exp(1j*ww) - (1 - a))), 'o', color='#c2410c'); ax[0].text(ww*1.1, np.abs((np.exp(1j*ww)-1)/(np.exp(1j*ww)-(1-a)))-0.07, f'{name}: {100*np.abs((np.exp(1j*ww)-1)/(np.exp(1j*ww)-(1-a))):.0f}% leaks', fontsize=8)
ax[0].set_xlabel('cycle speed (rad/day)'); ax[0].set_ylabel('fraction of the cycle that leaks'); ax[0].set_title('1. The filter: slow rhythms absorbed, fast ones leak\n(above 100%: the one-day lead amplifies the cycle)', fontsize=9)
dw = ['Mon','Tue','Wed','Thu','Fri','Sat','Sun']; shift = lambda k: (k + 3) % 7   # t=0 is a Thursday in this toy; relabel for display only
for axk, err, title in ((ax[1], err0, '2. Manager alone: leftovers by weekday (same yearly mean)'), (ax[2], err1, '3. Weekday schedule + manager: the rhythm is gone')):
    by = [np.mean(err[365:][(t[365:] % 7) == k]) for k in range(7)]
    axk.bar(range(7), by, color='#c2410c' if axk is ax[1] else '#1f7a3a'); axk.set_xticks(range(7)); axk.set_xticklabels(dw); axk.axhline(0, color='k', lw=0.8)
    axk.set_ylabel('demand minus plan (pastries)'); axk.set_title(title, fontsize=9.5); axk.text(0.02, 0.9, f'yearly mean error {np.mean(err[365:]):+.1f}', transform=axk.transAxes, fontsize=8)
plt.tight_layout(); out = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'figures', 'cafe_filter_law.png'); plt.savefig(out, dpi=150, bbox_inches='tight')
print(f"update rate {a}/day (plan set one day ahead, so this is |H_1|): weekly leak {100*np.abs((np.exp(2j*np.pi/7)-1)/(np.exp(2j*np.pi/7)-(1-a))):.0f}%, yearly leak {100*np.abs((np.exp(2j*np.pi/365)-1)/(np.exp(2j*np.pi/365)-(1-a))):.0f}%")
print(f"weekday swing of the error: manager alone {np.ptp([np.mean(err0[365:][(t[365:]%7)==k]) for k in range(7)]):.1f}, with schedule {np.ptp([np.mean(err1[365:][(t[365:]%7)==k]) for k in range(7)]):.1f}; saved {out}")
