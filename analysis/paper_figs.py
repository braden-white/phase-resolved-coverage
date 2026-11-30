"""Figures for the forcing-half paper draft."""
import os as _os; HERE = _os.path.dirname(_os.path.abspath(__file__)); DATA = _os.environ.get('PRC_DATA', _os.path.join(HERE, '..', 'data-external'))
import runpy, io, contextlib, numpy as np, pandas as pd, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'figure.dpi': 160, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlesize': 9.5, 'axes.labelsize': 8.5, 'legend.fontsize': 7.5, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'font.family': 'serif'})
BLUE, ORANGE, GREEN, GREY, LBLUE = '#2b5fd9', '#c2410c', '#1f7a3a', '#8a847a', '#9db1ea'
OUT = _os.path.join(HERE, '..', 'paper', 'figs'); _os.makedirs(OUT, exist_ok=True)
with contextlib.redirect_stdout(io.StringIO()):
    gL = runpy.run_path(_os.path.join(HERE, 'l_fit.py')); gF = runpy.run_path(_os.path.join(HERE, 'fs_flu.py'))
targets, fit, H = gL['targets'], gL['fit'], gL['H']
PH = ['strong\ndecline', 'mild\ndecline', 'mild\ngrowth', 'strong\ngrowth']
# --- F2: miss by phase x horizon, three targets (causal phase) ---
gC = gL['gC']; causal = gL['causal']
panels = {"COVID-19 cases": causal(gC['A']['case'], gC['truth']['case'])[0], "COVID-19 deaths": causal(gC['A']['death'], gC['truth']['death'])[0], "Influenza hospitalizations": gF['A_old']}
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.1), sharey=True)
for a, (name, df) in zip(ax, panels.items()):
    for h, c in zip((1, 2, 3, 4), (BLUE, '#5b7fe0', '#8ea2e8', ORANGE)):
        p = df[df.h == h].groupby('phase').miss95.mean().reindex(range(4)).values*100; a.plot(p, 'o-', color=c, label=f'{h} wk ahead', ms=4)
    a.set_xticks(range(4)); a.set_xticklabels(PH); a.axhline(5, color='k', ls='--', lw=0.7); a.set_title(name)
ax[0].set_ylabel('95% intervals missed (%)'); ax[0].legend(); plt.tight_layout(); plt.savefig(f'{OUT}/f2_horns.pdf', bbox_inches='tight'); plt.close()
# --- F3: swing vs h with fitted |H_h| ---
fig, ax = plt.subplots(1, 3, figsize=(10.5, 2.9))
for a, (name, (sw, w, l0)) in zip(ax, targets.items()):
    af, K, r2 = fit(sw, w); hh = np.linspace(0.5, 4.5, 50); a.plot((1, 2, 3, 4), sw*100, 'o', color=ORANGE, ms=6, label='observed swing')
    a.plot(hh, [K*H(h, w, af)*100 for h in hh], '-', color=BLUE, label=f'$K|H_h|$, a={af:.2f}/wk, $R^2$={r2:.2f}'); a.set_xticks((1, 2, 3, 4)); a.set_xlabel('horizon h (weeks)'); a.set_title(f'{name}: cycle period {4*l0} wk'); a.legend(loc='lower right')
ax[0].set_ylabel('phase swing of miss rate (pts)'); plt.tight_layout(); plt.savefig(f'{OUT}/f3_horizon.pdf', bbox_inches='tight'); plt.close()
# --- F4: schedule transfer (flu, new hub, h=1 and h=3) ---
A_new, learn, apply, A_old = gF['A_new'], gF['learn'], gF['apply'], gF['A_old']
fig, ax = plt.subplots(1, 2, figsize=(10.5, 3.2), sharey=True)
for a, h in zip(ax, (1, 3)):
    m = learn(A_old[A_old.h == h])
    for s, c in zip(('2023-24', '2024-25', '2025-26'), (BLUE, ORANGE, GREEN)):
        te = apply(A_new[(A_new.h == h) & (A_new.season == s)], m); pr = lambda col: te.groupby('phase')[col].mean().reindex(range(4)).values*100
        a.plot(pr('miss95'), 'o--', color=c, alpha=0.5, ms=4, label=f'{s}, as published'); a.plot(pr('miss_adj'), 's-', color=c, ms=4, label=f'{s}, scheduled widths')
    a.set_xticks(range(4)); a.set_xticklabels(PH); a.axhline(5, color='k', ls='--', lw=0.7); a.set_title(f'Influenza, {h} wk ahead: multipliers learned on 2022-23 only')
ax[0].set_ylabel('95% intervals missed (%)'); ax[1].legend(ncol=1); plt.tight_layout(); plt.savefig(f'{OUT}/f4_transfer.pdf', bbox_inches='tight'); plt.close()
# --- F5: matched coverage bars (numbers from cp_post.out) ---
cells = ['COVID cases\n1 wk', 'COVID cases\n4 wk', 'Influenza\n1 wk', 'Influenza\n3 wk']
vals = {'as published': [7.8, 8.5, 14.9, 13.4], 'P tracker': [6.7, 8.2, 15.1, 13.9], 'PI tracker': [6.9, 8.4, 15.0, 13.8], 'AR scorecaster': [6.3, 3.6, 13.8, 13.4], 'phase schedule': [6.0, 1.3, 6.8, 5.6]}
fig, a = plt.subplots(figsize=(8.5, 3.0)); x = np.arange(4); wd = 0.16
for i, ((k, v), c) in enumerate(zip(vals.items(), (GREY, LBLUE, BLUE, '#d9915f', ORANGE))): a.bar(x + (i-2)*wd, v, wd, color=c, label=k)
a.set_xticks(x); a.set_xticklabels(cells); a.set_ylabel('phase swing at matched 95% coverage (pts)'); a.legend(ncol=5, fontsize=7, loc='upper left'); a.set_ylim(0, 19)
plt.tight_layout(); plt.savefig(f'{OUT}/f5_matched.pdf', bbox_inches='tight'); plt.close()
# --- F6: taxi (numbers from tx_taxi.out) ---
blocks = ['00-03', '03-06', '06-09', '09-12', '12-15', '15-18', '18-21', '21-24']
tr = [20.0, 18.5, 10.8, 5.3, 4.9, 5.4, 6.3, 10.0]; st = [8.2, 8.4, 11.6, 11.5, 11.0, 10.9, 10.2, 9.3]
fig, a = plt.subplots(figsize=(6.5, 2.8)); a.plot(tr, 'o-', color=ORANGE, label='tracker alone (89.8% coverage)'); a.plot(st, 's-', color=GREEN, label='hour-of-day schedule + tracker (89.9%)')
a.axhline(10, color='k', ls='--', lw=0.7); a.set_xticks(range(8)); a.set_xticklabels(blocks); a.set_ylabel('90% bands missed (%)'); a.set_xlabel('hour of day'); a.legend(); a.set_title('NYC taxi demand, Jul-Dec 2023, 60 zones; schedule learned on Jan-Jun')
plt.tight_layout(); plt.savefig(f'{OUT}/f6_taxi.pdf', bbox_inches='tight'); plt.close(); print('figs saved')
