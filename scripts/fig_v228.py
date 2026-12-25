#!/usr/bin/env python3
"""v228 figure (Arial). Reads the CSVs written by score_v228.py in figures/v228 and the scores json. Panels: a tie ratio by size (pair B, real labels), b corrected gain by planted share u, c u* per layer.
Each panel's numbers are in its own CSV next to the figure:
a real_tost_pair_B.csv, b planted_gain_by_u.csv, c u_star.csv (bars: u*, whiskers: 90 percent bootstrap interval). Usage: fig_v228.py ROOT"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = Path(sys.argv[1]); F = R / 'figures/v228'; plt.rcParams['font.family'] = 'Arial'; plt.rcParams['font.size'] = 8
S = json.loads((R / 'docs/v228/scores_v228.json').read_text()); D = float(np.log(1 / 0.95))
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6)); fig.subplots_adjust(wspace=0.75, bottom=0.2)
t = pd.read_csv(F / 'real_tost_pair_B.csv'); x = np.arange(len(t))
ax[0].errorbar(x, t.ratio, yerr=[t.ratio - t.lo90, t.hi90 - t.ratio], fmt='o', color='#1f4e79', capsize=3); ax[0].axhspan(0.95, 1 / 0.95, color='#cccccc', alpha=0.5, lw=0); ax[0].axhline(1, color='k', lw=0.5)
ax[0].set_xticks(x); ax[0].set_xticklabels([f'{s:,}' for s in t['size']]); ax[0].set_xlabel('Training patients'); ax[0].set_ylabel('INT_M / INT (90% interval)'); ax[0].set_title('Real labels')
c = pd.read_csv(F / 'planted_gain_by_u.csv'); cols = {'meth': '#1f4e79', 'mirna': '#c55a11', 'rppa': '#548235'}; names = {'meth': 'Methylation', 'mirna': 'miRNA', 'rppa': 'RPPA'}
for l, g in c.groupby('layer'):
    g = g.sort_values('u'); ax[1].plot(g.u, g.gB_c.fillna(0), 'o-', color=cols[l], label=names[l], ms=3)
ax[1].axhline(D, color='k', ls='--', lw=0.6); ax[1].set_xlabel('Planted layer-only share u'); ax[1].set_ylabel('Corrected gain (log)'); ax[1].set_title('Planted labels'); ax[1].legend(frameon=False, fontsize=7)
u = pd.read_csv(F / 'u_star.csv'); y = np.arange(len(u)); ax[2].barh(y, u.u_star.fillna(0), xerr=[u.u_star - u.lo, u.hi - u.u_star], capsize=3, color=[cols[l] for l in u.layer])
ax[2].set_yticks(y); ax[2].set_yticklabels([names[l] for l in u.layer]); ax[2].set_xlim(0, 1); ax[2].set_xlabel('u* (gain reaches 5%)'); ax[2].set_title('Frontier'); ax[2].invert_yaxis()
for a, L_ in zip(ax, 'abc'): a.text(-0.25, 1.08, L_, transform=a.transAxes, fontweight='bold', fontsize=10)
fig.savefig(F / 'v228_main.png', dpi=300); print('saved')
