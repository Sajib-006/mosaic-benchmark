#!/usr/bin/env python3
"""v219 figures: (a) A4 cell scores by mechanism and strength, (b) map win per cell, (c) NSD1 rows. CSV behind each panel in figures/v219/. Arial."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib import rcParams
rcParams['font.family'] = 'Arial'; rcParams['font.size'] = 9; rcParams['axes.spines.top'] = False; rcParams['axes.spines.right'] = False
ROOT = Path(__file__).resolve().parent.parent; D = ROOT / 'docs/mech_v219'; O = ROOT / 'figures/v219'; O.mkdir(parents=True, exist_ok=True)
ROWS = ['LE', 'ENET', 'XGB', 'MRNA', 'L2C']; COL = {'LE': '#999999', 'ENET': '#1b9e77', 'XGB': '#d95f02', 'MRNA': '#7570b3', 'L2C': '#e7298a'}
MECH = ['driver', 'epigenetic', 'program']; MAP = {'driver': 'ENET', 'epigenetic': 'L2C', 'program': 'MRNA'}
c = pd.read_csv(D / 'a4_cells_v219.csv'); n = pd.read_csv(D / 'nsd1_check_v219.csv')
fig = plt.figure(figsize=(7.4, 6.6)); gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], hspace=0.5, wspace=0.35)
rows_a = []
for i, m in enumerate(MECH):
    ax = fig.add_subplot(gs[0, i]); d = c[c.mech == m].groupby('auc')[ROWS].mean()
    for r in ROWS:
        ax.plot(d.index, d[r], marker='o', ms=3, lw=1.4 if r == MAP[m] else 1, color=COL[r], label=r, zorder=3 if r == MAP[m] else 2, ls='-' if r == MAP[m] else '--')
        for a, v in d[r].items(): rows_a.append({'mech': m, 'auc': a, 'row': r, 'mean_macro_f1_over_cohorts': v})
    ax.axhline(0.5, color='k', lw=0.5, alpha=0.4); ax.set_title(f'{chr(97 + i)}  {m} (map: {MAP[m]})', fontsize=9, loc='left'); ax.set_xlabel('Oracle AUC of the plant'); ax.set_ylim(0.4, 1.02); ax.set_xticks([0.7, 0.8, 0.9, 0.97])
    if i == 0: ax.set_ylabel('Macro-F1 (mean of 3 cohorts)'); ax.legend(frameon=False, fontsize=7, ncol=2, loc='upper left')
pd.DataFrame(rows_a).to_csv(O / 'panel_abc_f1_by_mech_strength.csv', index=False)
ax = fig.add_subplot(gs[1, 0:2]); big = c[c.auc >= 0.80]; tab = []
for m in MECH:
    for r in ROWS: tab.append({'mech': m, 'row': r, 'best_in_cells': int((big[big.mech == m].best_row == r).sum()), 'cells': int((big.mech == m).sum())})
t = pd.DataFrame(tab); t.to_csv(O / 'panel_d_best_row_counts.csv', index=False); w = 0.15
for k, r in enumerate(ROWS): ax.bar(np.arange(3) + (k - 2) * w, [t[(t.mech == m) & (t.row == r)].best_in_cells.iloc[0] for m in MECH], w, color=COL[r], label=r)
ax.set_xticks(range(3)); ax.set_xticklabels([f'{m}\nmap {MAP[m]}:\n{int(big[(big.mech == m)].win.sum())} of 9 wins' for m in MECH]); ax.set_ylabel('Cells where the row is best\n(AUC 0.80 or more)'); ax.set_title('d  Best row per cell', fontsize=9, loc='left')
ax = fig.add_subplot(gs[1, 2]); n2 = n.set_index('row').loc[ROWS]; ax.bar(range(5), n2.mean_macro_f1, yerr=n2['sem'].to_numpy(), color=[COL[r] for r in ROWS], capsize=2); ax.set_xticks(range(5)); ax.set_xticklabels(ROWS, rotation=45); ax.set_ylim(0.7, 0.92); ax.set_ylabel('Macro-F1 (mean, SE)'); ax.set_title('e  NSD1, 228 patients', fontsize=9, loc='left')
n2.reset_index().to_csv(O / 'panel_e_nsd1_rows.csv', index=False)
fig.savefig(O / 'fig_v219.png', dpi=300, bbox_inches='tight'); fig.savefig(O / 'fig_v219.pdf', bbox_inches='tight'); print('ok')
