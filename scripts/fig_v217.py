#!/usr/bin/env python3
"""v217 figure: (a) per-task regret of the mapped row vs the expected regret under shuffled classes, (b) win matrix by class, (c) null distribution. Reads stored scores only."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ROWS = ['LE', 'ENET', 'XGB', 'MRNA', 'L2C']; CLS = ['driver', 'epigenetic', 'expression']; SEED = 2026
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
MAP = json.loads(Path(sys.argv[3]).read_text())['map']; T = pd.read_csv(sys.argv[2]).set_index('task')
tasks = list(T.index); cls = list(T['class']); circ = [bool(x) for x in T['circular']]
Rg = T[ROWS].max(1).values[:, None] - T[ROWS].values
mapped = np.array([Rg[i, ROWS.index(MAP[c])] for i, c in enumerate(cls)])
share = {c: cls.count(c) / len(cls) for c in CLS}
null_t = np.array([sum(share[c2] * Rg[i, ROWS.index(MAP[c2])] for c2 in CLS) for i in range(len(tasks))])
a = pd.DataFrame({'task': tasks, 'class': cls, 'circular': circ, 'map_row': [MAP[c] for c in cls], 'regret_mapped': mapped, 'regret_expected_under_shuffled_classes': null_t})
a.to_csv(OUT / 'panel_a_per_task_regret.csv', index=False)
win = pd.DataFrame({c: {r: float(np.mean([Rg[i, ROWS.index(r)] <= 0.005 for i in range(len(tasks)) if cls[i] == c])) for r in ROWS} for c in CLS}).T
win.to_csv(OUT / 'panel_b_win_share.csv')
ci = {c: i for i, c in enumerate(CLS)}; ridx = np.array([ci[c] for c in cls]); col = np.array([ROWS.index(MAP[c]) for c in CLS]); R3 = Rg[:, col]; obs = float(mapped.mean())
rng = np.random.default_rng(SEED); sh = np.array([R3[np.arange(len(cls)), rng.permutation(ridx)].mean() for _ in range(100000)]); p = (1 + int((sh <= obs + 1e-12).sum())) / 100001; sh = sh[:20000]
pd.DataFrame({'null_mean_regret_first_20000': sh}).to_csv(OUT / 'panel_c_null_20000.csv', index=False); pd.DataFrame({'observed': [obs], 'p': [p]}).to_csv(OUT / 'panel_c_observed.csv', index=False)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False})
fig = plt.figure(figsize=(7.2, 5.6)); gs = fig.add_gridspec(2, 2, height_ratios=[1.25, 1], hspace=0.9, wspace=0.35)
ax = fig.add_subplot(gs[0, :]); x = np.arange(len(tasks)); colr = {'driver': '#0072B2', 'epigenetic': '#D55E00', 'expression': '#009E73'}
ax.bar(x - 0.2, mapped, 0.4, color=[colr[c] for c in cls], label=None); ax.bar(x + 0.2, null_t, 0.4, color='#bbbbbb')
for i, c in enumerate(circ):
    if c: ax.text(i - 0.2, mapped[i] + 0.002, '*', ha='center', fontsize=9)
ax.set_xticks(x); ax.set_xticklabels([t[2:] for t in tasks], rotation=60, ha='right', rotation_mode='anchor', fontsize=7); ax.set_ylabel('Regret (macro-F1)')
ax.set_title('Regret of the row chosen by the label class', loc='left', fontsize=10); ax.set_ylim(0, 0.135); ax.text(0.99, 0.80, '* methylation or mRNA cluster label (circular)', transform=ax.transAxes, ha='right', fontsize=7)
for c in CLS: ax.bar([0], [0], color=colr[c], label=f'{c} (map: {MAP[c]})')
ax.bar([0], [0], color='#bbbbbb', label='shuffled classes (expected)')
ax.legend(fontsize=7, frameon=False, ncol=4, loc='upper left')
ax2 = fig.add_subplot(gs[1, 0]); im = ax2.imshow(win.values, cmap='Blues', vmin=0, vmax=1, aspect='auto')
ax2.set_xticks(range(5)); ax2.set_xticklabels(ROWS); ax2.set_yticks(range(3)); ax2.set_yticklabels(CLS)
for i in range(3):
    for j in range(5): ax2.text(j, i, f'{win.values[i, j]:.2f}', ha='center', va='center', fontsize=8, color='white' if win.values[i, j] > 0.6 else 'black')
for i, c in enumerate(CLS): ax2.add_patch(plt.Rectangle((ROWS.index(MAP[c]) - .5, i - .5), 1, 1, fill=False, ec='k', lw=1.5))
ax2.set_title('Share of tasks where the row is best\nor within 0.005 (box = mapped row)', loc='left', fontsize=9)
ax3 = fig.add_subplot(gs[1, 1]); ax3.hist(sh, bins=40, color='#bbbbbb'); ax3.axvline(obs, color='k', lw=1.5); ax3.set_xlabel('Mean regret over the 23 tasks'); ax3.set_ylabel('Shuffles'); ax3.set_title(f'Class shuffles: observed {obs:.4f}, p = {p:.5f}', loc='left', fontsize=9)
for l, a_ in zip('abc', [ax, ax2, ax3]): a_.text(-0.08 if l != 'a' else -0.06, 1.12, l, transform=a_.transAxes, fontsize=13, fontweight='bold')
fig.savefig(OUT / 'fig_v217_mechanism_panel.png', dpi=300, bbox_inches='tight'); fig.savefig(OUT / 'fig_v217_mechanism_panel.pdf', bbox_inches='tight'); print('ok', obs, p)
