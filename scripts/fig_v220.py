#!/usr/bin/env python3
"""v220 figure: reads artifacts/transfer_v220_scored/scored_v220.json (+ shuffle values recomputed). Writes figures/v220/fig_v220.{pdf,png} and one CSV per panel.
Usage: python3 fig_v220.py SCORED_JSON OUT_DIR"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
sys.path.insert(0, str(Path(__file__).parent)); import tasks_v220 as TK, score_transfer_v220 as SC
plt.rcParams.update({'font.family': ['Arial', 'Liberation Sans', 'DejaVu Sans'], 'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8})
R = json.loads(Path(sys.argv[1]).read_text()); out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True)
T3 = R['T3']; classes = {t: TK.T[t]['cls'] for t in T3}; order = sorted(T3, key=lambda t: (['driver', 'epigenetic', 'expression'].index(classes[t]), t))
COL = {'late_equal': '#8c8c8c', 'enet_concat': '#d95f02', 'xgboost': '#7570b3', 'mrna_only_lr': '#1b9e77', 'l2_concat': '#e7298a'}
fig = plt.figure(figsize=(11, 8.2)); gs = fig.add_gridspec(2, 2, hspace=0.55, wspace=0.28)
# a: outside score per task
ax = fig.add_subplot(gs[0, 0]); rows = []
for i, t in enumerate(order):
    for j, r in enumerate(TK.ROWS):
        v = R['tasks'][t]['f1'][r]; mapped = TK.MAP[classes[t]] == r
        ax.scatter(i + (j - 2) * 0.13, v, s=34 if mapped else 16, color=COL[r], edgecolor='k' if mapped else 'none', linewidth=1.0, zorder=3)
        rows.append({'task': t, 'class': classes[t], 'row': TK.ROWNAME[r], 'macro_f1_outside': v, 'macro_f1_tcga': R['tasks'][t]['tcga'][r], 'mapped_row': mapped})
[ax.scatter([], [], s=16, color=COL[r], label=TK.ROWNAME[r]) for r in TK.ROWS]; ax.set_xticks(range(len(order))); ax.set_xticklabels([t.replace('x_', '') for t in order], rotation=60, ha='right'); ax.set_ylabel('Outside macro-F1 (ringed dot: row named by the class)'); ax.set_title('Outside-cohort score per task'); ax.legend(ncol=5, loc='upper center', bbox_to_anchor=(0.5, 1.0), frameon=False, columnspacing=0.8, handletextpad=0.2)
ax.set_ylim(top=ax.get_ylim()[1] + 0.08); ax.text(-0.17, 1.05, 'a', transform=ax.transAxes, fontsize=13, fontweight='bold')
pd.DataFrame(rows).to_csv(out / 'panel_a.csv', index=False)
# b: shuffle histogram
ax = fig.add_subplot(gs[0, 1]); reg = {t: np.array([R['regret'][t][r] for r in TK.ROWS]) for t in T3}; rowidx = {c: TK.ROWS.index(m) for c, m in TK.MAP.items()}
e = SC.exact_test(reg, classes, rowidx); ax.hist(e['vals'], bins=40, color='#bdbdbd'); ax.axvline(e['T'], color='#d95f02', lw=2)
ax.set_xlabel('Mean regret of the named row'); ax.set_ylabel('Class shuffles (n = %d)' % e['n_shuffles']); ax.set_title('Observed regret and shuffled classes')
ax.text(0.97, 0.9, 'observed %.4f\nshuffled mean %.4f\np = %.4f' % (e['T'], e['mean_shuffled'], e['p']), transform=ax.transAxes, ha='right', va='top'); ax.text(-0.17, 1.05, 'b', transform=ax.transAxes, fontsize=13, fontweight='bold')
pd.DataFrame({'shuffled_mean_regret': e['vals']}).to_csv(out / 'panel_b.csv', index=False)
# c: share of TCGA score kept
ax = fig.add_subplot(gs[1, 0]); rows = []
for j, r in enumerate(TK.ROWS):
    ratios = [R['tasks'][t]['f1'][r] / R['tasks'][t]['tcga'][r] for t in T3]; m, se = np.mean(ratios), np.std(ratios, ddof=1) / np.sqrt(len(ratios))
    ax.bar(j, m, yerr=se, color=COL[r], capsize=3); ax.scatter(np.full(len(ratios), j) + np.linspace(-0.15, 0.15, len(ratios)), ratios, s=8, color='k', zorder=3)
    rows.append({'row': TK.ROWNAME[r], 'mean_share_kept': m, 'se': se, **{t: v for t, v in zip(T3, ratios)}})
t1 = [(t, v['outside'] / v['tcga'], v['platform']) for t, v in R['S3'].items()]
for k, (t, rt, pl) in enumerate(t1): ax.scatter(5.6 + (k % 3) * 0.12, rt, s=14, marker='o' if pl == 'rnaseq' else '^', color=COL['mrna_only_lr'], edgecolor='k', zorder=3)
ax.set_xticks(list(range(5)) + [5.7]); ax.set_xticklabels([TK.ROWNAME[r] for r in TK.ROWS] + ['MRNA\nT1'], ); ax.set_ylabel('Outside score / TCGA score'); ax.axhline(1, color='k', lw=0.6, ls=':')
ax.set_title('Share of the TCGA score kept (bars: T3 mean and SE)'); ax.text(-0.17, 1.05, 'c', transform=ax.transAxes, fontsize=13, fontweight='bold')
pd.DataFrame(rows + [{'row': 'MRNA T1 ' + t, 'mean_share_kept': rt, 'platform': pl} for t, rt, pl in t1]).to_csv(out / 'panel_c.csv', index=False)
# d: mRNA vs LE tie
ax = fig.add_subplot(gs[1, 1]); rows = []
for t in order:
    a = R['tasks'][t]['tcga']['mrna_only_lr'] - R['tasks'][t]['tcga']['late_equal']; b = R['tasks'][t]['f1']['mrna_only_lr'] - R['tasks'][t]['f1']['late_equal']
    ax.scatter(a, b, s=26, color={'driver': '#d95f02', 'epigenetic': '#e7298a', 'expression': '#1b9e77'}[classes[t]]); rows.append({'task': t, 'class': classes[t], 'mrna_minus_le_tcga': a, 'mrna_minus_le_outside': b})
lim = max(0.1, max(abs(np.array([[r['mrna_minus_le_tcga'], r['mrna_minus_le_outside']] for r in rows])).flatten()) * 1.1); ax.plot([-lim, lim], [-lim, lim], 'k:', lw=0.6); ax.axhline(0, color='k', lw=0.4); ax.axvline(0, color='k', lw=0.4)
ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_xlabel('MRNA minus LE in TCGA (macro-F1)'); ax.set_ylabel('MRNA minus LE outside (macro-F1)'); ax.set_title('Does the mRNA-only tie travel?')
for c, col in {'driver': '#d95f02', 'epigenetic': '#e7298a', 'expression': '#1b9e77'}.items(): ax.scatter([], [], color=col, label=c, s=20)
ax.legend(frameon=False, loc='lower right'); ax.text(-0.17, 1.05, 'd', transform=ax.transAxes, fontsize=13, fontweight='bold')
pd.DataFrame(rows).to_csv(out / 'panel_d.csv', index=False)
fig.savefig(out / 'fig_v220.pdf', bbox_inches='tight'); fig.savefig(out / 'fig_v220.png', dpi=200, bbox_inches='tight'); print('wrote', out)
