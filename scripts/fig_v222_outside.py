#!/usr/bin/env python3
"""v222 analysis 4 figure: reads artifacts/transfer_v222_scored/scored_v222.json. Writes figures/v222_outside/fig_v222_outside.{pdf,png} and one CSV per panel.
Usage: python3 fig_v222_outside.py SCORED_JSON OUT_DIR"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt, matplotlib.ticker
plt.rcParams.update({'font.family': ['Arial', 'Liberation Sans', 'DejaVu Sans'], 'font.size': 9, 'axes.titlesize': 10, 'axes.labelsize': 9, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8})
R = json.loads(Path(sys.argv[1]).read_text()); out = Path(sys.argv[2]); out.mkdir(parents=True, exist_ok=True); S = R['S10']
tasks = sorted(S, key=lambda t: (S[t]['cohort'], t)); cohorts = sorted({S[t]['cohort'] for t in tasks}); pal = dict(zip(cohorts, ['#1b9e77', '#d95f02', '#7570b3', '#e7298a', '#66a61e', '#e6ab02', '#a6761d']))
LO, HI = 0.95, 1 / 0.95
fig = plt.figure(figsize=(12.5, 9.4)); gs = fig.add_gridspec(2, 2, hspace=0.85, wspace=0.75, width_ratios=[1.35, 1])
# a: per task ratio
ax = fig.add_subplot(gs[0, 0]); rows = []; ax.axhspan(LO, HI, color='#e8e8e8', zorder=0); ax.axhline(1, color='k', lw=0.5, ls=':')
for i, t in enumerate(tasks):
    lo, hi = np.exp(S[t]['y_ci95']); r = np.exp(np.log(max(S[t]['f1']['mrna_only_lr'], .01) / max(S[t]['f1']['late_equal'], .01)))
    ax.errorbar(i, r, yerr=[[r - lo], [hi - r]], fmt='o', ms=4, color=pal[S[t]['cohort']], lw=1, capsize=1.5)
    rows.append({'task': t, 'cohort': S[t]['cohort'], 'n_outside': S[t]['n'], 'ratio_mrna_over_le': r, 'ci95_low': lo, 'ci95_high': hi})
ax.set_yscale('log'); ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_yticks([0.8, 0.9, 1, 1.1, 1.25, 1.4]); ax.set_yticklabels(['0.8', '0.9', '1', '1.1', '1.25', '1.4']); ax.set_xticks(range(len(tasks))); ax.set_xticklabels([t[2:] for t in tasks], rotation=75, ha='right', fontsize=7)
ax.set_ylabel('Outside macro-F1, MRNA / LE'); ax.set_title('Ratio per task (95% bootstrap interval; band 0.95 to 1.053)')
for c in cohorts: ax.scatter([], [], color=pal[c], s=14, label=c.replace('cptac3_', ''))
ax.legend(frameon=False, ncol=4, loc='upper center', bbox_to_anchor=(0.5, -0.5)); ax.text(-0.12, 1.06, 'a', transform=ax.transAxes, fontsize=13, fontweight='bold'); pd.DataFrame(rows).to_csv(out / 'panel_a.csv', index=False)
# b: test summary
ax = fig.add_subplot(gs[0, 1]); items = [('Primary (moment matching)', R['primary']), ('Quantile mapping (S4)', R['S4_quantile']), ('Precision weights (S6)', R['S6_precision']), ('Without kidney grade (S9)', R['S9_no_grade']), ('With v220 tasks (S3)', R['S3_pooled_v220'])]
if 'S8' in R: items.append(('TCGA side, same tasks (S8)', R['S8']['tost_tcga']))
rows = []; ax.axvspan(LO, HI, color='#e8e8e8', zorder=0); ax.axvline(1, color='k', lw=0.5, ls=':')
for i, (nm, t) in enumerate(items[::-1]):
    lo, hi = t['ci90_ratio']; ax.errorbar(t['ratio'], i, xerr=[[t['ratio'] - lo], [hi - t['ratio']]], fmt='o', color='#1b9e77' if i == len(items) - 1 else '#555555', capsize=2, ms=5)
    rows.append({'analysis': nm, 'ratio': t['ratio'], 'ci90_low': lo, 'ci90_high': hi, 'tost_p': t['p_tost'], 'n_tasks': t['n'], 'n_cohorts': t['cohorts']})
ax.set_yticks(range(len(items))); ax.set_yticklabels([n for n, _ in items[::-1]]); ax.set_xlabel('Ratio MRNA / LE (90% interval, CR2 by cohort)'); ax.set_title('Equivalence test (band: 0.95 to 1.053)')
ax.text(-0.75, 1.06, 'b', transform=ax.transAxes, fontsize=13, fontweight='bold'); pd.DataFrame(rows).to_csv(out / 'panel_b.csv', index=False)
# c: outside vs TCGA
ax = fig.add_subplot(gs[1, 0]); rows = []
for t in tasks:
    if not S[t]['tcga']: continue
    a = np.log(S[t]['tcga']['mrna_only_lr'] / S[t]['tcga']['late_equal']); b = np.log(max(S[t]['f1']['mrna_only_lr'], .01) / max(S[t]['f1']['late_equal'], .01))
    ax.scatter(np.exp(a), np.exp(b), s=24, color=pal[S[t]['cohort']]); rows.append({'task': t, 'cohort': S[t]['cohort'], 'ratio_tcga': np.exp(a), 'ratio_outside': np.exp(b)})
lim = [0.85, 1.25]; ax.plot(lim, lim, 'k:', lw=0.6); ax.axhspan(LO, HI, color='#e8e8e8', zorder=0); ax.axvspan(LO, HI, color='#e8e8e8', zorder=0); ax.set_xscale('log'); ax.set_yscale('log'); ax.set_xlim(lim); ax.set_ylim(lim)
ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); tk = [0.9, 1, 1.1, 1.2]; ax.set_xticks(tk); ax.set_xticklabels(map(str, tk)); ax.set_yticks(tk); ax.set_yticklabels(map(str, tk))
ax.set_xlabel('MRNA / LE in TCGA (10-fold)'); ax.set_ylabel('MRNA / LE outside'); ax.set_title('Does the tie travel outside TCGA?'); ax.text(-0.12, 1.06, 'c', transform=ax.transAxes, fontsize=13, fontweight='bold'); pd.DataFrame(rows).to_csv(out / 'panel_c.csv', index=False)
# d: share of TCGA score kept
ax = fig.add_subplot(gs[1, 1]); rows = []
if 'S8' in R:
    names = {'late_equal': 'LE', 'enet_concat': 'ENET', 'xgboost': 'XGB', 'mrna_only_lr': 'MRNA', 'l2_concat': 'L2C', 'svm_rbf': 'SVM', 'late_stack': 'STACK', 'best_simple': 'BEST'}
    for j, (r, nm) in enumerate(names.items()):
        v = [S[t]['f1'][r] / S[t]['tcga'][r] for t in tasks if S[t]['tcga']]; m, se = np.mean(v), np.std(v, ddof=1) / np.sqrt(len(v))
        ax.bar(j, m, yerr=se, color='#1b9e77' if r == 'mrna_only_lr' else '#9a9a9a', capsize=3); rows.append({'row': nm, 'mean_share_kept': m, 'se': se, 'n_tasks': len(v)})
    ax.set_xticks(range(len(names))); ax.set_xticklabels(list(names.values()), rotation=45, ha='right'); ax.axhline(1, color='k', lw=0.6, ls=':'); ax.set_ylabel('Outside score / TCGA score'); ax.set_title('Share of the TCGA score kept (mean and SE)')
ax.text(-0.18, 1.06, 'd', transform=ax.transAxes, fontsize=13, fontweight='bold'); pd.DataFrame(rows).to_csv(out / 'panel_d.csv', index=False)
fig.savefig(out / 'fig_v222_outside.pdf', bbox_inches='tight'); fig.savefig(out / 'fig_v222_outside.png', dpi=200, bbox_inches='tight'); print('wrote', out)
