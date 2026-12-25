#!/usr/bin/env python3
"""v222 figures from the panel CSVs written by score_v222_standard.py (figures/v222/*.csv). Arial, one PNG and one PDF per figure; every panel has its CSV next to it.
Usage: python fig_v222.py [--fig curves|missing|allpat|runtime|diablo|all]"""
import argparse, os, sys
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE)); import v222_common as C
FIG = Path(os.environ.get('V222_FIG', C.ROOT / 'figures/v222'))
fam = 'Arial' if any(f.name == 'Arial' for f in font_manager.fontManager.ttflist) else 'Liberation Sans' if any(f.name == 'Liberation Sans' for f in font_manager.fontManager.ttflist) else 'DejaVu Sans'
plt.rcParams.update({'font.family': fam, 'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlesize': 10})
COL = {'LE': '#4C72B0', 'MRNA': '#DD8452', 'ENET': '#55A868', 'L2C': '#C44E52', 'XGB': '#8172B3'}
def save(fig, name): FIG.mkdir(parents=True, exist_ok=True); fig.savefig(FIG / f'{name}.png', dpi=300, bbox_inches='tight'); fig.savefig(FIG / f'{name}.pdf', bbox_inches='tight'); plt.close(fig)


def curves():
    T = pd.read_csv(FIG / 'curves_panelA_task_log_ratio.csv'); B = pd.read_csv(FIG / 'curves_panelA_tost_by_size.csv')
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3), gridspec_kw={'width_ratios': [1.1, 1]})
    for t, g in T.groupby('task'): ax[0].plot(np.log2(g['size']), np.exp(g.y), color='#bbbbbb', lw=0.7)
    ax[0].plot(np.log2(B['size']), B.ratio, color=COL['MRNA'], lw=2, marker='o'); ax[0].fill_between(np.log2(B['size']), B.lo90, B.hi90, color=COL['MRNA'], alpha=0.25)
    ax[0].axhspan(0.95, 1 / 0.95, color='#dddddd', alpha=0.5, lw=0); ax[0].axhline(1, color='k', lw=0.6); ax[0].set_xticks(np.log2(B['size'])); ax[0].set_xticklabels([f'{int(s * 100)}' for s in B['size']])
    ax[0].set_xlabel('Training size (percent of the fold)'); ax[0].set_ylabel('F1 of MRNA / F1 of LE'); ax[0].set_title('a  Ratio per task and mean (90% interval)', loc='left')
    P = FIG / 'curves_panelC_deep_vs_best_simple.csv'
    if P.exists():
        D = pd.read_csv(P)
        for m, g in D.groupby('method'): h = g.groupby('size').ratio.mean(); ax[1].plot(np.log2(h.index), h.values, marker='o', label=m)
        ax[1].set_xticks(np.log2(C.SIZES)); ax[1].set_xticklabels([f'{int(s * 100)}' for s in C.SIZES]); ax[1].set_xlabel('Training size (percent)'); ax[1].set_ylabel('Deep F1 / best simple F1'); ax[1].legend(frameon=False); ax[1].set_title('b  Deep rows, 4 tasks', loc='left')
    fig.subplots_adjust(wspace=0.4); save(fig, 'fig_curves')


def missing():
    M = pd.read_csv(FIG / 'missing_panelA_share_kept_mean.csv'); fig, ax = plt.subplots(1, 2, figsize=(7.2, 3))
    conds = ['drop_meth', 'drop_mirna', 'drop_mrna', 'drop_meth_mirna']; rows = [('late_equal', 'drop'), ('late_equal', 'mask'), ('enet_concat', 'mask'), ('enet_concat', 'refit'), ('l2_concat', 'mask'), ('l2_concat', 'refit'), ('mrna_only_lr', 'drop')]
    for k, (r, m) in enumerate(rows):
        v = [M[(M.row == r) & (M['mode'] == m) & (M.cond == c)]['mean'].mean() for c in conds]; ax[0].bar(np.arange(4) + k * 0.12 - 0.36, v, 0.11, label=f'{r.replace("_concat", "").replace("late_equal", "LE").replace("mrna_only_lr", "MRNA")} {m}')
    ax[0].set_xticks(range(4)); ax[0].set_xticklabels(['no meth', 'no miRNA', 'no mRNA', 'mRNA only'], rotation=25, ha='right'); ax[0].set_ylabel('Share of full score kept'); ax[0].set_ylim(0.5, 1.05); ax[0].legend(frameon=False, fontsize=6, loc='upper center', bbox_to_anchor=(0.5, -0.12), ncol=2); ax[0].set_title('a  Test-time loss', loc='left')
    B = pd.read_csv(FIG / 'missing_panelB_share_kept_by_class.csv'); s = B[(B.row == 'late_equal') & (B['mode'] == 'drop') & (B.cond == 'drop_meth')]
    ax[1].bar(s.cls, s.share_kept, color=COL['LE']); ax[1].tick_params(axis='x', labelrotation=25); ax[1].set_ylim(0.5, 1.05); ax[1].set_ylabel('Share kept, LE without methylation'); ax[1].set_title('b  By mechanism class', loc='left'); fig.subplots_adjust(wspace=0.35); save(fig, 'fig_missing')


def allpat():
    R = pd.read_csv(FIG / 'allpat_panelA_ratio_per_task.csv'); fig, ax = plt.subplots(figsize=(4.2, 3))
    for k, r in enumerate(['late_equal', 'mrna_only_lr', 'enet_concat', 'l2_concat', 'xgboost']):
        g = R[R.row == r]; ax.scatter(np.full(len(g), k) + np.random.default_rng(0).uniform(-0.1, 0.1, len(g)), g.ratio, s=14); ax.hlines(g.ratio.mean(), k - 0.25, k + 0.25, color='k')
    ax.axhline(1, color='#888', lw=0.6); ax.set_xticks(range(5)); ax.set_xticklabels(['LE', 'MRNA', 'ENET', 'L2C', 'XGB']); ax.set_ylabel('F1 all patients / F1 complete cases'); ax.set_title('Training on all labelled patients', loc='left'); save(fig, 'fig_allpat')


def runtime():
    S = pd.read_csv(FIG / 'runtime_panelB_summary.csv'); fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.6))
    p = S.pivot_table(index='row', columns='task', values='sec_wall'); p.plot.barh(ax=ax[0], logx=True, legend=False); ax[0].set_xlabel('Seconds per fold'); ax[0].set_ylabel(''); ax[0].set_title('a  Wall time', loc='left')
    q = S.pivot_table(index='row', columns='task', values='rss_gb'); q.plot.barh(ax=ax[1], legend=False); ax[1].set_xlabel('Peak resident memory (GB)'); ax[1].set_ylabel(''); ax[1].set_yticklabels([]); ax[1].set_title('b  Memory', loc='left')
    h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc='lower center', ncol=3, frameon=False, bbox_to_anchor=(0.5, -0.02)); fig.subplots_adjust(bottom=0.2, wspace=0.08); save(fig, 'fig_runtime')


def diablo():
    R = pd.read_csv(FIG / 'diablo_panelA_per_task.csv').sort_values('ratio_best_simple'); fig, ax = plt.subplots(figsize=(4.2, 4.5))
    ax.barh(R.task, R.ratio_best_simple, color=np.where(R.diablo_is_best, COL['MRNA'], '#999999')); ax.axvline(1, color='k', lw=0.6); ax.set_xlabel('DIABLO F1 / best simple F1'); ax.tick_params(axis='y', labelsize=6); ax.set_title('DIABLO against the best tuned simple row', loc='left'); save(fig, 'fig_diablo')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--fig', default='all'); a = ap.parse_args()
    for k, f in dict(curves=curves, missing=missing, allpat=allpat, runtime=runtime, diablo=diablo).items():
        if a.fig in ('all', k):
            try: f()
            except FileNotFoundError as e: print('skip', k, e)
