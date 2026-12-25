import pandas as pd, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': ['Arial'], 'font.size': 9, 'axes.spines.top': False, 'axes.spines.right': False})
A = 'artifacts/stats_v218/'; O = 'figures/stats_v218/'
a = pd.read_csv(A + 'a2_tests.csv'); gr = pd.read_csv(A + 'a2_group.csv'); order = {'design': 0, 'heldout': 1, 'panel': 2}
a['o'] = a.group.map(order); a = a.sort_values(['o', 'gap'], ascending=[True, False]).reset_index(drop=True); a['y'] = np.arange(len(a))[::-1]
col = {'design': '#0072B2', 'heldout': '#D55E00', 'panel': '#009E73'}
fig, ax = plt.subplots(1, 2, figsize=(11, 9), sharey=True)
x = ax[0]
for _, r in a.iterrows():
    x.plot([0, r.null_p95], [r.y, r.y], color='#bbbbbb', lw=5, solid_capstyle='butt'); x.plot(r.null_mean, r.y, '|', color='k', ms=8)
    x.plot(r.gap, r.y, 'o', color=col[r.group], ms=5, mfc=col[r.group] if r.null_p_holm < .05 else 'white')
x.set_yticks(a.y); x.set_yticklabels(a.task, fontsize=8); x.set_xlabel('Best row minus LE (macro-F1)'); x.set_title('a  Observed gap vs gap if all rows equal LE', loc='left', fontsize=10)
x.plot([], [], color='#bbbbbb', lw=5, label='null range (to 95th percentile)'); x.plot([], [], '|', color='k', label='null mean'); x.plot([], [], 'o', color='k', mfc='white', label='observed (filled: Holm p < 0.05)'); x.legend(frameon=False, fontsize=8, loc='lower right')
x = ax[1]
for _, r in a.iterrows():
    x.plot([r.ci_lo, r.ci_hi], [r.y, r.y], color=col[r.group], lw=1.5); x.plot(r.gap, r.y, 'o', color=col[r.group], ms=5, mfc=col[r.group] if r.p_holm < .05 else 'white')
x.axvline(0, color='k', lw=.8); x.set_xlabel('Best row minus LE, corrected 95% interval'); x.set_title('b  Corrected resampled t-test', loc='left', fontsize=10)
for g, c in col.items(): x.plot([], [], 'o', color=c, label=g)
x.legend(frameon=False, fontsize=8, loc='lower right'); fig.tight_layout(); fig.savefig(O + 'fig_noise_v218.png', dpi=300); fig.savefig(O + 'fig_noise_v218.pdf')
a[['task', 'group', 'gap', 'null_mean', 'null_p95', 'null_p', 'null_p_holm']].to_csv(O + 'fig_noise_v218_panel_a.csv', index=False)
a[['task', 'group', 'gap', 'ci_lo', 'ci_hi', 'p', 'p_holm']].to_csv(O + 'fig_noise_v218_panel_b.csv', index=False)
t = pd.read_csv(A + 'a3_tau.csv'); s = pd.read_csv(A + 'a3_summary.csv'); mets = ['bal_acc', 'auroc', 'auprc', 'logloss', 'ece']; lab = ['Balanced acc.', 'AUROC', 'AUPRC', 'Log-loss', 'ECE']
fig, ax = plt.subplots(1, 2, figsize=(10, 4)); x = ax[0]; rng = np.random.default_rng(1); long = []
for i, m in enumerate(mets):
    for j, g in enumerate(['design', 'heldout', 'panel']):
        v = t[t.group == g][f'tau_{m}'].dropna(); xs = i + (j - 1) * .26; x.boxplot(v, positions=[xs], widths=.2, showfliers=False, medianprops={'color': 'k'}, boxprops={'color': col[g]}, whiskerprops={'color': col[g]}, capprops={'color': col[g]})
        x.plot(xs + rng.uniform(-.06, .06, len(v)), v, '.', color=col[g], ms=4, alpha=.7)
        for tk, vv in zip(t[t.group == g].task, t[t.group == g][f'tau_{m}']): long.append(dict(metric=m, group=g, task=tk, tau=vv))
x.axhline(0, color='#888', lw=.6); x.set_xticks(range(5)); x.set_xticklabels(lab); x.set_ylabel('Kendall tau with macro-F1 ranking'); x.set_title('a  Rank agreement per task', loc='left', fontsize=10)
for g, c in col.items(): x.plot([], [], 's', color=c, label=g)
x.legend(frameon=False, fontsize=8, loc='lower left'); pd.DataFrame(long).to_csv(O + 'fig_metrics_v218_panel_a.csv', index=False)
x = ax[1]; w = .26
for j, g in enumerate(['design', 'heldout', 'panel']):
    d = s[s.group == g].set_index('metric').loc[mets]; x.bar(np.arange(5) + (j - 1) * w, d.share_same_top, w, color=col[g], label=g)
x.set_xticks(range(5)); x.set_xticklabels(lab); x.set_ylabel('Share of tasks with same top row as macro-F1'); x.set_ylim(0, 1); x.set_title('b  Same winner', loc='left', fontsize=10)
s[s.group != 'all'][['group', 'metric', 'n_tasks', 'share_same_top', 'median_tau']].to_csv(O + 'fig_metrics_v218_panel_b.csv', index=False)
fig.tight_layout(); fig.savefig(O + 'fig_metrics_v218.png', dpi=300); fig.savefig(O + 'fig_metrics_v218.pdf')
