import sys, json, pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
plt.rcParams.update({'font.family': 'Arial', 'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlesize': 8, 'pdf.fonttype': 42})
A, F = sys.argv[1], sys.argv[2]
C1, C2 = '#d95f02', '#1b9e77'   # orange = positive class, green = other
def box(ax, groups, labels, colors, ylab, title, ptxt):
    for i, (g, c) in enumerate(zip(groups, colors)):
        ax.boxplot(g, positions=[i], widths=.55, showfliers=False, medianprops=dict(color='k'), boxprops=dict(color=c), whiskerprops=dict(color=c), capprops=dict(color=c))
        ax.scatter(np.random.default_rng(0).normal(i, .07, len(g)), g, s=4, color=c, alpha=.55, linewidths=0)
    ax.set_xticks(range(len(labels))); ax.set_xticklabels(labels); ax.set_ylabel(ylab); ax.set_title(title, loc='center'); ax.text(.5, .97, ptxt, transform=ax.transAxes, ha='center', va='top', fontsize=7)
fig, ax = plt.subplots(2, 3, figsize=(7.2, 4.6)); ax = ax.ravel()
c = pd.read_csv(f'{A}/b1a_chain.csv'); j = json.load(open(f'{A}/b1a.json'))
box(ax[0], [c.protein[c.MSI], c.protein[~c.MSI]], [f'MSI-H\n(n={c.MSI.sum()})', f'MSS\n(n={(~c.MSI).sum()})'], [C1, C2], 'MLH1 protein (log2 ratio)', 'a  CPTAC-3 UCEC protein', f"AUC {j['AUC_lower_is_MSI']:.2f}, p {j['p']:.0e}")
k = c.dropna(subset=['meth_beta', 'protein'])
ax[1].scatter(k.meth_beta[k.MSI], k.protein[k.MSI], s=6, color=C1, label='MSI-H'); ax[1].scatter(k.meth_beta[~k.MSI], k.protein[~k.MSI], s=6, color=C2, label='MSS')
ax[1].set_xlabel('MLH1 promoter methylation (beta)'); ax[1].set_ylabel('MLH1 protein'); ax[1].set_title('b  Methylation to protein', loc='center'); ax[1].legend(frameon=False, fontsize=7, loc='upper right')
ax[1].text(.03, .05, f"rho {spearmanr(k.meth_beta, k.protein)[0]:.2f}", transform=ax[1].transAxes, fontsize=7)
s = pd.read_csv(f'{A}/b1bc_samples.csv'); s = s[s.mmr.isin(['dMMR', 'pMMR'])]; jb = json.load(open(f'{A}/b1bc.json'))
box(ax[2], [s.MLH1_mrna[s.mmr == 'dMMR'], s.MLH1_mrna[s.mmr == 'pMMR']], [f"dMMR\n(n={jb['B1b']['n_dMMR']})", f"pMMR\n(n={jb['B1b']['n_pMMR']})"], [C1, C2], 'MLH1 mRNA (log2)', 'c  GSE39582 colon mRNA', f"AUC {jb['B1b']['AUC_lower_is_dMMR']:.2f}, p {jb['B1b']['p']:.0e}")
t = jb['B1c']['table']; sh = [t['+']['dMMR'] / (t['+']['dMMR'] + t['-']['dMMR']), t['+']['pMMR'] / (t['+']['pMMR'] + t['-']['pMMR'])]
ax[3].bar([0, 1], sh, color=[C1, C2], width=.55); ax[3].set_xticks([0, 1]); ax[3].set_xticklabels(['dMMR', 'pMMR']); ax[3].set_ylabel('Share CIMP-high'); ax[3].set_title('d  GSE39582 CIMP', loc='center')
ax[3].text(.5, .97, f"OR {jb['B1c']['OR']:.1f}, p {jb['B1c']['p']:.0e}", transform=ax[3].transAxes, ha='center', va='top', fontsize=7)
d = pd.read_csv(f'{A}/b1d_samples.csv'); jd = json.load(open(f'{A}/b1d.json'))
for i, (g, nm) in enumerate([('CD274', 'PD-L1 (CD274)'), ('PDCD1LG2', 'PD-L2 (PDCD1LG2)')]):
    for e, col, off in [(1, C1, .2), (0, C2, -.2)]:
        v = d[g][d.EBV == e]; ax[4].boxplot(v, positions=[i + off], widths=.3, showfliers=False, medianprops=dict(color='k'), boxprops=dict(color=col), whiskerprops=dict(color=col), capprops=dict(color=col))
        ax[4].scatter(np.random.default_rng(1).normal(i + off, .04, len(v)), v, s=4, color=col, alpha=.5, linewidths=0)
ax[4].set_xticks([0, 1]); ax[4].set_xticklabels(['PD-L1', 'PD-L2']); ax[4].set_ylabel('mRNA (log2)'); ax[4].set_title('e  ACRG stomach (EBV orange)', loc='center')
ax[4].text(.5, .97, f"p {jd['CD274']['p_one_sided_higher']:.0e}, {jd['PDCD1LG2']['p_one_sided_higher']:.0e}  (EBV n={jd['n_EBV']})", transform=ax[4].transAxes, ha='center', va='top', fontsize=7)
g = pd.read_csv(f'{A}/b1e_samples.csv'); je = json.load(open(f'{A}/b1e.json'))
box(ax[5], [g.PC1[g.idh1 == 'MUT'], g.PC1[g.idh1 == 'WT']], [f"IDH mut\n(n={je['n_MUT']})", f"IDH WT\n(n={je['n_WT']})"], [C1, C2], 'Methylation PC1', 'f  GSE36278 glioma', f"acc {je['accuracy']:.2f}, balanced {je['balanced_accuracy']:.2f}")
for i_, a in enumerate(ax):
    a.tick_params(length=2)
    if i_ != 1:
        lo, hi = a.get_ylim(); a.set_ylim(lo, hi + 0.2 * (hi - lo))
plt.tight_layout(); fig_ = plt.gcf(); fig_.savefig(f'{F}/fig_b1_replication.pdf'); fig_.savefig(f'{F}/fig_b1_replication.png', dpi=300)
# panel CSVs
c.to_csv(f'{F}/fig_b1_replication_panel_ab.csv', index=False); s.to_csv(f'{F}/fig_b1_replication_panel_cd.csv', index=False); d.to_csv(f'{F}/fig_b1_replication_panel_e.csv', index=False); g.to_csv(f'{F}/fig_b1_replication_panel_f.csv', index=False)
