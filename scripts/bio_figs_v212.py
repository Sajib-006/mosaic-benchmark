#!/usr/bin/env python3
"""v212 bio figures (local). Arial, large text, no em dashes."""
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from pathlib import Path
R = Path(__file__).resolve().parents[1]; A = R / 'artifacts/bench_v212/biomarkers'; P = R / 'poster'
plt.rcParams.update({'font.family': 'Arial', 'font.size': 18, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.linewidth': 1.5})
COH = ['prad', 'hnsc', 'ucec', 'stad', 'coadread', 'kipan', 'lgg', 'brca_tcga']
NICE = {'prad': 'Prostate', 'hnsc': 'Head and neck', 'ucec': 'Endometrial', 'stad': 'Stomach', 'coadread': 'Colorectal', 'kipan': 'Kidney', 'lgg': 'Glioma (LGG)', 'brca_tcga': 'Breast'}
CLN = lambda s: s.split('-', 1)[1] if s[:1].isdigit() and '-' in s else s
OC = {'mrna': '#2c7fb8', 'meth': '#d95f0e', 'mirna': '#31a354'}
shares = pd.concat([pd.read_csv(A / f'share_{c}.csv') for c in COH]); perf = pd.concat([pd.read_csv(A / f'perf_{c}.csv').assign(cohort=c) for c in COH])
shares.to_csv(A / 'omic_share_all.csv', index=False)
# per class single omic AUC table
rows = []
for c in COH:
    p = perf[perf.cohort == c]; cl = [k[4:] for k in p.columns if k.startswith('auc_')]
    for k in cl:
        r = {'cohort': c, 'class': k}
        for o in ['all', 'mrna', 'meth', 'mirna']: r[f'auc_{o}'] = p[p.omics == o][f'auc_{k}'].mean()
        rows.append(r)
au = pd.DataFrame(rows); T = shares.merge(au, on=['cohort', 'class']); T.to_csv(A / 'omic_table.csv', index=False)
# ---- figure 1
lab, y0, gaps = [], 0, []
Y = {}
for c in COH:
    sub = T[T.cohort == c]
    for _, r in sub.iterrows(): Y[(c, r['class'])] = y0; y0 += 1
    y0 += 0.7
fig, (a1, a2) = plt.subplots(1, 2, figsize=(17, 15), gridspec_kw={'width_ratios': [1.25, 1]}, sharey=True)
for (c, k), y in Y.items():
    r = T[(T.cohort == c) & (T['class'] == k)].iloc[0]; left = 0
    for o in ['mrna', 'meth', 'mirna']:
        a1.barh(y, r[f'share_{o}'], left=left, color=OC[o], height=0.8, edgecolor='white'); left += r[f'share_{o}']
    for j, o in enumerate(['mrna', 'meth', 'mirna']): a2.scatter(r[f'auc_{o}'], y, s=150, color=OC[o], zorder=3, edgecolor='white', linewidth=0.8)
    a2.plot([min(r.auc_mrna, r.auc_meth, r.auc_mirna), max(r.auc_mrna, r.auc_meth, r.auc_mirna)], [y, y], color='#bbbbbb', zorder=1, lw=2)
a1.set_yticks(list(Y.values())); a1.set_yticklabels([CLN(k) for (_, k) in Y]); a1.invert_yaxis()
for c in COH:
    ys = [y for (cc, _), y in Y.items() if cc == c]; a1.text(-0.02, min(ys) - 0.75, NICE[c], transform=a1.get_yaxis_transform(), ha='right', va='bottom', fontsize=17, fontweight='bold', clip_on=False) if False else None
    a1.annotate(NICE[c], xy=(0, min(ys) - 0.95), xycoords=('axes fraction', 'data'), xytext=(-0.0, 0), textcoords='offset points', fontsize=17, fontweight='bold', va='center', annotation_clip=False)
a1.set_xlim(0, 1); a1.set_ylim(max(Y.values()) + 0.6, -1.6); a1.set_xlabel('Share of selected weight'); a1.set_title('a  Weight in the all-omic model', loc='left', fontweight='bold', fontsize=20)
a2.set_xlim(0.45, 1.01); a2.set_xlabel('One-vs-rest AUC, one omic alone'); a2.set_title('b  Each omic alone', loc='left', fontweight='bold', fontsize=20); a2.axvline(0.5, color='#999', lw=1)
a1.tick_params(axis='y', length=0); a2.tick_params(axis='y', length=0)
fig.legend(handles=[Patch(color=OC['mrna'], label='mRNA'), Patch(color=OC['meth'], label='Methylation'), Patch(color=OC['mirna'], label='miRNA')], loc='lower center', ncol=3, frameon=False, fontsize=20)
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(P / 'bio_omic_share.png', dpi=200); plt.close(fig)
# ---- figure 2 programs heatmap
S = pd.read_csv(A / 'programs_scores.csv'); Tt = pd.read_csv(A / 'programs_tests.csv')
PR = ['IFNG_RESPONSE', 'INFLAMMATORY', 'IL6_JAK_STAT3', 'IMMUNE_SCORE', 'EMT', 'HYPOXIA', 'E2F_TARGETS', 'G2M']; PL = ['IFN-gamma', 'Inflam.', 'IL6-JAK-\nSTAT3', 'Immune\nscore', 'EMT', 'Hypoxia', 'E2F', 'G2M']
keys = list(Y.keys()); M = np.full((len(keys), len(PR)), np.nan); Sig = np.zeros_like(M, bool)
for i, (c, k) in enumerate(keys):
    for j, p in enumerate(PR):
        M[i, j] = S[(S.cohort == c) & (S['class'] == k) & (S.program == p)].mean_z.iloc[0]
        q = Tt[(Tt.cohort == c) & (Tt.program == p)].q_BH.iloc[0]; Sig[i, j] = q < 0.05
fig, ax = plt.subplots(figsize=(13, 16)); ypos = np.array([Y[k] for k in keys])
for i, (c, k) in enumerate(keys):
    for j in range(len(PR)):
        ax.add_patch(plt.Rectangle((j - 0.5, ypos[i] - 0.5), 1, 1, color=plt.cm.RdBu_r(plt.Normalize(-0.8, 0.8)(np.clip(M[i, j], -0.8, 0.8)))))
        if Sig[i, j] and abs(M[i, j]) >= 0.15: ax.text(j, ypos[i] + 0.05, '*', ha='center', va='center', fontsize=22, fontweight='bold')
ax.set_xlim(-0.5, len(PR) - 0.5); ax.set_ylim(ypos.max() + 0.5, -1.6); ax.set_xticks(range(len(PR))); ax.set_xticklabels(PL, fontsize=17); ax.xaxis.tick_top()
ax.set_yticks(ypos); ax.set_yticklabels([CLN(k) for _, k in keys], fontsize=17)
for c in COH:
    ys = [Y[kk] for kk in keys if kk[0] == c]; ax.text(-0.06, np.mean(ys), NICE[c], transform=ax.get_yaxis_transform(), ha='right', va='center', fontsize=17, fontweight='bold', rotation=0, clip_on=False) if False else None
    ax.annotate(NICE[c], xy=(0, min(ys) - 0.95), xycoords=('axes fraction', 'data'), fontsize=16, fontweight='bold', va='center', annotation_clip=False)
ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
sm = plt.cm.ScalarMappable(cmap='RdBu_r', norm=plt.Normalize(-0.8, 0.8)); cb = fig.colorbar(sm, ax=ax, orientation='horizontal', fraction=0.025, pad=0.02, aspect=30); cb.set_label('Mean z-score of program genes (cohort centered)', fontsize=17); cb.ax.tick_params(labelsize=15)
ax.set_title('* Kruskal-Wallis q < 0.05 (BH, 64 tests) and |mean z| at least 0.15', fontsize=15, loc='left', y=1.08)
fig.tight_layout(); fig.savefig(P / 'bio_programs_heatmap.png', dpi=200); plt.close(fig)
print('fig1 fig2 done')
# ---- figure 3 LGG
K = json.load(open(A / 'known_checks.json')); L = pd.read_csv(A / 'lgg_samples_scores.csv'); GC = {'G2': '#4a90c2', 'G3': '#d94f3d'}
fig, ax = plt.subplots(2, 2, figsize=(18, 13)); a, b, c_, d_ = ax[0, 0], ax[0, 1], ax[1, 0], ax[1, 1]
bins = np.linspace(L.meth_pc1.min(), L.meth_pc1.max(), 30)
a.hist([L[L.grade == 'G2'].meth_pc1, L[L.grade == 'G3'].meth_pc1], bins=bins, stacked=True, color=[GC['G2'], GC['G3']], label=['Grade 2', 'Grade 3'], edgecolor='white')
thr = L[L.cimp_high == 0].meth_pc1.max(); a.axvline(thr + 0.3, color='k', ls='--', lw=2); a.set_ylim(0, 90); a.set_xlabel('Methylation PC1 (higher = more methylated)'); a.set_ylabel('Tumors'); a.legend(frameon=False, fontsize=17, loc='upper left', bbox_to_anchor=(0, 0.8))
a.set_title('a  Two methylation groups', loc='left', fontweight='bold', fontsize=20); a.text(thr - 0.3, 78, f"CIMP-low\nn={K['lgg_cimp']['n_low']}", ha='right', fontsize=17); a.text(thr + 0.8, 78, f"G-CIMP-like\nn={K['lgg_cimp']['n_high']}", ha='left', fontsize=17)
n = K['lgg_grade_within_cimp']['n']; hs = K['lgg_cimp']['G3_share_high']; ls = K['lgg_cimp']['G3_share_low']
b.bar([0, 1], [hs, ls], color=[GC['G3']] * 2, width=0.55); b.bar([0, 1], [1 - hs, 1 - ls], bottom=[hs, ls], color=[GC['G2']] * 2, width=0.55)
b.set_xticks([0, 1]); b.set_xticklabels(['G-CIMP-like', 'CIMP-low']); b.set_ylabel('Share of tumors'); b.set_ylim(0, 1)
for i, (s, m) in enumerate([(hs, n['high_G3'] + n['high_G2']), (ls, n['low_G3'] + n['low_G2'])]): b.text(i, s / 2, f'G3 {s*100:.0f}%', ha='center', va='center', color='white', fontsize=18, fontweight='bold'); b.text(i, s + (1 - s) / 2, f'G2 {(1-s)*100:.0f}%', ha='center', va='center', color='white', fontsize=18, fontweight='bold')
b.set_title(f"b  Grade by group (Fisher p = {K['lgg_cimp']['fisher_p']:.0e})", loc='left', fontweight='bold', fontsize=20)
PRG = ['E2F_TARGETS', 'G2M', 'IFNG_RESPONSE', 'IL6_JAK_STAT3', 'EMT', 'INFLAMMATORY', 'HYPOXIA', 'IMMUNE_SCORE']; PLB = ['E2F', 'G2M', 'IFN-gamma', 'IL6-JAK-STAT3', 'EMT', 'Inflam.', 'Hypoxia', 'Immune score']
yy = np.arange(len(PRG)); w = 0.38
c_.barh(yy - w / 2, [K['lgg_grade_within_cimp']['CIMP_high'][p]['G3_minus_G2'] for p in PRG], height=w, color='#7a3b8f', label='Within G-CIMP-like')
c_.barh(yy + w / 2, [K['lgg_grade_within_cimp']['CIMP_low'][p]['G3_minus_G2'] for p in PRG], height=w, color='#e0a030', label='Within CIMP-low')
c_.set_yticks(yy); c_.set_yticklabels(PLB); c_.invert_yaxis(); c_.set_xlabel('Grade 3 minus grade 2 (mean z)'); c_.set_xlim(0, 1.9); c_.legend(frameon=False, fontsize=16, loc='lower right'); c_.axvline(0, color='k', lw=1)
c_.set_title('c  Grade programs hold inside each group', loc='left', fontweight='bold', fontsize=20)
mi = pd.read_csv(A / 'lgg_top_mirna.csv'); mi = mi[mi.omic == 'mirna']; sel = pd.concat([mi.head(6), mi.tail(6)]); sel = sel.assign(name=sel.feature.str.replace('hsa-', ''))
gm = pd.read_csv(A / 'lgg_top_mrna.csv'); gsel = pd.concat([gm.head(4), gm.tail(3)])
ms = pd.concat([sel[['name', 't']], gsel.rename(columns={'feature': 'name'})[['name', 't']]]); ms = ms.sort_values('t')
d_.barh(range(len(ms)), ms.t, color=[GC['G3'] if v > 0 else GC['G2'] for v in ms.t]); d_.set_yticks(range(len(ms))); d_.set_yticklabels(ms.name, fontsize=15); d_.set_xlabel('Welch t, grade 3 vs grade 2'); d_.axvline(0, color='k', lw=1)
d_.set_title('d  Top miRNAs and genes by grade', loc='left', fontweight='bold', fontsize=20)
fig.tight_layout(); fig.savefig(P / 'bio_lgg.png', dpi=200); plt.close(fig); print('fig3 done')
