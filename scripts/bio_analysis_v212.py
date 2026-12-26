#!/usr/bin/env python3
"""v212 bio step 3: program view, known-biology checks, LGG detail. Reads only the old-cohort caches. Descriptive, no causal claims."""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import kruskal, mannwhitneyu, ttest_ind, spearmanr, fisher_exact
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import pad_features_v210 as PF
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'artifacts/bench_v212/biomarkers'
COH = ['prad', 'hnsc', 'ucec', 'stad', 'coadread', 'kipan', 'lgg', 'brca_tcga']
HM = PF.read_hallmark()
PROG = {'IFNG_RESPONSE': 'INTERFERON_GAMMA_RESPONSE', 'INFLAMMATORY': 'INFLAMMATORY_RESPONSE', 'IL6_JAK_STAT3': 'IL6_JAK_STAT3_SIGNALING', 'EMT': 'EPITHELIAL_MESENCHYMAL_TRANSITION', 'HYPOXIA': 'HYPOXIA', 'E2F_TARGETS': 'E2F_TARGETS', 'G2M': 'G2M_CHECKPOINT'}
IMMUNE = ['PTPRC', 'CD2', 'CD3D', 'CD3E', 'CD8A', 'CD53', 'LCP2', 'CORO1A', 'CD48', 'IL7R', 'GZMA', 'PRF1', 'CD247', 'CD37']


def bh(p):
    p = np.asarray(p, float); o = np.argsort(p); q = np.empty_like(p); m = len(p); r = p[o] * m / (np.arange(m) + 1); r = np.minimum.accumulate(r[::-1])[::-1]; q[o] = np.minimum(r, 1); return q


def load(n):
    c = np.load(OUT / f'_cache/{n}.npz', allow_pickle=True); return {k: c[k] for k in c.files}


def zs(X): return (X - X.mean(0)) / np.where(X.std(0) < 1e-6, 1, X.std(0))


# ---------- 3. programs
rows, tests = [], []
D = {n: load(n) for n in COH}
for n in COH:
    d = D[n]; Z = zs(d['mrna']); ent = {g: i for i, g in enumerate(d['mrna_entrez'])}; sym = {s: i for i, s in enumerate(d['mrna_names'])}
    sc = {}
    for pn, hn in PROG.items():
        idx = [ent[g] for g in HM[hn] if g in ent]; sc[pn] = Z[:, idx].mean(1); sc[pn + '_ngenes'] = len(idx)
    idx = [sym[g] for g in IMMUNE if g in sym]; sc['IMMUNE_SCORE'] = Z[:, idx].mean(1); sc['IMMUNE_SCORE_ngenes'] = len(idx)
    d['scores'] = {k: v for k, v in sc.items() if not k.endswith('ngenes')}
    cls = np.unique(d['y'])
    for pn, v in d['scores'].items():
        g = [v[d['y'] == k] for k in cls]; H, p = kruskal(*g) if len(cls) > 2 else mannwhitneyu(g[0], g[1]) [::-1] if False else kruskal(*g)
        tests.append({'cohort': n, 'program': pn, 'H': H, 'p': p, 'n_genes': sc[pn + '_ngenes']})
        for k, gg in zip(cls, g): rows.append({'cohort': n, 'class': k, 'program': pn, 'mean_z': gg.mean(), 'n': len(gg)})
T = pd.DataFrame(tests); T['q_BH'] = bh(T.p.values); T.to_csv(OUT / 'programs_tests.csv', index=False)
pd.DataFrame(rows).to_csv(OUT / 'programs_scores.csv', index=False)

# ---------- 4. known biology
chk = {}


def mw(a, b): return float(mannwhitneyu(a, b).pvalue)


d = D['prad']; Z = zs(d['mrna']); sym = {s: i for i, s in enumerate(d['mrna_names'])}; cls = np.unique(d['y'])
chk['prad_expression_mean_z_by_class'] = {g: {k: float(Z[d['y'] == k, sym[g]].mean()) for k in cls} for g in ['ERG', 'ETV1', 'ETV4', 'SPOP'] if g in sym}
chk['prad_top_class_by_gene'] = {g: max(cls, key=lambda k: Z[d['y'] == k, sym[g]].mean()) for g in ['ERG', 'ETV1', 'ETV4'] if g in sym}
# ERG one-vs-rest AUC
from sklearn.metrics import roc_auc_score
chk['prad_ovr_auc'] = {f'{g}|{k}': float(roc_auc_score(d['y'] == k, Z[:, sym[g]])) for g, k in [('ERG', '1-ERG'), ('ETV1', '2-ETV1'), ('ETV4', '3-ETV4')] if g in sym}
for n in ['ucec', 'stad', 'coadread']:
    d = D[n]; msi = d['y'] == 'MSI'; sym = {s: i for i, s in enumerate(d['mrna_names'])}; Z = zs(d['mrna']); ms = {s: i for i, s in enumerate(d['meth_names'])}
    e = d['mrna'][:, sym['MLH1']]; b = d['meth_gene'][:, ms['MLH1']]
    gp = (d['goi_gene'] == 'MLH1') & d['goi_prom']; pb = d['goi_beta'][:, gp].mean(1)
    r = {'MLH1_expr_z_MSI': float(Z[msi, sym['MLH1']].mean()), 'MLH1_expr_z_other': float(Z[~msi, sym['MLH1']].mean()), 'p_expr': mw(e[msi], e[~msi]),
         'MLH1_promoter_beta_MSI': float(b[msi].mean()), 'MLH1_promoter_beta_other': float(b[~msi].mean()), 'p_meth': mw(b[msi], b[~msi]), 'n_MLH1_promoter_probes': int(gp.sum()),
         'spearman_meth_expr_all': float(spearmanr(b, e)[0]), 'AUC_meth_MSI': float(roc_auc_score(msi, b)), 'AUC_lowexpr_MSI': float(roc_auc_score(msi, -e)),
         'share_MSI_with_beta_over_0.3': float((b[msi] > 0.3).mean()), 'share_other_with_beta_over_0.3': float((b[~msi] > 0.3).mean()), 'n_MSI': int(msi.sum())}
    chk[f'{n}_MLH1'] = r
d = D['stad']; ebv = d['y'] == 'EBV'; sym = {s: i for i, s in enumerate(d['mrna_names'])}; Z = zs(d['mrna']); ms = {s: i for i, s in enumerate(d['meth_names'])}
cl = {k: float(d['cimp'][d['y'] == k].mean()) for k in np.unique(d['y'])}
chk['stad_cimp_mean_by_class'] = cl; chk['stad_cimp_p_EBV_vs_other'] = mw(d['cimp'][ebv], d['cimp'][~ebv]); chk['stad_cimp_AUC_EBV'] = float(roc_auc_score(ebv, d['cimp']))
chk['stad_cimp_n_probes'] = int(d['n_cimp_probes'])
chk['stad_EBV_genes'] = {}
for g in ['CDKN2A', 'CD274', 'PDCD1LG2', 'PIK3CA', 'EPM2AIP1']:
    r = {}
    if g in sym: r['expr_z_EBV'] = float(Z[ebv, sym[g]].mean()); r['expr_z_other'] = float(Z[~ebv, sym[g]].mean()); r['p_expr'] = mw(d['mrna'][ebv, sym[g]], d['mrna'][~ebv, sym[g]])
    if g in ms: r['promoter_beta_EBV'] = float(d['meth_gene'][ebv, ms[g]].mean()); r['promoter_beta_other'] = float(d['meth_gene'][~ebv, ms[g]].mean()); r['p_meth'] = mw(d['meth_gene'][ebv, ms[g]], d['meth_gene'][~ebv, ms[g]])
    chk['stad_EBV_genes'][g] = r
# CIMP by class in the other cohorts, MSI vs rest
chk['cimp_msi_vs_rest'] = {n: {'MSI': float(D[n]['cimp'][D[n]['y'] == 'MSI'].mean()), 'other': float(D[n]['cimp'][D[n]['y'] != 'MSI'].mean()), 'p': mw(D[n]['cimp'][D[n]['y'] == 'MSI'], D[n]['cimp'][D[n]['y'] != 'MSI'])} for n in ['ucec', 'stad', 'coadread']}

# ---------- LGG detail
d = D['lgg']; y = d['y']; a, b = (y == 'G3'), (y == 'G2')
def uni(X, names, label):
    t, p = ttest_ind(X[a], X[b], equal_var=False); q = bh(np.nan_to_num(p, nan=1.0)); df = pd.DataFrame({'feature': names, 'mean_G3': X[a].mean(0), 'mean_G2': X[b].mean(0), 't': t, 'p': p, 'q_BH': q})
    df['diff_G3_minus_G2'] = df.mean_G3 - df.mean_G2; df['omic'] = label; return df.dropna(subset=['t']).sort_values('t', ascending=False)
L = {'mrna': uni(d['mrna'], d['mrna_names'], 'mrna'), 'meth': uni(d['meth_gene'], d['meth_names'], 'meth_gene_promoter'), 'mirna': uni(d['mirna'], d['mirna_names'], 'mirna')}
for k, df in L.items():
    pd.concat([df.head(25), df.tail(25)]).to_csv(OUT / f'lgg_top_{k}.csv', index=False)
    chk[f'lgg_{k}_n_q05'] = {'up_G3': int(((df.q_BH < .05) & (df.t > 0)).sum()), 'up_G2': int(((df.q_BH < .05) & (df.t < 0)).sum()), 'n_tested': int(len(df))}
# CIMP structure inside LGG
MGm = d['meth_gene']; top = np.argsort(-MGm.var(0))[:2000]; Xc = MGm[:, top] - MGm[:, top].mean(0); U, Sv, Vt = np.linalg.svd(Xc, full_matrices=False); cm = U[:, 0] * Sv[0]
if np.corrcoef(cm, MGm[:, top].mean(1))[0, 1] < 0: cm = -cm
chk['lgg_pc1_var_explained'] = float(Sv[0] ** 2 / (Sv ** 2).sum()); d['cimp_pc1'] = cm
from sklearn.cluster import KMeans
km = KMeans(2, n_init=10, random_state=0).fit(cm.reshape(-1, 1)); hi_lab = int(np.argmax(km.cluster_centers_.ravel())); hi = km.labels_ == hi_lab
chk['lgg_cimp'] = {'centers': [float(x) for x in sorted(km.cluster_centers_.ravel())], 'n_high': int(hi.sum()), 'n_low': int((~hi).sum()), 'G3_share_high': float((y[hi] == 'G3').mean()), 'G3_share_low': float((y[~hi] == 'G3').mean()),
                   'fisher_p': float(fisher_exact([[((y == 'G3') & hi).sum(), ((y == 'G2') & hi).sum()], [((y == 'G3') & ~hi).sum(), ((y == 'G2') & ~hi).sum()]])[1]), 'pc1_mean_G3': float(cm[a].mean()), 'pc1_mean_G2': float(cm[b].mean()), 'p_pc1_G3_vs_G2': mw(cm[a], cm[b])}
sym = {s: i for i, s in enumerate(d['mrna_names'])}; Z = zs(d['mrna'])
chk['lgg_cimp_group_markers_expr_z'] = {g: {'CIMP_high': float(Z[hi, sym[g]].mean()), 'CIMP_low': float(Z[~hi, sym[g]].mean()), 'p': mw(d['mrna'][hi, sym[g]], d['mrna'][~hi, sym[g]])} for g in ['CHI3L1', 'EGFR', 'CD44', 'VEGFA', 'IDH1', 'MKI67', 'TOP2A', 'GFAP', 'OLIG2'] if g in sym}
# CIMP-high vs low program view and grade within CIMP group
pr = {}
for pn, v in d['scores'].items():
    pr[pn] = {'G3': float(v[a].mean()), 'G2': float(v[b].mean()), 'CIMP_high': float(v[hi].mean()), 'CIMP_low': float(v[~hi].mean()), 'p_grade': mw(v[a], v[b]), 'p_cimp': mw(v[hi], v[~hi])}
chk['lgg_programs'] = pr
# grade effect inside each CIMP group (is grade just IDH group?)
chk['lgg_grade_within_cimp'] = {}
for lab, m in [('CIMP_high', hi), ('CIMP_low', ~hi)]:
    chk['lgg_grade_within_cimp'][lab] = {pn: {'G3_minus_G2': float(v[m & a].mean() - v[m & b].mean()), 'p': mw(v[m & a], v[m & b])} for pn, v in d['scores'].items() if (m & a).sum() > 5 and (m & b).sum() > 5}
chk['lgg_grade_within_cimp']['n'] = {'high_G3': int((hi & a).sum()), 'high_G2': int((hi & b).sum()), 'low_G3': int((~hi & a).sum()), 'low_G2': int((~hi & b).sum())}
# genes: within-CIMP-group grade test on top mRNA genes
pd.DataFrame({'meth_pc1': cm, 'cimp_high': hi.astype(int), 'grade': y, **{k: v for k, v in d['scores'].items()}}).to_csv(OUT / 'lgg_samples_scores.csv', index=False)
json.dump(chk, open(OUT / 'known_checks.json', 'w'), indent=1, default=float)
print('analysis done')
