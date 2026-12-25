#!/usr/bin/env python3
"""v216 B1: independent-cohort replication. Bars are in docs/PREREG_bio_v216.md (commit 50cfe00). Usage: b1_v216.py <part> <datadir> <outdir>
parts: a (CPTAC UCEC protein, needs the confirmatory files), b (GSE39582 MLH1 + CIMP), d (ACRG EBV), e (GSE36278 IDH), f (prad eururol ERG)"""
import sys, gzip, io, json
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, fisher_exact, spearmanr
from sklearn.metrics import roc_auc_score, balanced_accuracy_score
from sklearn.cluster import KMeans
part, D, O = sys.argv[1], sys.argv[2], sys.argv[3]
import os; os.makedirs(O, exist_ok=True)
def dump(name, res): json.dump(res, open(f'{O}/{name}.json', 'w'), indent=1, default=float); print(json.dumps(res, indent=1, default=float))

def series(g):
    """returns expression DataFrame (probe x GSM) and characteristics DataFrame (GSM x key)"""
    f = f'{D}/meta/{g}_series_matrix.txt.gz'
    lines = gzip.open(f, 'rt').read().split('\n')
    gsm = None; ch = {}
    for l in lines:
        if l.startswith('!Sample_geo_accession'): gsm = [v.strip('"') for v in l.split('\t')[1:]]
        if l.startswith('!Sample_characteristics_ch1'):
            vals = [v.strip('"') for v in l.split('\t')[1:]]
            k = vals[0].split(':')[0].strip()
            ch.setdefault(k, [None] * len(gsm))
            ch[k] = [(v.split(':', 1)[1].strip() if ':' in v else v) if c is None or c == '' else c for v, c in zip(vals, ch[k])]
    s = lines.index('!series_matrix_table_begin'); e = lines.index('!series_matrix_table_end')
    X = pd.read_csv(io.StringIO('\n'.join(lines[s + 1:e])), sep='\t', index_col=0)
    X.columns = [c.strip('"') for c in X.columns]; X.index = [i.strip('"') for i in X.index]
    return X, pd.DataFrame(ch, index=gsm)

def probes_for(sym):
    ls = gzip.open(f'{D}/meta/GPL570.annot.gz', 'rt').read().split('\n'); h = [i for i, l in enumerate(ls) if l.startswith('ID\t')][0]
    a = pd.read_csv(io.StringIO('\n'.join(ls[h:])), sep='\t', low_memory=False, usecols=['ID', 'Gene symbol'], dtype=str, quoting=3).dropna()
    return a[a['Gene symbol'].apply(lambda s: sym in s.split('///'))]['ID'].tolist()

def auc_low(y, x):  # AUC for 'lower value = positive'
    return roc_auc_score(y, -x)

if part == 'a':
    R = f'{D}/ucec_conf/'
    m = pd.read_excel(R + 'UCEC_confirmatory_meta_table_v3.0.xlsx')
    m = m[(m.Group == 'Tumor') & (m.Case_excluded == 'No')].drop_duplicates('Case_id').set_index('Case_id')
    rd = lambda f: pd.read_csv(R + f, sep='\t', index_col=0, na_values=['NA', '   NA', ' NA'], low_memory=False)
    pr = rd('UCEC_confirmatory_proteomics_ratio_median_polishing_log2_tumor_normal_v3.0.cct')
    me = rd('UCEC_confirmatory_methylation_gene_level_beta_value_tumor_v3.0.cct')
    rn = rd('UCEC_confirmatory_RNAseq_gene_RSEM_removed_circRNA_UQ_log2(x+1)_tumor_normal_v3.0.cct')
    ids = [c for c in pr.columns if c in m.index and m.loc[c, 'MSI_status'] in ('MSI-H', 'MSS')]
    x = pr.loc['MLH1', ids].astype(float); ok = ~x.isna().values; ids = list(np.array(ids)[ok]); x = x[ok].values
    msi = np.array([m.loc[c, 'MSI_status'] == 'MSI-H' for c in ids])
    n1, n0 = int(msi.sum()), int((~msi).sum())
    res = {'n': len(ids), 'n_MSI': n1, 'n_MSS': n0, 'protein_MSI_mean': float(x[msi].mean()) if n1 else None, 'protein_MSS_mean': float(x[~msi].mean()) if n0 else None}
    if n1 >= 8 and n0 >= 8 and len(ids) >= 40:
        p = mannwhitneyu(x[msi], x[~msi], alternative='two-sided').pvalue; a = auc_low(msi, x)
        res.update(p=float(p), AUC_lower_is_MSI=float(a), PASS=bool(p < 0.001 and a >= 0.85))
    else: res.update(PASS=False, note='NOT TESTABLE')
    # chain (descriptive)
    ch = pd.DataFrame({'case': ids, 'MSI': msi, 'protein': x,
                       'mrna': rn.loc['MLH1', ids].astype(float).values if all(i in rn.columns for i in ids) else np.nan,
                       'meth_beta': me.loc['MLH1', ids].astype(float).values if all(i in me.columns for i in ids) else np.nan})
    ch.to_csv(f'{O}/b1a_chain.csv', index=False)
    for a_, b_ in [('meth_beta', 'mrna'), ('mrna', 'protein'), ('meth_beta', 'protein')]:
        k = ch[[a_, b_]].dropna(); res[f'spearman_{a_}_{b_}'] = float(spearmanr(k[a_], k[b_])[0]); res[f'n_{a_}_{b_}'] = len(k)
    dump('b1a', res)

if part == 'b':
    X, C = series('GSE39582'); C = C[C['dataset'] != 'Non Tumoral']
    pb = [p for p in probes_for('MLH1') if p in X.index]; res = {'MLH1_probes': pb}
    v = X.loc[pb, C.index].mean(0)
    mm = C['mmr.status']; sel = mm.isin(['dMMR', 'pMMR'])
    d = v[sel & (mm == 'dMMR')].values; pm = v[sel & (mm == 'pMMR')].values
    p = mannwhitneyu(d, pm, alternative='two-sided').pvalue
    res['B1b'] = dict(n_dMMR=len(d), n_pMMR=len(pm), mean_dMMR=float(d.mean()), mean_pMMR=float(pm.mean()), p=float(p), AUC_lower_is_dMMR=float(auc_low(np.r_[np.ones(len(d)), np.zeros(len(pm))], np.r_[d, pm])), PASS=bool(p < 0.001 and d.mean() < pm.mean()))
    k = C[C['mmr.status'].isin(['dMMR', 'pMMR']) & C['cimp.status'].isin(['+', '-'])]
    t = pd.crosstab(k['mmr.status'], k['cimp.status']).reindex(index=['dMMR', 'pMMR'], columns=['+', '-']).fillna(0).astype(int)
    orr, pf = fisher_exact(t.values)
    res['B1c'] = dict(table=t.to_dict(), OR=float(orr), p=float(pf), PASS=bool(pf < 0.001 and orr > 1))
    pd.DataFrame({'gsm': C.index, 'mmr': mm.values, 'cimp': C['cimp.status'].values, 'MLH1_mrna': v.values}).to_csv(f'{O}/b1bc_samples.csv', index=False)
    dump('b1bc', res)

if part == 'd':
    X, C = series('GSE62254')
    s = pd.read_excel(f'{D}/meta/acrg_supp/MOESM30_ESM.xlsx', sheet_name='Figure 1b top')
    eb = s.set_index('sample')['EBV']; C['pt'] = C['patient'].astype(int)
    C = C[C.pt.isin(eb.index)]; ebv = eb.reindex(C.pt).values.astype(int) == 1
    res = {'n': len(C), 'n_EBV': int(ebv.sum())}; rows = {}
    for g in ['CD274', 'PDCD1LG2']:
        pb = [p for p in probes_for(g) if p in X.index]; v = X.loc[pb, C.index].mean(0).values
        p1 = mannwhitneyu(v[ebv], v[~ebv], alternative='greater').pvalue; p2 = mannwhitneyu(v[ebv], v[~ebv]).pvalue
        res[g] = dict(probes=pb, EBV_mean=float(v[ebv].mean()), other_mean=float(v[~ebv].mean()), p_one_sided_higher=float(p1), p_two_sided=float(p2), AUC=float(roc_auc_score(ebv, v)), PASS=bool(p1 < 0.01 and v[ebv].mean() > v[~ebv].mean()))
        rows[g] = v
    res['PASS_both'] = bool(res['CD274']['PASS'] and res['PDCD1LG2']['PASS'])
    pd.DataFrame({'gsm': C.index, 'patient': C.pt.values, 'EBV': ebv.astype(int), **rows}).to_csv(f'{O}/b1d_samples.csv', index=False)
    dump('b1d', res)

if part == 'e':
    X, C = series('GSE36278'); C = C[C['tissue'].str.contains('glioblastoma')]
    X = X[C.index].dropna(axis=0); top = X.var(1).sort_values(ascending=False).index[:5000]
    M = X.loc[top].values.T; M = M - M.mean(0); U, S, Vt = np.linalg.svd(M, full_matrices=False); pc = U[:, 0] * S[0]
    lab = KMeans(2, n_init=10, random_state=0).fit_predict(pc.reshape(-1, 1)); mut = (C['idh1 status'] == 'MUT').values
    mutcl = int(mut[lab == 1].mean() > mut[lab == 0].mean()); call = (lab == mutcl)
    acc = float((call == mut).mean()); bal = float(balanced_accuracy_score(mut, call))
    res = dict(n=len(C), n_MUT=int(mut.sum()), n_WT=int((~mut).sum()), accuracy=acc, balanced_accuracy=bal, AUC_PC1=float(max(roc_auc_score(mut, pc), 1 - roc_auc_score(mut, pc))), var_explained_PC1=float(S[0] ** 2 / (S ** 2).sum()), PASS=bool(acc >= 0.90 and bal >= 0.90))
    res['by_subgroup_called_mutant'] = pd.crosstab(C['dna methylation subgroup'], call).to_dict()
    pd.DataFrame({'gsm': C.index, 'idh1': C['idh1 status'].values, 'subgroup': C['dna methylation subgroup'].values, 'PC1': pc, 'called_mutant': call}).to_csv(f'{O}/b1e_samples.csv', index=False)
    dump('b1e', res)

if part == 'f':
    R = f'{D}/meta/prad_eururol_2017/'
    e = pd.read_csv(R + 'data_mrna_seq_fpkm.txt', sep='\t', low_memory=False); e = e.drop_duplicates('Hugo_Symbol').set_index('Hugo_Symbol')
    e = e.drop(columns=[c for c in ['Entrez_Gene_Id'] if c in e.columns]); x = np.log2(e.loc['ERG'].astype(float) + 1)
    sv = pd.read_csv(R + 'data_sv.txt', sep='\t')
    pos = set(sv[((sv.Site1_Hugo_Symbol == 'ERG') | (sv.Site2_Hugo_Symbol == 'ERG')) & (sv.DNA_support == 'Yes')].Sample_Id)
    y = np.array([s in pos for s in x.index]); res = dict(n=len(y), n_fusion=int(y.sum()), samples_in_sv_not_in_expr=sorted(pos - set(x.index)))
    if y.sum() >= 8 and (~y).sum() >= 8:
        a = float(roc_auc_score(y, x.values)); res.update(AUC=a, PASS=bool(a >= 0.95))
    else: res.update(PASS=False, note='NOT TESTABLE')
    pd.DataFrame({'sample': x.index, 'ERG_log2fpkm1': x.values, 'ERG_DNA_fusion': y.astype(int)}).to_csv(f'{O}/b1f_samples.csv', index=False)
    dump('b1f', res)
