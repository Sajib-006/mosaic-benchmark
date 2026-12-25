#!/usr/bin/env python3
"""v217 Amendment 1 (prereg section 9): label-only check of the new candidate rows E12-E16, X13-X17. Labels and which omics are measured only.
Outputs: artifacts/bench_v217/label_check_v217_a1.json, overlap_v217_a1.json, data/mech_v217/cand_labels_a1.csv.gz (and copies in docs/mech_v217)."""
import sys, json, datetime
import numpy as np, pandas as pd
from pathlib import Path
ROOT = Path('/mnt/disk/sajibacharjeedip/projects/MOSAIC'); sys.path.insert(0, str(ROOT / 'scripts'))
import check_labels_v214 as C
import check_labels_v217 as K
TODAY = datetime.date.today().isoformat(); blca = pd.read_csv(ROOT / 'data/mech_v217/blca_table_s1_labels.csv').set_index('patient')
# (name, cancer, class, kind, tier-doc, getter)
def blca_col(c): return lambda: (blca[c].astype(str), 'GDC blca_2017 Table_S1 Master table ' + c)
def nsd1():
    sid = 'hnsc_tcga_pan_can_atlas_2018'; ids = C.get(f'/sample-lists/{sid}_sequenced/sample-ids')
    m = pd.DataFrame(C.post(f'/molecular-profiles/{sid}_mutations/mutations/fetch?projection=SUMMARY', {'sampleListId': f'{sid}_sequenced', 'entrezGeneIds': [64324]}))
    m.to_csv(K.RAW / f'nsd1_mut_{TODAY}.csv', index=False); mut = set(m.sampleId); s = pd.Series({i: ('mut' if i in mut else 'wt') for i in ids}); return C.prim(s.copy()), 'cBioPortal hnsc pancan MC3 NSD1 non-silent'
def cb(sid, att): return lambda: (K.clinattr(sid, att), f'cBioPortal {sid} {att}')
def pcpg():
    s = K.clinattr('pcpg_tcga_pan_can_atlas_2018', 'TUMOR_TYPE'); return s.map(lambda v: 'pheo' if v == 'Pheochromocytoma' else ('para' if 'Paraganglioma' in v else 'other')).where(~s.isna()), 'cBioPortal pcpg pancan TUMOR_TYPE'
def cdr_grade():
    c = pd.read_csv(K.XD / 'Survival_SupplementalTable_S1_20171025_xena_sp', sep='\t'); c = c[~c._PATIENT.duplicated()].set_index('_PATIENT'); c = c[c['cancer type abbreviation'] == 'STAD']; return c['histological_grade'].dropna().astype(str), 'TCGA CDR histological_grade STAD'
def sub_ucec():
    sub = pd.read_csv(K.XD / 'TCGASubtype.20170308.tsv.gz', sep='\t').set_index('sampleID'); return C.prim(sub['Subtype_mRNA'].dropna().copy()), 'TCGASubtype Xena Subtype_mRNA'
NEW = [('r_blca_hyper', 'BLCA', 'epigenetic', blca_col('hyper')), ('r_blca_hypo', 'BLCA', 'epigenetic', blca_col('hypo')), ('r_hnsc_nsd1', 'HNSC', 'epigenetic', nsd1),
       ('r_stad_mlh1', 'STAD', 'epigenetic', cb('stad_tcga_pub', 'MLH1_SILENCING')), ('r_ucec_mlh1', 'UCEC', 'epigenetic', cb('ucec_tcga_pub', 'MLH1_SILENCING')),
       ('r_blca_mrna17', 'BLCA', 'expression', blca_col('mrna17')), ('r_pcpg_hist', 'PCPG', 'expression', pcpg), ('r_ucec_mrna', 'UCEC', 'expression', sub_ucec),
       ('r_ucec_grade', 'UCEC', 'expression', cb('ucec_tcga_pan_can_atlas_2018', 'GRADE')), ('r_stad_grade', 'STAD', 'expression', cdr_grade)]
KEEPV = {'r_ucec_grade': ['G1', 'G2', 'G3'], 'r_stad_grade': ['G1', 'G2', 'G3'], 'r_pcpg_hist': ['pheo', 'para']}
CIRC = {'r_blca_hyper', 'r_blca_hypo', 'r_stad_mlh1', 'r_ucec_mlh1', 'r_blca_mrna17', 'r_ucec_mrna'}
cancer_of, keep = C.have3(); rows, labs = [], {}
def finalize(s, cancer):
    s = s.dropna().astype(str); s = s[~s.str.contains(K.CLEAN + r'|^ND$', case=False, regex=True)]; return s[s.index.isin(set(cancer_of.index[cancer_of == cancer]))]
for name, cancer, cls, g in NEW:
    s, src = g(); s = finalize(s, cancer)
    if name in KEEPV: s = s[s.isin(KEEPV[name])]
    if name == 'r_blca_mrna17': s = s
    lab0 = len(s); s3 = s[s.index.isin(keep)]; vc = s3.value_counts(); fin = s3[s3.isin(vc[vc >= 25].index)]; cov = round(len(s3) / max(lab0, 1), 3); tier = 'A' if cov >= .9 else ('B' if cov >= .65 else 'none')
    r = {'task': name, 'cancer': cancer, 'class': cls, 'source': src, 'labelled': lab0, 'n_all3': int(len(s3)), 'coverage': cov, 'tier': tier, 'classes_all3': {str(a): int(b) for a, b in vc.items()},
         'n_final': int(len(fin)), 'k_final': int(fin.nunique()), 'size_ok': bool(len(fin) >= 150 and fin.nunique() >= 2), 'classes_final': {str(a): int(b) for a, b in fin.value_counts().items()}, 'circular': name in CIRC}
    rows.append(r); labs[name] = (s, fin); print(name, src, '| n', r['n_final'], 'k', r['k_final'], 'cov', cov, tier, r['classes_final'], flush=True)
# the 18 kept tasks of section 8.3
tl = json.loads((ROOT / 'docs/mech_v217/task_list_v217.json').read_text()); L = pd.read_csv(ROOT / 'data/mech_v217/cand_labels.csv.gz'); old_fin = {}
for k in tl['kept']:
    s = L[L.task == k['task']].set_index('patient').label.astype(str); s3 = s[s.index.isin(keep)]; vc = s3.value_counts(); old_fin[k['task']] = (k['cancer'], s3[s3.isin(vc[vc >= 25].index)])
pd.concat([pd.DataFrame({'task': n, 'patient': s.index, 'label': s.values, 'download_date': TODAY}) for n, (s, f) in labs.items()]).to_csv(K.LABD / 'cand_labels_a1.csv.gz', index=False)
earlier = ['brca_tcga', 'lgg', 'kipan', 'ucec', 'stad', 'coadread', 'prad', 'hnsc', 'f_thca_hist', 'f_thca_cna', 'f_lihc_grade', 'f_lihc_cna', 'f_sarc_hist', 'f_sarc_tp53', 'f_paad_grade', 'f_paad_tp53', 'f_blca_tp53', 'f_cesc_grade', 'f_cesc_pik3ca',
           'm_hnsc_ccnd1', 'm_blca_cdkn2a', 'm_prad_pten', 'm_lihc_myc', 'm_lgg_tert', 'm_lgg_idh', 'm_pcpg_meth', 'm_thca_meth', 'm_lihc_meth', 'm_hnsc_meth', 'm_blca_pap', 'm_prad_gleason', 'm_kirp_type', 'm_hnsc_grade', 'm_thca_mrna', 'd_hnsc_egfr', 'd_blca_e2f3', 'd_prad_rb1', 'd_paad_cdkn2a', 'd_lgg_codel', 'd_lihc_8p']
E = {}
for e in earlier:
    z = np.load(K.SETS / f'{e}.npz', allow_pickle=True); E[e] = pd.Series(z['y'].astype(str), index=z['ids'].astype(str))
ov = []
for r in rows:
    if not r['size_ok']: continue
    a = labs[r['task']][1]
    for e, ys in E.items():
        n, v1, v0 = K.cv(a, ys)
        if n >= 50: ov.append({'a': r['task'], 'b': e, 'n_shared': n, 'V': v1, 'V_nocorr': v0})
    for t, (c, f) in old_fin.items():
        if c == r['cancer']:
            n, v1, v0 = K.cv(a, f)
            if n >= 50: ov.append({'a': r['task'], 'b': t, 'n_shared': n, 'V': v1, 'V_nocorr': v0})
    for r2 in rows:
        if r2['task'] > r['task'] and r2['cancer'] == r['cancer'] and r2['size_ok']:
            n, v1, v0 = K.cv(a, labs[r2['task']][1])
            if n >= 50: ov.append({'a': r['task'], 'b': r2['task'], 'n_shared': n, 'V': v1, 'V_nocorr': v0})
for f, o in [('label_check_v217_a1.json', rows), ('overlap_v217_a1.json', ov)]:
    (K.OUT / f).write_text(json.dumps(o, indent=1, default=str)); (ROOT / 'docs/mech_v217' / f).write_text(json.dumps(o, indent=1, default=str))
print('overlap pairs', len(ov))
