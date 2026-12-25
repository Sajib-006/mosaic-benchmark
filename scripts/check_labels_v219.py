#!/usr/bin/env python3
"""v219 planner label-only check (docs/PREREG_v219.md, section 1). Labels and which omics are measured only.
No omic value is read against any label. No model, no fold file, no score.
Reads: cBioPortal PanCanAtlas mutations and clinical attributes; artifacts/bench_v219/have3_ids.csv (store ids with all 3 omics);
y and ids arrays of earlier sets (labels only). Writes artifacts/bench_v219/label_check_v219.json, overlap_v219.json, cand_labels_v219.csv.gz."""
import sys, json, datetime, collections
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path('/mnt/disk/sajibacharjeedip/projects/MOSAIC'); sys.path.insert(0, str(ROOT / 'scripts'))
import check_labels_v214 as C
from scipy.stats import chi2_contingency
OUT = ROOT / 'artifacts/bench_v219'; OUT.mkdir(parents=True, exist_ok=True); SETS = ROOT / 'data/raw/bench_v192/sets'
H = pd.read_csv(OUT / 'have3_ids.csv'); CAN = dict(zip(H.patient, H.cancer)); KEEP = set(H.patient[H.all3 == 1])
GENES = {'IDH1': 3417, 'IDH2': 3418, 'DNMT3A': 1788, 'TET2': 54790, 'NSD1': 64324, 'SDHA': 6389, 'SDHB': 6390, 'SDHC': 6391, 'SDHD': 6392, 'FH': 2271,
         'MLH1': 4292, 'MSH2': 4436, 'MSH6': 2956, 'PMS2': 5395, 'BRAF': 673, 'SETD2': 29072, 'BAP1': 8314, 'PBRM1': 55193, 'KMT2D': 8085, 'KMT2C': 58508,
         'ARID1A': 8289, 'EZH2': 2146}
INV = {v: k for k, v in GENES.items()}
ST = {'BLCA': 'blca', 'BRCA': 'brca', 'CESC': 'cesc', 'COAD': 'coadread', 'READ': 'coadread', 'ESCA': 'esca', 'HNSC': 'hnsc', 'KIRC': 'kirc', 'KIRP': 'kirp',
      'LGG': 'lgg', 'LIHC': 'lihc', 'LUAD': 'luad', 'LUSC': 'lusc', 'PAAD': 'paad', 'PCPG': 'pcpg', 'PRAD': 'prad', 'SARC': 'sarc', 'STAD': 'stad', 'THCA': 'thca',
      'UCEC': 'ucec', 'CHOL': 'chol', 'SKCM': 'skcm', 'ACC': 'acc', 'UVM': 'uvm', 'MESO': 'meso', 'TGCT': 'tgct', 'THYM': 'thym', 'UCS': 'ucs', 'KICH': 'kich'}
rows = []; labs = {}
def summ(name, cancer, s, cls, note):
    s = s.dropna().astype(str); cs = cancer if isinstance(cancer, (list, tuple)) else [cancer]
    s = s[s.index.map(lambda p: CAN.get(p) in cs)]; lab0 = len(s); s3 = s[s.index.isin(KEEP)]; vc = s3.value_counts()
    fin = s3[s3.isin(vc[vc >= 25].index)]; cov = round(len(s3) / max(lab0, 1), 3)
    r = {'task': name, 'cancer': '+'.join(cs), 'class_by_rule': cls, 'note': note, 'labelled': lab0, 'n_all3': int(len(s3)), 'coverage': cov,
         'tier': 'A' if cov >= .9 else ('B' if cov >= .65 else 'none'), 'classes_all3': {str(a): int(b) for a, b in vc.items()},
         'n_final': int(len(fin)), 'k_final': int(fin.nunique()), 'size_ok': bool(len(fin) >= 150 and fin.nunique() >= 2 and cov >= .65)}
    rows.append(r); labs[name] = fin; print(name, r['cancer'], 'lab', lab0, 'all3', len(s3), 'cov', cov, dict(vc), 'OK' if r['size_ok'] else '', flush=True); return fin
# mutations per study
MUT = {}
for st in sorted(set(ST.values())):
    sid = f'{st}_tcga_pan_can_atlas_2018'; ids = C.get(f'/sample-lists/{sid}_sequenced/sample-ids')
    m = pd.DataFrame(C.post(f'/molecular-profiles/{sid}_mutations/mutations/fetch?projection=SUMMARY', {'sampleListId': f'{sid}_sequenced', 'entrezGeneIds': list(GENES.values())}))
    seq = pd.Index([i for i in ids if i[13:15] == '01']).str[:12].unique()
    if len(m):
        m = m[m.sampleId.str[13:15] == '01'].copy(); m['patient'] = m.sampleId.str[:12]; m['gene'] = m.entrezGeneId.map(INV)
        m = m[m.mutationType.astype(str) != 'Silent']
    MUT[st] = (seq, m); print(st, 'sequenced', len(seq), 'mut rows', len(m), flush=True)
def mutlab(st, genes, hot=None):
    seq, m = MUT[st]; x = m[m.gene.isin(genes)] if len(m) else m
    if hot is not None and len(x): x = x[x.proteinChange.astype(str).str.match(hot)]
    mut = set(x.patient) if len(x) else set(); return pd.Series({p: ('mut' if p in mut else 'wt') for p in seq})
# 1. epigenetic candidates, mutation-defined
for c, st in ST.items():
    if c == 'READ': continue
    cc = ['COAD', 'READ'] if st == 'coadread' else c
    summ(f'{st}_IDH12_hotspot', cc, mutlab(st, ['IDH1', 'IDH2'], r'^(R132|R140|R172)'), 'epigenetic (rule 1, IDH)', 'IDH1 R132 or IDH2 R140/R172 vs rest of sequenced')
    summ(f'{st}_DNMT3A_TET2', cc, mutlab(st, ['DNMT3A', 'TET2']), 'epigenetic (marked, as amendment 1 for LAML)', 'any non-silent DNMT3A or TET2')
    summ(f'{st}_SDHx_FH', cc, mutlab(st, ['SDHA', 'SDHB', 'SDHC', 'SDHD', 'FH']), 'epigenetic (marked, hypermethylator)', 'somatic only')
summ('hnsc_NSD1_full', 'HNSC', mutlab('hnsc', ['NSD1']), 'epigenetic (marked, lead decision 9.9)', 'as r_hnsc_nsd1 in v217')
for c, st, g in [('KIRC', 'kirc', 'SETD2'), ('KIRC', 'kirc', 'BAP1'), ('KIRC', 'kirc', 'PBRM1'), ('UCEC', 'ucec', 'ARID1A'), ('STAD', 'stad', 'ARID1A'), ('BLCA', 'blca', 'KMT2D'),
                 ('BLCA', 'blca', 'ARID1A'), ('HNSC', 'hnsc', 'KMT2D'), ('LUSC', 'lusc', 'KMT2D'), ('BLCA', 'blca', 'KMT2C'), ('UCEC', 'ucec', 'KMT2D'), ('LUAD', 'luad', 'KMT2C'),
                 ('PRAD', 'prad', 'KMT2C'), ('LIHC', 'lihc', 'ARID1A'), ('UCEC', 'ucec', 'EZH2')]:
    summ(f'{st}_{g}', c, mutlab(st, [g]), 'not epigenetic by rule 1 (chromatin, rule 4 point mutation)', 'any non-silent')
summ('coadread_BRAF_V600E', ['COAD', 'READ'], mutlab('coadread', ['BRAF'], r'^V600E'), 'outside (rule 4 names BRAF V600E)', 'CIMP-linked')
# 2. clinical: HPV, EBV, MSI
def clin(sid, att, typ):
    d = pd.DataFrame(C.get(f'/studies/{sid}/clinical-data?clinicalDataType={typ}&projection=SUMMARY&pageSize=10000000'))
    x = d[d.clinicalAttributeId == att]; s = x.set_index('patientId' if typ == 'PATIENT' else 'sampleId').value
    return C.prim(s.copy()) if typ == 'SAMPLE' else s
hp = clin('hnsc_tcga_pan_can_atlas_2018', 'SUBTYPE', 'PATIENT')
if not len(hp): hp = clin('hnsc_tcga_pan_can_atlas_2018', 'SUBTYPE', 'SAMPLE')
summ('hnsc_HPV', 'HNSC', hp, 'outside (rule 4: viral other than EBV)', 'PanCan SUBTYPE HNSC_HPV+ vs HNSC_HPV-')
msi = {}
for st, cc in [('ucec', 'UCEC'), ('stad', 'STAD'), ('coadread', ['COAD', 'READ'])]:
    s = clin(f'{st}_tcga_pan_can_atlas_2018', 'MSI_SCORE_MANTIS', 'SAMPLE'); s = pd.to_numeric(s, errors='coerce').dropna()
    lab = s.map(lambda v: 'MSI-H' if v > 0.4 else 'MSS'); msi[st] = lab; summ(f'{st}_MSI_MANTIS', cc, lab, 'epigenetic (rule 1, MSI)', 'MANTIS > 0.4')
    seq, m = MUT[st]; mm = set(m[m.gene.isin(['MLH1'])].patient) if len(m) else set(); mmr = set(m[m.gene.isin(['MLH1', 'MSH2', 'MSH6', 'PMS2'])].patient) if len(m) else set()
    h = lab[lab == 'MSI-H'].index; h = h[h.isin(seq)]
    summ(f'{st}_MSIH_MLH1mut', cc, pd.Series({p: ('MLH1mut' if p in mm else 'MLH1wt') for p in h}), 'epigenetic (MSI split)', 'within MSI-H: MLH1 non-silent vs none')
    summ(f'{st}_MSIH_MMRmut', cc, pd.Series({p: ('MMRmut' if p in mmr else 'MMRwt') for p in h}), 'epigenetic (MSI split)', 'within MSI-H: any MMR gene non-silent vs none')
eb = clin('stad_tcga_pan_can_atlas_2018', 'SUBTYPE', 'PATIENT')
if not len(eb): eb = clin('stad_tcga_pan_can_atlas_2018', 'SUBTYPE', 'SAMPLE')
summ('stad_EBV', 'STAD', eb.map(lambda v: 'EBV' if 'EBV' in str(v) else 'other'), 'epigenetic (rule 1, EBV)', 'PanCan SUBTYPE STAD_EBV vs rest')
# 3. overlap V with every earlier set of the same cancer (labels only)
def cv(a, b):
    j = pd.concat([a.rename('a'), b.rename('b')], axis=1, join='inner')
    if len(j) < 50: return len(j), None
    t = pd.crosstab(j.a, j.b)
    if min(t.shape) < 2: return len(j), 0.0
    chi = chi2_contingency(t, correction=True)[0]; return len(j), round(float(np.sqrt(chi / (len(j) * (min(t.shape) - 1)))), 3)
E = {}
for f in sorted(SETS.glob('*.npz')):
    z = np.load(f, allow_pickle=True); ids = z['ids'].astype(str); y = z['y'].astype(str); s = pd.Series(y, index=ids)
    cans = collections.Counter(CAN.get(p) for p in ids); E[f.stem] = (s, cans.most_common(1)[0][0])
ov = []
for r in rows:
    if r['n_final'] < 100: continue
    a = labs[r['task']]; cs = r['cancer'].split('+')
    for e, (s, c) in E.items():
        if c not in cs and not (e == 'kipan' and 'KIRC' in cs) and not (e == 'coadread' and 'COAD' in cs): continue
        n, v = cv(a, s)
        ov.append({'a': r['task'], 'b': e, 'n_shared': n, 'V': v})
        print('  V', r['task'], e, n, v, flush=True)
# 4. fresh-patient versions: patients that carry no label of the earlier set that fails V
for r in list(rows):
    if r['n_final'] < 100: continue
    bad = [o['b'] for o in ov if o['a'] == r['task'] and o['V'] is not None and o['V'] >= 0.5]
    if not bad: continue
    used = set().union(*[set(E[b][0].index) for b in bad]); a0 = labs[r['task']]
    s = a0[~a0.index.isin(used)]; vc = s.value_counts()
    print('FRESH', r['task'], 'drop patients of', bad, '->', dict(vc), flush=True)
    r['fresh_patients'] = {'excluded_sets': bad, 'classes': {str(k): int(v) for k, v in vc.items()}, 'n': int(len(s)), 'size_ok': bool(len(s) >= 150 and (vc >= 25).sum() >= 2)}
(OUT / 'label_check_v219.json').write_text(json.dumps(rows, indent=1, default=str)); (OUT / 'overlap_v219.json').write_text(json.dumps(ov, indent=1, default=str))
pd.concat([pd.DataFrame({'task': n, 'patient': s.index, 'label': s.values}) for n, s in labs.items()]).to_csv(OUT / 'cand_labels_v219.csv.gz', index=False)
print('done', len(rows), 'candidates', len(ov), 'pairs')
