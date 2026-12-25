#!/usr/bin/env python3
"""v227 step 0 (docs/PREREG_v227.md sections 4 and 6.1; docs/STEP0_CHECKLIST_v227.md items 2 and 3).
Patient set, real-label counts, cells, K0, pilot labels, L11 (tissue source site) and the L1 duplicate check. Reads sample ids, labels and counts.
Only fit: the tissue-source-site model of L11 (labels and ids only). No omic value is compared with a label. Prints counts only.
Usage: python3 labels_v227.py ROOT [--skip-l1]"""
import sys, io, gzip, json, hashlib, collections
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import balanced_accuracy_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import OneHotEncoder

ROOT = Path(sys.argv[1]); SKIP_L1 = '--skip-l1' in sys.argv
XD = ROOT / 'data/raw/bench_v192/xena'; TD = ROOT / 'data/raw/v223/tcga'; CN_FILE = ROOT / 'data/raw/v227/all_thresholded.by_genes_whitelisted.tsv'
if not CN_FILE.exists(): CN_FILE = TD / 'all_thresholded.by_genes_whitelisted.tsv'
OUT = ROOT / 'docs/v227'; LAB = OUT / 'labels'; LAB.mkdir(parents=True, exist_ok=True)
NONSIL = {'Missense_Mutation', 'Nonsense_Mutation', 'Frame_Shift_Ins', 'Frame_Shift_Del', 'In_Frame_Ins', 'In_Frame_Del', 'Splice_Site', 'Translation_Start_Site', 'Nonstop_Mutation'}
CANDS = [('TP53', 'mut'), ('PIK3CA', 'mut'), ('CDKN2A', 'del'), ('KRAS', 'mut'), ('PTEN', 'mut'), ('MYC', 'amp'), ('ARID1A', 'mut'), ('KMT2D', 'mut'), ('CCND1', 'amp'), ('KMT2C', 'mut'),
         ('NF1', 'mut'), ('EGFR', 'amp'), ('FAT1', 'mut'), ('APC', 'mut'), ('ERBB2', 'amp'), ('RB1', 'mut'), ('FBXW7', 'mut'), ('PTEN', 'del'), ('CDKN2A', 'mut'), ('ATRX', 'mut'),
         ('SOX2', 'amp'), ('BRAF', 'mut'), ('NFE2L2', 'mut'), ('CCNE1', 'amp'), ('SMAD4', 'mut'), ('CTNNB1', 'mut'), ('MDM2', 'amp'), ('EGFR', 'mut'), ('PIK3R1', 'mut'), ('RB1', 'del')]
RPPA_PREFIX = {'TP53': ['P53'], 'PTEN': ['PTEN'], 'EGFR': ['EGFR'], 'ERBB2': ['HER2'], 'CCND1': ['CYCLIND1'], 'MYC': ['CMYC'], 'CTNNB1': ['BETACATENIN'], 'RB1': ['RB'], 'CCNE1': ['CYCLINE1'],
               'ARID1A': ['ARID1A'], 'SMAD4': ['SMAD4'], 'NF1': ['NF1'], 'MDM2': ['MDM2'], 'PIK3CA': ['PI3KP110ALPHA'], 'PIK3R1': ['PI3KP85'], 'BRAF': ['BRAF'], 'KRAS': ['KRAS'], 'CDKN2A': ['P16']}
MIN_CLASS, MIN_CANCER_CELLS, MAXLAB = 20, 3, 20
log = {}


def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def header(p):
    op = gzip.open if str(p).endswith('.gz') else open
    with op(p, 'rt') as f: return f.readline().rstrip('\n').split('\t')


# ---------------------------------------------------------------- 2. patient set
def prim(ids): return [s for s in ids if s[13:15] == '01']


H = {'mrna': header(XD / 'EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz')[1:], 'mirna': header(XD / 'pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena.gz')[1:],
     'meth': header(XD / 'pancan_meth450.xena.gz')[1:], 'rppa': pd.read_csv(TD / 'TCGA-RPPA-pancan-clean.txt', sep='\t', usecols=['SampleID']).SampleID.tolist()}
rppa_cols = header(TD / 'TCGA-RPPA-pancan-clean.txt')[2:]
wl = pd.read_csv(TD / 'merged_sample_quality_annotations.tsv', sep='\t', usecols=['aliquot_barcode', 'Do_not_use'], dtype=str)
bad = set(wl[wl.Do_not_use.str.lower() == 'true'].aliquot_barcode.str[:15])
cdr = pd.read_excel(TD / 'TCGA-CDR-SupplementalTableS1.xlsx', sheet_name=0).drop_duplicates('bcr_patient_barcode').set_index('bcr_patient_barcode')
ctype = cdr['type']
layer_samples = {}
for k, ids in H.items():
    d = collections.defaultdict(list)
    for s in prim(ids): d[s[:12]].append(s)
    layer_samples[k] = {p: sorted(v)[0] for p, v in d.items()}
    log[f'header_{k}_samples'] = len(ids); log[f'header_{k}_patients_01'] = len(d)
allp = set.intersection(*[set(v) for v in layer_samples.values()]); log['four_layers_no_whitelist'] = len(allp)
drop = {p for p in allp if any(layer_samples[k][p] in bad for k in layer_samples)}; log['do_not_use_dropped'] = len(drop)
allp -= drop; log['four_layers_after_whitelist'] = len(allp)
nocdr = [p for p in allp if p not in ctype.index]; log['no_cancer_type'] = len(nocdr); allp -= set(nocdr)
cnt = collections.Counter(ctype[p] for p in allp); keep_types = {c for c, n in cnt.items() if n >= 30}
pool = sorted(p for p in allp if ctype[p] in keep_types); log['pool_patients'] = len(pool); log['pool_cancers'] = len(keep_types)
log['patients_by_cancer_all'] = dict(cnt.most_common()); log['cancers_dropped_lt30'] = {c: n for c, n in cnt.items() if n < 30}
big = [c for c in keep_types if cnt[c] >= 300]; log['cancers_ge300'] = {c: cnt[c] for c in sorted(big, key=lambda c: -cnt[c])}
pat = {'rule': 'sample type 01, one sample per patient (first by sorted id), not Do_not_use on any aliquot of that sample, all four layers, cancer type with at least 30 such patients',
       'patients': {p: ctype[p] for p in pool}}
print('patients', {k: log[k] for k in log if not isinstance(log[k], dict)}, flush=True)

# ---------------------------------------------------------------- L1 duplicates (per-gene z-scored mRNA inside each cancer, threshold 0.98)
if not SKIP_L1:
    cols = [layer_samples['mrna'][p] for p in pool]; want = set(cols)
    M = pd.read_csv(XD / 'EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz', sep='\t', index_col=0, usecols=lambda c: c == 'sample' or c in want, dtype={c: np.float32 for c in want}).T
    M = M.loc[cols]; dup = []
    for c in sorted(keep_types):
        idx = [i for i, p in enumerate(pool) if ctype[p] == c]; X = M.values[idx].astype(np.float64); X = np.nan_to_num(X)
        Z = (X - X.mean(0)) / (X.std(0) + 1e-8); Zr = (Z - Z.mean(1, keepdims=True)) / (Z.std(1, keepdims=True) + 1e-8); C = Zr @ Zr.T / Zr.shape[1]; iu = np.triu_indices(len(idx), 1); hit = np.where(C[iu] > 0.98)[0]
        for h in hit: dup.append((pool[idx[iu[0][h]]], pool[idx[iu[1][h]]], float(C[iu][h])))
    log['L1_pairs_above_0.98'] = len(dup); log['L1_pairs'] = dup[:20]; print('L1 pairs above 0.98:', len(dup), flush=True)
    del M
pat_path = OUT / 'patients_v227.json'; pat_path.write_text(json.dumps(pat, indent=0)); log['patients_json_sha256'] = sha(pat_path)

# ---------------------------------------------------------------- 3. calls
genes_mut = {g for g, k in CANDS if k == 'mut'}; genes_cn = {g for g, k in CANDS if k in ('amp', 'del')}
maf = pd.read_csv(TD / 'mc3.v0.2.8.PUBLIC.maf.gz', sep='\t', comment='#', usecols=['Hugo_Symbol', 'Variant_Classification', 'Tumor_Sample_Barcode', 'FILTER'], dtype=str, low_memory=False)
maf = maf[maf.Tumor_Sample_Barcode.str[13:15] == '01']; maf['p'] = maf.Tumor_Sample_Barcode.str[:12]
mset = set(maf.p); log['maf_patients_01'] = len(mset)
ns = maf[maf.Variant_Classification.isin(NONSIL) & maf.Hugo_Symbol.isin(genes_mut)]
MUT = {'all': {g: set(d.p) for g, d in ns.groupby('Hugo_Symbol')}, 'pass': {g: set(d.p) for g, d in ns[ns.FILTER.isin(['PASS', 'wga', 'native_wga_mix'])].groupby('Hugo_Symbol')}}
cn = pd.read_csv(CN_FILE, sep='\t', dtype=str, low_memory=False); cn = cn[cn['Gene Symbol'].isin(genes_cn)].set_index('Gene Symbol')
ccols = sorted(c for c in cn.columns[2:] if c[13:15] == '01'); seen = {}; [seen.setdefault(c[:12], c) for c in ccols]
cn = cn[[seen[p] for p in seen]]; cn.columns = list(seen); cnset = set(seen); log['cn_patients_01'] = len(cnset)
cn = cn.apply(pd.to_numeric)
missing_g = sorted(genes_cn - set(cn.index)); log['cn_genes_missing'] = missing_g
tss = {p: p[5:7] for p in pool}


def build(gene, kind, mutsrc):
    """Returns Series patient -> 0/1 over pool patients in the call set of that data type (rule 1)."""
    if kind == 'mut': ps = [p for p in pool if p in mset]; return pd.Series({p: int(p in mutsrc.get(gene, ())) for p in ps})
    ps = [p for p in pool if p in cnset]; v = cn.loc[gene, ps] if gene in cn.index else pd.Series(dtype=float)
    return pd.Series((v == (2 if kind == 'amp' else -2)).astype(int)) if len(v) else pd.Series(dtype=int)


def evaluate(share_lo, share_hi, mutsrc):
    res = []
    for g, k in CANDS:
        s = build(g, k, mutsrc)
        if not len(s): res.append(dict(label=f'{g}_{k}', gene=g, kind=k, n=0, pos=0, share=0, cells={}, passes=False)); continue
        cells = {}
        for c in sorted(keep_types):
            q = s[[p for p in s.index if ctype[p] == c]]; pos = int(q.sum()); neg = int(len(q) - pos)
            if pos >= MIN_CLASS and neg >= MIN_CLASS: cells[c] = dict(n=int(len(q)), pos=pos, neg=neg)
        share = float(s.mean()); ok = len(cells) >= MIN_CANCER_CELLS and share_lo <= share <= share_hi
        res.append(dict(label=f'{g}_{k}', gene=g, kind=k, n=int(len(s)), pos=int(s.sum()), share=share, cells=cells, passes=bool(ok)))
    taken = [r for r in res if r['passes']][:MAXLAB]
    return res, taken


def k0(taken):
    ncell = sum(len(r['cells']) for r in taken); ctypes = {c for r in taken for c in r['cells']}
    return dict(labels=len(taken), cells=ncell, cancer_types=len(ctypes), cancers_ge300=len(big), fires=bool(len(taken) < 12 or ncell < 50 or len(ctypes) < 12 or len(big) < 6))


res, taken = evaluate(0.04, 0.96, MUT['all']); K = k0(taken); reading = 'main (share 4 to 96 percent)'
log['K0_main'] = K
if len(taken) < 12:
    res_b, taken_b = evaluate(0.02, 0.98, MUT['all']); log['K0_fallbackB'] = k0(taken_b); res, taken, K, reading = res_b, taken_b, log['K0_fallbackB'], 'fallback B (share 2 to 98 percent)'
_, tk_pass = evaluate(0.04, 0.96, MUT['pass']); log['sensitivity_maf_pass_only'] = k0(tk_pass)
log['reading_used'] = reading; log['K0'] = K
print('K0', reading, K, flush=True)
print('sensitivity, MC3 FILTER pass only:', log['sensitivity_maf_pass_only'], flush=True)
rp = {}
for g, pre in RPPA_PREFIX.items(): rp[g] = [c for c in rppa_cols if any(c.upper().startswith(p) for p in pre) and not (g == 'RB1' and not c.upper().startswith('RB_'))]
for r in res: r['rppa_own_antibody'] = rp.get(r['gene'], [])[:6]

# ---------------------------------------------------------------- L11 tissue source site per cell, and label files
tl = []
for i, r in enumerate(res):
    line = f"{r['label']:12s} n={r['n']:5d} pos={r['pos']:5d} share={r['share']:.3f} cells={len(r['cells']):2d} {'PASS' if r['passes'] else 'fail'}"
    print(line, flush=True)
for r in taken:
    s = build(r['gene'], r['kind'], MUT['all']); f = LAB / f"{r['label']}.tsv"
    pd.DataFrame({'patient': s.index, 'cancer': [ctype[p] for p in s.index], 'label': s.values}).to_csv(f, sep='\t', index=False)
    for c, cell in r['cells'].items():
        q = s[[p for p in s.index if ctype[p] == c]]; T = np.array([[tss[p]] for p in q.index]); y = q.values
        oof = np.zeros(len(y), int)
        for a, b in StratifiedKFold(5, shuffle=True, random_state=2026).split(T, y):
            enc = OneHotEncoder(handle_unknown='ignore').fit(T[a]); oof[b] = LogisticRegression(class_weight='balanced', max_iter=1000).fit(enc.transform(T[a]), y[a]).predict(enc.transform(T[b]))
        cell['tss_bal_acc'] = float(balanced_accuracy_score(y, oof)); cell['tss_sites'] = int(len(set(T[:, 0])))
    r['sha256'] = sha(f)
pilot = [r['label'] for r in taken[:8]]; log['pilot_labels'] = pilot
hi = [(r['label'], c) for r in taken for c, v in r['cells'].items() if v['tss_bal_acc'] >= 0.60]; log['L11_cells_ge_0.60'] = len(hi); log['L11_cells'] = hi
log['cells_with_own_rppa_antibody'] = sum(len(r['cells']) for r in taken if r['rppa_own_antibody'])
log['labels'] = {r['label']: {k: r[k] for k in ('n', 'pos', 'share', 'passes', 'cells', 'rppa_own_antibody')} for r in res}
(OUT / 'counts_v227.json').write_text(json.dumps(log, indent=1, default=str))
(OUT / 'tasklist_v227.json').write_text(json.dumps({'rule': f'docs/PREREG_v227.md 6.1, {reading}', 'K0': K, 'pilot_labels': pilot, 'tasks': [dict(label=r['label'], gene=r['gene'], kind=r['kind'], n=r['n'], pos=r['pos'], share=r['share'], cells=r['cells'], rppa_own_antibody=r['rppa_own_antibody'], sha256=r['sha256']) for r in taken]}, indent=1))
print('labels passing', [r['label'] for r in taken]); print('pilot labels', pilot); print('L11 cells at 0.60 or more', len(hi), 'of', K['cells']); print('cells with own RPPA antibody', log['cells_with_own_rppa_antibody'])
print('cancers >=300', log['cancers_ge300']); print('done', flush=True)
