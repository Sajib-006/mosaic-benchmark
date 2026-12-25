#!/usr/bin/env python3
"""v222 analysis 2b builder (docs/PREREG_v222_standard.md 3.3). Labels and omics only, no model.
Rule: tasks whose labelled patients with all three omics are below 0.90 of all labelled patients, with at least 30 more labelled patients who have mRNA and miss one or both
other omics. Checked: every task with stored coverage below 0.90 (counts files) and the design sets ucec, stad, coadread, kipan, lgg, prad, hnsc (coverage computed here).
For each task that passes, writes sets/a_<task>.npz with ONLY the added patients (ids, y, the three blocks on the same columns as the complete-case set with NaN where an omic
is missing, and a mask n x 3 in the order mrna, meth, mirna); missing_v222.load_allpat appends them after the complete-case rows, so the stored fold indices stay valid.
Added patients come only from the label file (label source of the task), never chosen by any score. Classes are the classes of the stored set.
Usage: build_allpat_v222.py [--check-only]"""
import json, sys
import numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import check_labels_v214 as CL
import build_fresh_v208 as B
import build_mech_v217 as M17
import bench_data_v193 as BD
ROOT = BD.ROOT; SETS = B.SETS; D = B.D; DOC = ROOT / 'docs/allpat_v222'; MINEXTRA = 30
STUDIES = {'ucec': ['ucec'], 'stad': ['stad'], 'coadread': ['coadread'], 'kipan': ['kich', 'kirc', 'kirp'], 'lgg': ['lgg'], 'prad': ['prad'], 'hnsc': ['hnsc']}
R_TASKS = ['r_ucec_meth', 'r_stad_lauren', 'r_brca_lobular', 'r_ucec_mrna', 'r_ucec_grade', 'r_stad_grade']


def design_labels():
    """Same label code as build_bench_v192.main (labels only)."""
    sub = pd.read_csv(D / 'xena/TCGASubtype.20170308.tsv.gz', sep='\t'); sub = sub[sub.sampleID.str[13:15] == '01']; sub.index = sub.sampleID.str[:12]
    ph = pd.read_csv(D / 'xena/TCGA_phenotype_denseDataOnlyDownload.tsv.gz', sep='\t'); ph = ph[ph['sample'].str[13:15] == '01']; ph.index = ph['sample'].str[:12]
    cdr = pd.read_csv(D / 'xena/Survival_SupplementalTable_S1_20171025_xena_sp', sep='\t'); cdr.index = cdr._PATIENT; cdr = cdr[~cdr.index.duplicated()]
    dis = ph['_primary_disease']; sel = sub.Subtype_Selected.str.split('.', n=1).str[1]; gi = {'CIN': 'CIN', 'HM-indel': 'MSI', 'GS': 'GS', 'EBV': 'EBV', 'HM-SNV': 'POLE'}
    L = {'kipan': pd.concat([pd.Series(c.upper(), index=cdr.index[cdr['cancer type abbreviation'] == c.upper()]) for c in ['kich', 'kirc', 'kirp']]),
         'lgg': cdr.loc[cdr['cancer type abbreviation'] == 'LGG', 'histological_grade'].where(lambda x: x.isin(['G2', 'G3'])).dropna(),
         'ucec': sel[sub.Subtype_Selected.str.startswith('UCEC.', na=False) & (sel != 'NA')],
         'stad': sel[sub.Subtype_Selected.str.startswith('GI.', na=False) & dis.reindex(sub.index).eq('stomach adenocarcinoma')].map(gi),
         'coadread': sel[sub.Subtype_Selected.str.startswith('GI.', na=False) & dis.reindex(sub.index).isin(['colon adenocarcinoma', 'rectum adenocarcinoma'])].map(gi),
         'prad': sel[sub.Subtype_Selected.str.startswith('PRAD.', na=False)], 'hnsc': sel[sub.Subtype_Selected.str.startswith('HNSC.', na=False)]}
    return {k: v.dropna()[~v.dropna().index.duplicated()].astype(str) for k, v in L.items()}


def take(frame, ids, cols):
    """Rows ids (NaN where the patient is not in the frame) on the stored columns. The mRNA frame has a duplicate gene label, and the stored columns are a subsequence of the frame
    columns (the build kept a boolean mask), so columns are matched in order by position."""
    fc = np.asarray(frame.columns.astype(str)); cols = np.asarray(cols); pos = []; j = 0
    for i, c in enumerate(fc):
        if j < len(cols) and c == cols[j]: pos.append(i); j += 1
    assert j == len(cols), 'stored columns are not a subsequence of the frame columns'
    X = np.full((len(ids), len(cols)), np.nan, np.float32); have = [k for k, p in enumerate(ids) if p in frame.index]
    if have: X[have] = frame.loc[[ids[k] for k in have]].to_numpy(np.float32)[:, pos]
    return X


def main():
    check_only = '--check-only' in sys.argv; DOC.mkdir(parents=True, exist_ok=True)
    rna, mir = B.omics(); print('omics loaded', rna.shape, mir.shape, flush=True)
    if not B.reproduce(rna, mir): print('REPRODUCTION CHECK FAILED: stop'); sys.exit(1)
    cancer_of, _ = CL.have3(); L = pd.concat([pd.read_csv(ROOT / 'data/mech_v217/cand_labels.csv.gz'), pd.read_csv(ROOT / 'data/mech_v217/cand_labels_a1.csv.gz')])
    tl = {k['task']: k for k in json.loads((ROOT / 'docs/mech_v217/task_list_v217_a1.json').read_text())['kept']}; DL = design_labels(); info = {}; cache = {}
    def meth(study):
        if study not in cache: cache[study] = B.meth_from_cache(study)
        return cache[study]
    for name in R_TASKS + list(STUDIES):
        z = np.load(SETS / f'{name}.npz', allow_pickle=True); cc_ids = set(z['ids'].astype(str)); classes = set(np.unique(z['y'].astype(str)))
        if name in R_TASKS:
            k = tl[name]; s = L[L.task == name].set_index('patient').label.astype(str); s = s[~s.index.duplicated()]; s = s[s.index.isin(set(cancer_of.index[cancer_of == k['cancer']]))]
            M = meth(M17.STUDY[k['cancer']])
        else:
            s = DL[name]; M = pd.concat([meth(x) for x in STUDIES[name]]); M = M[~M.index.duplicated()]
        lab0 = len(s); have = set(rna.index) & set(mir.index) & set(M.index); cov = sum(p in have for p in s.index) / max(lab0, 1)
        n_cc_lab = sum((p in have) and (s[p] in classes) for p in s.index)
        extra = [p for p in s.index if p in rna.index and p not in cc_ids and s[p] in classes and not (p in have)]
        info[name] = {'labelled': lab0, 'coverage_all3': round(cov, 3), 'n_cc_set': len(cc_ids), 'n_cc_labelled_in_classes': n_cc_lab, 'extra_with_mrna': len(extra),
                      'extra_with_mrna_and_one_other': int(sum((p in M.index) or (p in mir.index) for p in extra)), 'passes': bool(cov < 0.90 and len(extra) >= MINEXTRA)}
        print(name, json.dumps(info[name]), flush=True)
        if info[name]['passes'] and not check_only:
            cols = {o: z[f'{o}_cols'].astype(str) for o in ('mrna', 'meth', 'mirna')}; ids = sorted(extra)
            bl = {'mrna': take(rna, ids, cols['mrna']), 'meth': take(M, ids, cols['meth']), 'mirna': take(mir, ids, cols['mirna'])}
            mask = np.array([[p in rna.index, p in M.index, p in mir.index] for p in ids])
            np.savez_compressed(SETS / f'a_{name}.npz', ids=np.asarray(ids), y=s.loc[ids].to_numpy().astype(str), mask=mask, **{f'{o}_X': v for o, v in bl.items()})
            info[name]['written'] = f'sets/a_{name}.npz'; info[name]['classes_added'] = s.loc[ids].value_counts().to_dict(); info[name]['mask_counts'] = mask.sum(0).tolist()
    (DOC / 'counts_allpat_v222.json').write_text(json.dumps(info, indent=2, default=int)); print('tasks that pass:', [k for k, v in info.items() if v['passes']])


if __name__ == '__main__':
    main()
