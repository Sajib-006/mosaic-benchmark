#!/usr/bin/env python3
"""v208: build the fresh hold-out benchmark F (docs/PLAN_v208_fresh_benchmark.md, section 2). Mirrors build_bench_v192.py; labels come from the task bank
(data/taskbank_v199/labels.csv). Only labels and feature counts are printed; no model is run.
Step 1 (must pass, else stop): rebuild prad and hnsc from the same inputs and compare with the stored sets/prad.npz and sets/hnsc.npz.
Step 2: for each of the 11 tasks: label cleaning (rule 3), intersect patients with the three omics, drop classes < 25 patients, require n >= 150, k >= 2 and
the share of labelled patients with all three omics >= 0.90, keep columns measured in >= 90% of the cohort, write sets/<name>.npz and the shared 5 x 5 fold file."""
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'scripts'))
from build_bench_v192 import D, xena
import bench_data_v193 as BD

ROOT = BD.ROOT; SETS = D / 'sets'; CACHE = ROOT / 'data/pretrain_v198/meth_cache'; LAB = ROOT / 'data/taskbank_v199/labels.csv'; MINCLS, MINN, MINCOV = 25, 150, 0.90
UPS = {"Pleomorphic 'MFH' / Undifferentiated pleomorphic sarcoma": 'UPS', 'Undifferentiated Pleomorphic Sarcoma (UPS)': 'UPS'}
TASKS = {  # set name: (bank task, study (methylation cache), synonym merge, labels to drop)
    'f_thca_hist': ('THCA:histological_type', 'thca', {}, []), 'f_thca_cna': ('THCA:Subtype_CNA', 'thca', {}, []),
    'f_lihc_grade': ('LIHC:histological_grade', 'lihc', {}, []), 'f_lihc_cna': ('LIHC:Subtype_CNA', 'lihc', {}, []),
    'f_sarc_hist': ('SARC:histological_type', 'sarc', UPS, []), 'f_sarc_tp53': ('SARC:mut_TP53', 'sarc', {}, []),
    'f_paad_grade': ('PAAD:histological_grade', 'paad', {}, []), 'f_paad_tp53': ('PAAD:mut_TP53', 'paad', {}, []),
    'f_blca_tp53': ('BLCA:mut_TP53', 'blca', {}, []), 'f_cesc_grade': ('CESC:histological_grade', 'cesc', {}, ['GX']), 'f_cesc_pik3ca': ('CESC:mut_PIK3CA', 'cesc', {}, [])}


def meth_from_cache(study):
    z = np.load(CACHE / f'{study}.npz', allow_pickle=True); X = pd.DataFrame(z['X'], index=z['ids'].astype(str), columns=z['probes'].astype(str))
    X = X[~X.index.duplicated()]; return X.reindex(sorted(X.columns), axis=1).astype(np.float32)   # same order as groupby(key).mean() in build_bench_v192.meth()


def omics():
    rna = xena(D / 'xena/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz'); mir = xena(D / 'xena/pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena.gz')
    if np.nanmax(rna.to_numpy()) > 100: rna = np.log2(rna.clip(lower=0) + 1)
    if np.nanmax(mir.to_numpy()) > 100: mir = np.log2(mir.clip(lower=0) + 1)
    return rna, mir


def blocks(ids, rna, mir, M):
    b = {'mrna': rna.loc[ids], 'meth': M.loc[ids], 'mirna': mir.loc[ids]}; return {k: v.loc[:, v.notna().mean(0) >= 0.9] for k, v in b.items()}


def reproduce(rna, mir):
    for name in ['prad', 'hnsc']:
        z = np.load(SETS / f'{name}.npz', allow_pickle=True); ids = list(z['ids']); M = meth_from_cache(name); b = blocks(ids, rna, mir, M)
        for o in ['mrna', 'meth', 'mirna']:
            cols = np.asarray(b[o].columns.astype(str)); ok_cols = len(cols) == len(z[f'{o}_cols']) and (cols == z[f'{o}_cols'].astype(str)).all()
            ok_val = ok_cols and np.allclose(b[o].to_numpy(np.float32), z[f'{o}_X'], atol=1e-6, equal_nan=True)
            print(f'  reproduce {name} {o}: columns {"ok" if ok_cols else "DIFFER"} ({len(cols)} vs {len(z[f"{o}_cols"])}), values {"ok" if ok_val else "DIFFER"}', flush=True)
            if not (ok_cols and ok_val): return False
    return True


def main():
    rna, mir = omics(); print('omics loaded', rna.shape, mir.shape, flush=True)
    if not reproduce(rna, mir): print('REPRODUCTION CHECK FAILED: stop (see plan section 2, step 1)'); sys.exit(1)
    print('reproduction check passed', flush=True); L = pd.read_csv(LAB); info = {}; cache = {}
    for name, (task, study, merge, drop) in TASKS.items():
        s = L[L.task == task].set_index('patient').label.astype(str); s = s[~s.isin(drop)].replace(merge); lab0 = len(s)
        if study not in cache: cache[study] = meth_from_cache(study)
        M = cache[study]; have = set(rna.index) & set(mir.index) & set(M.index); cov = sum(p in have for p in s.index) / max(lab0, 1)
        s = s[[p in have for p in s.index]]; vc = s.value_counts(); dropped = vc[vc < MINCLS].to_dict(); s = s[s.isin(vc[vc >= MINCLS].index)]
        ids = sorted(s.index); k = s.nunique()
        if cov < MINCOV or len(ids) < MINN or k < 2: print(f'  SKIP {name}: coverage {cov:.2f}, n {len(ids)}, k {k}'); info[name] = {'skipped': True, 'coverage': cov, 'n': len(ids), 'k': k}; continue
        b = blocks(ids, rna, mir, M); y = s.loc[ids].to_numpy().astype(str)
        np.savez_compressed(SETS / f'{name}.npz', ids=np.asarray(ids), y=y, **{f'{o}_X': v.to_numpy(np.float32) for o, v in b.items()}, **{f'{o}_cols': np.asarray(v.columns.astype(str)) for o, v in b.items()})
        BD.folds(name, y)   # writes the shared 5 x 5 stratified fold file (labels only)
        info[name] = {'task': task, 'n': len(ids), 'k': int(k), 'classes': s.loc[ids].value_counts().to_dict(), 'dropped_classes_lt25': dropped, 'coverage_all3': round(cov, 3), 'features': {o: int(v.shape[1]) for o, v in b.items()}}
        print(name, json.dumps(info[name], default=int), flush=True)
    (SETS / 'counts_fresh_v208.json').write_text(json.dumps(info, indent=2, default=int)); (ROOT / 'docs/fresh').mkdir(parents=True, exist_ok=True); (ROOT / 'docs/fresh/counts_fresh_v208.json').write_text(json.dumps(info, indent=2, default=int))


if __name__ == '__main__':
    main()
