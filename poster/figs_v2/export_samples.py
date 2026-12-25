#!/usr/bin/env python3
"""Server step for poster figs_v2. Old cohorts only (never f_* sets). CPU only.
1) driver strength per cohort from TRAINING rows only (folds 0-9 of the shared 5x5 scheme):
   per class, best single-feature one-vs-rest AUC over all mRNA, promoter-methylation gene and miRNA features (oriented: max(AUC, 1-AUC)); mean over classes, then over folds.
2) per-sample values for the biology panels. Output: artifacts/bench_v212/figs_v2/*.csv"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import rankdata
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[2] / 'scripts'))
ROOT = Path(str(__import__('pathlib').Path(__file__).resolve().parents[2])); CA = ROOT / 'artifacts/bench_v212/biomarkers/_cache'; OUT = ROOT / 'artifacts/bench_v212/figs_v2'; OUT.mkdir(parents=True, exist_ok=True)
COH = sys.argv[1].split(',') if len(sys.argv) > 1 else ['prad', 'hnsc', 'ucec', 'stad', 'coadread', 'kipan', 'lgg', 'brca_tcga', 'brca']
assert not any(c.startswith('f_') for c in COH)

# biology per-sample tables (old caches only)
d = np.load(CA / 'prad.npz', allow_pickle=True); nm = list(d['mrna_names'])
pd.DataFrame({'class': d['y'], **{g: d['mrna'][:, nm.index(g)] for g in ['ERG', 'ETV1', 'ETV4']}}).to_csv(OUT / 'prad_ets.csv', index=False)
out = []
for c in ['ucec', 'stad', 'coadread']:
    d = np.load(CA / f'{c}.npz', allow_pickle=True); nm = list(d['mrna_names']); gp = (d['goi_gene'] == 'MLH1') & d['goi_prom']
    out.append(pd.DataFrame({'cohort': c, 'class': d['y'], 'mlh1_beta': d['goi_beta'][:, gp].mean(1), 'mlh1_expr': d['mrna'][:, nm.index('MLH1')], 'n_probes': int(gp.sum())}))
pd.concat(out).to_csv(OUT / 'mlh1.csv', index=False)
d = np.load(CA / 'stad.npz', allow_pickle=True); nm = list(d['mrna_names'])
pd.DataFrame({'class': d['y'], 'cimp': d['cimp'], 'CD274': d['mrna'][:, nm.index('CD274')]}).to_csv(OUT / 'stad_ebv.csv', index=False)
print('samples done')
