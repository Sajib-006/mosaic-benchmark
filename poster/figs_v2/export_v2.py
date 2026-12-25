#!/usr/bin/env python3
"""Server step for poster figs_v2. Old cohorts only (never f_* sets). CPU only.
1) driver strength per cohort from TRAINING rows only (folds 0-9 of the shared 5x5 scheme):
   per class, best single-feature one-vs-rest AUC over all mRNA, promoter-methylation gene and miRNA features (oriented: max(AUC, 1-AUC)); mean over classes, then over folds.
2) per-sample values for the biology panels. Output: artifacts/bench_v212/figs_v2/*.csv"""
import sys, json, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import rankdata
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[2] / 'scripts'))
import bench_data_v193 as BD
ROOT = Path(str(__import__('pathlib').Path(__file__).resolve().parents[2])); CA = ROOT / 'artifacts/bench_v212/biomarkers/_cache'; OUT = ROOT / 'artifacts/bench_v212/figs_v2'; OUT.mkdir(parents=True, exist_ok=True)
COH = sys.argv[1].split(',') if len(sys.argv) > 1 else ['prad', 'hnsc', 'ucec', 'stad', 'coadread', 'kipan', 'lgg', 'brca_tcga', 'brca']
assert not any(c.startswith('f_') for c in COH)

def best_auc(R, pos):
    """max over features of max(AUC,1-AUC) for one class vs rest; R = column ranks of training rows"""
    n1 = pos.sum(); n0 = len(pos) - n1
    a = (R[pos].sum(0) - n1 * (n1 + 1) / 2) / (n1 * n0); a = np.maximum(a, 1 - a)
    return float(a.max()), int(a.argmax())

rows = []
for c in COH:
    if c == 'brca':
        blocks, y, _ = BD.load('brca'); blocks = {k: np.nan_to_num(v) for k, v in blocks.items()}
    else:
        d = np.load(CA / f'{c}.npz', allow_pickle=True); y = d['y'].astype(str); blocks = {'mrna': d['mrna'], 'meth': d['meth_gene'], 'mirna': d['mirna']}
    cls = np.unique(y); folds = BD.folds(c, y)[:10]
    for fi, (tr, te) in enumerate(folds):
        tr = np.asarray(tr)
        RK = {o: rankdata(blocks[o][tr].astype(np.float32), axis=0) for o in blocks}
        for k in cls:
            pos = (y[tr] == k)
            best = {o: best_auc(RK[o], pos)[0] for o in blocks}
            rows.append({'cohort': c, 'fold': fi, 'class': k, 'n_train_pos': int(pos.sum()), **{f'best_{o}': v for o, v in best.items()}, 'best_all': max(best.values())})
    print(c, 'done', flush=True)
tag = sys.argv[2] if len(sys.argv) > 2 else 'all'
df = pd.DataFrame(rows); df.to_csv(OUT / f'driver_strength_perfold_{tag}.csv', index=False); sys.exit(0) if tag != 'all' else None
cl = df.groupby(['cohort', 'class'])[['best_mrna', 'best_meth', 'best_mirna', 'best_all']].mean().reset_index(); cl.to_csv(OUT / 'driver_strength_by_class.csv', index=False)
co = cl.groupby('cohort').agg(n_classes=('class', 'size'), mean_best_auc=('best_all', 'mean'), share_classes_gt095=('best_all', lambda v: float((v > 0.95).mean())), mean_best_mrna=('best_mrna', 'mean')).reset_index()
co.to_csv(OUT / 'driver_strength_by_cohort.csv', index=False); print(co)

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
print('export done')
