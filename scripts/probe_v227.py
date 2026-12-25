#!/usr/bin/env python3
"""v227 step 0 item 10: timing probe. One outer fold of one planted u = 0 label at one size, all rows, on CPU (XGB rows on CPU too, no GPU in this step).
Prints seconds and shapes only. No score is computed. Usage: probe_v227.py ROOT TASK   (TASK is an index into TASKS; one result json per task, skipped if present)"""
import sys, json, time, resource, os
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import v227_lib as L
R = Path(sys.argv[1]); TASK = int(sys.argv[2]); PD = R / 'data/processed/v227'; OUT = R / 'docs/v227/timing'; OUT.mkdir(parents=True, exist_ok=True)
TASKS = [('tcga', n) for n in (250, 500, 1000, 2000, 4000)] + [('single', n) for n in (100, 240)] + [('cptac', n) for n in (100, 300, 800)]
arm, n = TASKS[TASK]; f = OUT / f'{arm}_{n}.json'
if f.exists(): print('have', f); sys.exit(0)
NJ = int(os.environ.get('SLURM_CPUS_PER_TASK', 16)); t0 = time.time()
if arm in ('tcga', 'single'):
    pl = np.load(PD / 'planted_tcga.npz'); cancer = np.load(PD / 'cancer.npy'); order_b = L.TCGA_BLOCKS
    blocks = {k: np.load(PD / f'{k}.npy', mmap_mode='r') for k in order_b}
    if arm == 'tcga':
        name = 'pooled__all__meth_u000_dense_d0'; y = pl[name + '__y'].astype(int); rows = np.arange(len(y)); C = L.onehot(cancer); strata = cancer
    else:
        name = [k[:-3] for k in pl.files if k.startswith('single__BRCA__meth_u000_dense_d0') and k.endswith('__y')][0]; rows = pl[name + '__rows']; y = pl[name + '__y'].astype(int); C = None; strata = y
        blocks = {k: np.asarray(v[rows]) if k != 'meth' else np.asarray(v[rows]) for k, v in blocks.items()}
else:
    pl = np.load(PD / 'planted_cptac.npz'); coh = np.load(PD / 'cptac_cohort.npy'); order_b = L.CPTAC_BLOCKS; blocks = {k: np.load(PD / f'cptac_{k}.npy', mmap_mode='r') for k in order_b}
    name = 'cptac__all__prot_u000_dense_d0'; y = pl[name + '__y'].astype(int); C = L.onehot(coh); strata = coh
folds = L.outer_folds(strata if arm != 'single' else y); tr0, te = folds[0]
if arm == 'tcga': tr0 = tr0  # rows are all patients
order = L.subsample_order(tr0, strata if arm != 'single' else y, y, L.order_seed(0, 0)); tr = np.sort(order[:n]); assert set(tr) <= set(tr0)
print(arm, n, 'label', name, 'train', len(tr), 'test', len(te), 'positives in subsample', int(y[tr].sum()), f'load {time.time() - t0:.0f}s', flush=True)
res = {'arm': arm, 'size': n, 'label': name, 'train': int(len(tr)), 'test': int(len(te)), 'cpus': NJ, 'rows': {}}
for group, xg in (('M', False), ('F', False), ('M', True), ('F', True)):
    tm = {}; t = time.time()
    out = L.fit_fold({k: v for k, v in blocks.items()}, C, y, tr, te, 0, group, order_b, device='cpu', n_jobs=NJ, xgb_only=xg, timing=tm)
    res['rows'].update({k: round(v, 1) for k, v in tm.items() if k != 'prefilter' or not xg}); res['rows'][f'total_{group}{"_xgb" if xg else ""}'] = round(time.time() - t, 1)
    print(group, xg, sorted(out), f'{time.time() - t:.0f}s', flush=True)
res['peak_rss_gb'] = round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 1); res['wall_s'] = round(time.time() - t0, 1)
f.write_text(json.dumps(res, indent=1)); print('done', res['wall_s'], 'peak GB', res['peak_rss_gb'])
