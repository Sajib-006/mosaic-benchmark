#!/usr/bin/env python3
"""v227 A30 timing (docs/STEP0_v227.md section 14): the XGB rows (XGB_M and XGB) on cuda, one outer fold of one planted u = 0 label per size, and one TabPFN-Wide fit at 240 patients with its peak GPU memory.
Same units as scripts/probe_v227.py (which timed all rows on CPU). Prints seconds and shapes only, never a score. One result json per task, skipped if present. Stops starting new tasks after BUDGET_S seconds.
Usage: probe_gpu_v227.py ROOT [BUDGET_S]"""
import sys, json, time, threading, subprocess
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import v227_lib as L
R = Path(sys.argv[1]); BUDGET = float(sys.argv[2]) if len(sys.argv) > 2 else 8000; PD = R / 'data/processed/v227'; OUT = R / 'docs/v227/timing_gpu'; OUT.mkdir(parents=True, exist_ok=True); T0 = time.time()
TASKS = [('single', 100), ('single', 240), ('cptac', 100), ('cptac', 300), ('tcga', 250), ('tcga', 500), ('tcga', 1000), ('cptac', 800), ('tcga', 2000), ('tcga', 4000), ('tabpfn', 240)]
peak = [0]; stop = [False]
def poll():
    while not stop[0]:
        try: peak[0] = max(peak[0], int(subprocess.run(['nvidia-smi', '--query-gpu=memory.used', '--format=csv,noheader,nounits'], capture_output=True, text=True).stdout.split()[0]))
        except Exception: pass
        time.sleep(1.0)
threading.Thread(target=poll, daemon=True).start()
for arm, n in TASKS:
    f = OUT / f'{arm}_{n}.json'
    if f.exists(): print('have', f, flush=True); continue
    if time.time() - T0 > BUDGET: print('budget reached, not starting', arm, n, flush=True); continue
    t0 = time.time(); peak[0] = 0
    if arm in ('tcga', 'single', 'tabpfn'):
        pl = np.load(PD / 'planted_tcga.npz'); cancer = np.load(PD / 'cancer.npy'); order_b = L.TCGA_BLOCKS; blocks = {k: np.load(PD / f'{k}.npy', mmap_mode='r') for k in order_b}
        if arm == 'tcga': name = 'pooled__all__meth_u000_dense_d0'; y = pl[name + '__y'].astype(int); C = L.onehot(cancer); strata = cancer
        else:
            name = [k[:-3] for k in pl.files if k.startswith('single__BRCA__meth_u000_dense_d0') and k.endswith('__y')][0]; rows = pl[name + '__rows']; y = pl[name + '__y'].astype(int); C = None; strata = y
            blocks = {k: np.asarray(v[rows]) for k, v in blocks.items()}
    else:
        pl = np.load(PD / 'planted_cptac.npz'); coh = np.load(PD / 'cptac_cohort.npy'); order_b = L.CPTAC_BLOCKS; blocks = {k: np.load(PD / f'cptac_{k}.npy', mmap_mode='r') for k in order_b}
        name = 'cptac__all__prot_u000_dense_d0'; y = pl[name + '__y'].astype(int); C = L.onehot(coh); strata = coh
    folds = L.outer_folds(strata if arm in ('tcga', 'cptac') else y); tr0, te = folds[0]
    order = L.subsample_order(tr0, strata, y, L.order_seed(0, 0)); tr = np.sort(order[:n]); assert set(tr) <= set(tr0)
    print(arm, n, 'label', name, 'train', len(tr), 'test', len(te), f'load {time.time() - t0:.0f}s', flush=True); res = {'arm': arm, 'size': n, 'label': name, 'train': int(len(tr)), 'test': int(len(te)), 'rows': {}}
    if arm == 'tabpfn':
        import torch
        from tabpfnwide.classifier import TabPFNWideClassifier
        pf = L.prefilter(blocks, tr, order_b); torch.cuda.reset_peak_memory_stats()
        for nm, cols in (('TABPFN_M', ['mrna']), ('TABPFN', list(order_b))):
            t = time.time(); X = np.hstack([pf[o] for o in cols]); clf = TabPFNWideClassifier(model_name='wide-v2-5k', device='cuda'); clf.fit(X[tr], y[tr]); p = clf.predict_proba(X[te]); res['rows'][nm] = round(time.time() - t, 1); res['rows'][nm + '_features'] = int(X.shape[1])
            print(nm, X.shape, f'{res["rows"][nm]}s', flush=True)
        res['torch_peak_alloc_gb'] = round(torch.cuda.max_memory_allocated() / 1e9, 1); res['torch_peak_reserved_gb'] = round(torch.cuda.max_memory_reserved() / 1e9, 1)
    else:
        for group in ('M', 'F'):
            tm = {}; t = time.time(); out = L.fit_fold(blocks, C, y, tr, te, 0, group, order_b, device='cuda', n_jobs=1, xgb_only=True, timing=tm); res['rows'].update({k: round(v, 1) for k, v in tm.items()}); res['rows'][f'total_{group}_xgb'] = round(time.time() - t, 1)
            print(group, sorted(out), f'{time.time() - t:.0f}s', flush=True)
    res['nvidia_smi_peak_mib'] = peak[0]; res['wall_s'] = round(time.time() - t0, 1); f.write_text(json.dumps(res, indent=1)); print('done', arm, n, res['wall_s'], 'peak MiB', peak[0], flush=True)
stop[0] = True; print('all done', round(time.time() - T0), 's')
