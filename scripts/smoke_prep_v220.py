#!/usr/bin/env python3
"""v220 code smoke (no outside data): writes data/transfer_v220/harm_smoke/<cohort>__<set>.npz where the 'outside' rows are the first 20 TCGA rows of the set,
so transfer_fit_v220.py --smoke runs the whole fit path. Usage: python3 smoke_prep_v220.py ROOT TASK"""
import sys, zipfile, numpy as np
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent)); import tasks_v220 as TK
ROOT = Path(sys.argv[1]); t = sys.argv[2]; sp = TK.T[t]; s, k = sp['tcga'], sp['cohort']; z = np.load(ROOT / f'data/transfer_v220/harm/{k}__{s}.npz', allow_pickle=True); out = {'patients': np.array([f'S{i}' for i in range(20)])}
zz = zipfile.ZipFile(ROOT / f'data/raw/bench_v192/sets/{s}.npz')
for o in TK.COHORT[k]['omics']:
    idx = z[f'{o}_idx']; X = np.lib.format.read_array(zz.open(f'{o}_X.npy'), allow_pickle=True)[:20][:, idx].astype(np.float32); out[f'{o}_idx'] = idx; out[f'{o}_mm'] = X; out[f'{o}_qm'] = X
d = ROOT / 'data/transfer_v220/harm_smoke'; d.mkdir(parents=True, exist_ok=True); np.savez(d / f'{k}__{s}.npz', **out); print('smoke harm written', d)
