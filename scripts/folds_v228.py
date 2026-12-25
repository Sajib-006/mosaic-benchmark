#!/usr/bin/env python3
"""v228 folds and subsample orders for the 42 new planted labels (docs/PREREG_v228.md section 6). Same logic as scripts/folds_v227.py (pooled arm): outer folds stratified by cancer type
(seed 2026, the same outer folds as v227), one order per fold, stratified by cancer type and class, label index 3000 + running index. Real-label and permutation fold files of v227 are reused.
Writes data/processed/v228/folds/*.npz and docs/v228/fold_hashes_v228.json. Usage: folds_v228.py ROOT"""
import sys, json, hashlib
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import v227_lib as L
R = Path(sys.argv[1]); PD = R / 'data/processed/v228'; FD = PD / 'folds'; FD.mkdir(exist_ok=True)
cancer = np.load(R / 'data/processed/v227/cancer.npy'); pl = np.load(PD / 'planted_tcga.npz'); meta = json.loads((R / 'docs/v228/planted_v228.json').read_text())['labels']
outer = L.outer_folds(cancer); hashes, mins, nested = {}, {}, True
for li, m in enumerate(meta):
    nm = m['name']; y = pl[nm + '__y'].astype(int); out = {}; mn = 1e9
    for fi, (tr, te) in enumerate(outer):
        order = L.subsample_order(tr, cancer, y, L.order_seed(3000 + li, 0)); assert set(order) == set(tr) and not (set(order) & set(te)); out[f'te_f{fi}'] = te; out[f'order_f{fi}_d0'] = order
        sub = order[:4000]; nested &= bool(np.array_equal(sub[:2000], order[:2000])); mn = min(mn, int(np.bincount(y[sub], minlength=2).min()))
    f = FD / f'planted_{nm}.npz'; np.savez(f, **out); hashes[nm] = hashlib.sha256(f.read_bytes()).hexdigest(); mins[nm] = mn
(R / 'docs/v228/fold_hashes_v228.json').write_text(json.dumps(dict(hashes=hashes, min_patients_per_class_in_any_subsample=min(mins.values()), nested=nested), indent=1)); print('folds', len(hashes), 'min class', min(mins.values()), 'nested', nested)
