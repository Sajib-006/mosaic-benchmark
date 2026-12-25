#!/usr/bin/env python3
"""v227 step 0 item 5: pooled CPTAC cache from the 10 v225 caches, one cohort column. Features are the union over cohorts (NaN where a cohort lacks the feature).
Usage: build_cache_cptac_v227.py ROOT"""
import sys, json, hashlib
from pathlib import Path
import numpy as np
R = Path(sys.argv[1]); CD = R / 'data/processed/v225'; OUT = R / 'data/processed/v227'; OUT.mkdir(parents=True, exist_ok=True)
COH = ['luad', 'lusc', 'kirc', 'gbm', 'ucec', 'hnsc', 'paad', 'brca', 'coad', 'ov']
Z = {c: np.load(CD / f'{c}.npz', allow_pickle=True) for c in COH}; pats = np.concatenate([Z[c]['patients'].astype(str) for c in COH]); coh = np.concatenate([[c] * len(Z[c]['patients']) for c in COH])
out = {}
for k in ('mrna', 'prot', 'phos'):
    names = sorted(set().union(*[set(Z[c]['f_' + k].astype(str)) for c in COH])); ix = {n: i for i, n in enumerate(names)}
    X = np.full((len(pats), len(names)), np.nan, np.float32); r = 0
    for c in COH:
        f = Z[c]['f_' + k].astype(str); col = np.array([ix[n] for n in f]); X[r:r + len(Z[c]['patients'])][:, col] = Z[c][k]; r += len(Z[c]['patients'])
    np.save(OUT / f'cptac_{k}.npy', X); np.save(OUT / f'cptac_{k}_features.npy', np.array(names)); out[k] = X.shape
np.save(OUT / 'cptac_patients.npy', pats); np.save(OUT / 'cptac_cohort.npy', coh)
man = {'n_patients': len(pats), 'shapes': out, 'cohort_counts': {c: int((coh == c).sum()) for c in COH}, 'files': {f.name: {'bytes': f.stat().st_size, 'sha256': hashlib.sha256(f.read_bytes()).hexdigest()} for f in sorted(OUT.glob('cptac_*.npy'))}}
(R / 'docs/v227/cptac_cache_manifest_v227.json').write_text(json.dumps(man, indent=1)); print(man['shapes'], man['cohort_counts'])
