#!/usr/bin/env python3
"""v227 step 0 item 11: layer permutations of P1 (inside cancer type, seed 2026 + label index, the 8 pilot labels) and label permutations of P3
(single-cancer arm: 5 per cancer for the u = 0 meth label, seed 2026 + 100 * cancer index + k; pooled arm: 3 permutations of the first real label, seed 2026 + 500 + k). Hashes only. Usage: perms_v227.py ROOT"""
import sys, json, hashlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); import v227_lib as L
R = Path(sys.argv[1]); PD = R / 'data/processed/v227'; cancer = np.load(PD / 'cancer.npy'); pats = np.load(PD / 'patients.npy'); T = json.loads((R / 'docs/v227/tasklist_v227.json').read_text())
out = {'P1_layer_permutations': {}, 'P3_single_label_permutations': {}, 'P3_pooled_label_permutations': {}}; store = {}
for li, lab in enumerate(T['pilot_labels']):
    _, perm = L.shuffle_layers({'mrna': np.zeros((len(cancer), 1))}, cancer, li); store[f'P1__{lab}'] = perm.astype(np.int32); out['P1_layer_permutations'][lab] = dict(seed=L.SEED + li, sha256=hashlib.sha256(perm.astype(np.int32).tobytes()).hexdigest())
pl = np.load(PD / 'planted_tcga.npz'); names = [k[:-3] for k in pl.files if k.endswith('__y') and k.startswith('single__') and '__meth_u000_dense_d0' in k]
for ci, nm in enumerate(sorted(names)):
    y = pl[nm + '__y']
    for k in range(5):
        seed = L.SEED + 100 * ci + k; p = np.random.RandomState(seed).permutation(y).astype(np.int8); store[f'P3s__{nm}__{k}'] = p; out['P3_single_label_permutations'][f'{nm}__{k}'] = dict(seed=seed, sha256=hashlib.sha256(p.tobytes()).hexdigest())
d = pd.read_csv(R / f"docs/v227/labels/{T['pilot_labels'][0]}.tsv", sep='\t'); y = d.label.values.astype(np.int8)
for k in range(3):
    seed = L.SEED + 500 + k; cc = np.array([cancer[list(pats).index(p)] for p in d.patient]) if False else None
    p = np.random.RandomState(seed).permutation(y).astype(np.int8); store[f'P3p__{k}'] = p; out['P3_pooled_label_permutations'][f"{T['pilot_labels'][0]}__{k}"] = dict(seed=seed, sha256=hashlib.sha256(p.tobytes()).hexdigest())
np.savez(PD / 'permutations_v227.npz', **store); out['npz_sha256'] = hashlib.sha256((PD / 'permutations_v227.npz').read_bytes()).hexdigest()
(R / 'docs/v227/permutation_hashes_v227.json').write_text(json.dumps(out, indent=1)); print({k: len(v) for k, v in out.items() if isinstance(v, dict)})
