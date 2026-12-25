#!/usr/bin/env python3
"""v193 shared data access: load a benchmark set, the fixed outer folds, and the per-fold unsupervised prefilter.
Every method (simple, published deep, ours) must use these folds."""
from pathlib import Path
import json
import numpy as np
from sklearn.model_selection import RepeatedStratifiedKFold

ROOT = Path('/mnt/disk/sajibacharjeedip/projects/MOSAIC'); B = ROOT / 'data/raw/bench_v192'; FOLDS = ROOT / 'artifacts/bench_v193/folds'
MOG = ROOT / 'data/raw/mogonet_v178/MOGONET'; SEED = 2026; PREFILTER = 20000
DEV = ['brca', 'rosmap', 'kipan', 'lgg']; SEALED = ['ucec', 'stad', 'coadread', 'prad', 'hnsc']


def load(name):
    """Returns (blocks: dict omic -> float32 array n x p, y: str array, ids)."""
    if name in ('brca', 'rosmap'):
        r = lambda f: np.loadtxt(MOG / name.upper() / f, delimiter=',')
        blocks = {o: np.vstack([r(f'{i}_tr.csv'), r(f'{i}_te.csv')]).astype(np.float32) for i, o in zip((1, 2, 3), ('mrna', 'meth', 'mirna'))}
        y = np.r_[r('labels_tr.csv'), r('labels_te.csv')].astype(int).astype(str); return blocks, y, np.arange(len(y)).astype(str)
    if name.startswith('sb_'):  # v221 A4b: rank-shift plant in memory from the parent set and the v221 plant file (scripts/spike_v221.py)
        import spike_v221; return spike_v221.build(name)
    if name.startswith('s_'):   # v219 A4: planted in memory from the parent set and the plant file (scripts/spike_v219.py)
        import spike_v219; return spike_v219.build(name)
    if name.startswith('n_'):   # v219 Part 1: refuse unless docs/FREEZE_v219.md exists
        import spike_v219; spike_v219.guard_p1()
    z = np.load(B / f'sets/{name}.npz', allow_pickle=True)
    return {o: np.nan_to_num(z[f'{o}_X'], nan=np.nan) for o in ('mrna', 'meth', 'mirna')}, z['y'], z['ids']


def folds(name, y):
    FOLDS.mkdir(parents=True, exist_ok=True); f = FOLDS / f'{name}.json'
    if f.exists(): return [(np.array(a), np.array(b)) for a, b in json.loads(f.read_text())]
    sp = [(tr.tolist(), te.tolist()) for tr, te in RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=SEED).split(np.zeros(len(y)), y)]
    f.write_text(json.dumps(sp)); return [(np.array(a), np.array(b)) for a, b in sp]


def subsample(tr, y, frac, seed):
    """Label budget: keep `frac` of each class in the outer-training rows (at least 3 per class), seed per fold. Same rows for every method."""
    if frac >= 1: return tr
    rng = np.random.default_rng(seed); K = int(y.max()) + 1
    return np.sort(np.concatenate([rng.choice(tr[y[tr] == k], max(3, int(round(frac * (y[tr] == k).sum()))), replace=False) for k in range(K)]))


def noisy(y, tr, rate, seed):
    """Planted label noise (integer-encoded labels): flip `rate` of the outer-training labels to a different class at random. Test rows are never touched."""
    if rate <= 0: return y
    rng = np.random.default_rng(seed); yn = y.copy(); K = int(y.max()) + 1; idx = tr[rng.random(len(tr)) < rate]
    yn[idx] = (y[idx] + rng.integers(1, K, size=len(idx))) % K; return yn


def prefilter(blocks, tr):
    """Unsupervised, fit on the outer training part only: median fill, keep the PREFILTER most variable features per omic."""
    out = {}
    for o, X in blocks.items():
        med = np.nanmedian(X[tr], axis=0); med = np.where(np.isnan(med), 0, med); Xf = np.where(np.isnan(X), med, X)
        v = Xf[tr].var(0); keep = np.argsort(-v)[:PREFILTER] if X.shape[1] > PREFILTER else np.arange(X.shape[1])
        out[o] = Xf[:, keep].astype(np.float32)
    return out
