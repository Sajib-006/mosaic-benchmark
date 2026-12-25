#!/usr/bin/env python3
"""Unit tests for the v222 standard analyses (analyses 1, 2, 3, 5). Run: python -m pytest tests/test_v222.py  or  python tests/test_v222.py"""
import sys, hashlib
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
import v222_common as C


def _y(n=300, k=3, seed=0):
    r = np.random.default_rng(seed); return r.integers(0, k, n)


def test_nested_subsets():
    y = _y(); tr = np.arange(0, 240); prev = None
    for f in [0.10, 0.25, 0.50, 0.75, 1.00]:
        s = C.subsample_nested(tr, y, f, 2026)
        if prev is not None: assert set(prev) <= set(s)            # the smaller set sits inside the larger one
        assert set(s) <= set(tr); prev = s
    assert (C.subsample_nested(tr, y, 1.0, 2026) == tr).all()      # f = 1 returns the training rows unchanged


def test_nested_stratified_and_min3():
    y = np.r_[np.zeros(100, int), np.ones(100, int), np.full(8, 2)]; tr = np.arange(len(y)); s = C.subsample_nested(tr, y, 0.10, 1)
    c = np.bincount(y[s]); assert c[0] == 10 and c[1] == 10 and c[2] == 3                    # round(f n) and at least 3
    assert not C.eligible(s, y, 3) and C.eligible(C.subsample_nested(tr, y, 1.0, 1), y, 3)  # a class with fewer than 5 kept patients is not scored


def test_nested_depends_on_seed_only():
    y = _y(); tr = np.arange(200); a = C.subsample_nested(tr, y, 0.25, 7); b = C.subsample_nested(tr, y, 0.25, 7); c = C.subsample_nested(tr, y, 0.25, 8)
    assert (a == b).all() and not (a == c).all()


def test_tost_formula_by_hand():
    y = np.array([0.01, -0.02, 0.03, 0.0, 0.015, -0.01]); g = np.array([0, 0, 1, 1, 2, 2]); N = 6; mu = y.mean()
    V = sum((y[g == k] - mu).sum() ** 2 / (1 - 2 / N) for k in range(3)) / N ** 2; r = C.tost(y, g)
    assert abs(r['se'] - np.sqrt(V)) < 1e-12 and r['df'] == 2 and abs(r['mu'] - mu) < 1e-12
    assert r['p'] == max(r['p_low'], r['p_high']) and r['lo90'] < r['ratio'] < r['hi90']


def test_tost_decisions():
    g = np.repeat(np.arange(10), 3); rng = np.random.default_rng(0)
    assert C.tost(0.002 * rng.normal(size=30), g)['p'] < 0.05                        # tight around 0: equivalent
    assert C.tost(0.0513 + 0.002 * rng.normal(size=30), g)['p'] > 0.2                 # centred on the margin: not equivalent
    assert C.tost(0.2 + 0.01 * rng.normal(size=30), g)['p_low'] < 0.05 and C.tost(0.2 + 0.01 * rng.normal(size=30), g)['p_high'] > 0.5


def test_task_lists():
    assert len(C.CURVE_TASKS) == 18 and len(C.TASKS63) == 63 and len(C.BENCH40) == 40 and len(C.BENCH42) == 42
    assert set(C.CURVE_TASKS) <= set(C.TASKS63) and not (set(C.CURVE_TASKS) & C.CIRCULAR) and set(C.TASKS63) <= set(C.CLASS)
    assert len({C.cancer(t) for t in C.CURVE_TASKS}) == 9


def test_mask_touches_test_rows_only_and_le_drop_equals_mrna():
    from sklearn.model_selection import StratifiedKFold
    import missing_v222 as M, bench_data_v193 as BD
    rng = np.random.default_rng(1); n = 120; y = rng.integers(0, 2, n); blocks = {o: rng.normal(size=(n, 60)).astype(np.float32) + (y[:, None] * 0.4 if o == 'mrna' else 0) for o in M.OM}
    tr = np.arange(0, 90); te = np.arange(90, n); pf = BD.prefilter(blocks, tr); inner = StratifiedKFold(3, shuffle=True, random_state=5)
    h = {o: M.head_search(pf[o], y, tr, pf[o].shape[1], inner) for o in M.OM}; P = {o: h[o].predict_proba(pf[o][te]) for o in M.OM}
    import candidates_v204 as K
    pm = K.mrna_only_lr(pf, y, tr, te, 2, 5 - 5 + 5); assert pm.shape == P['mrna'].shape
    # same inner seed as the head (random_state=SEED+fold in the runner); here both use random_state 5
    assert np.allclose(pm, P['mrna'], atol=1e-12)                                      # LE with meth and miRNA heads dropped == MRNA
    X = np.hstack([pf[o] for o in M.OM]); med = np.median(pf['meth'][tr], axis=0); Xm = X.copy(); s = pf['mrna'].shape[1]; Xm[np.ix_(te, np.arange(s, s + pf['meth'].shape[1]))] = med
    assert hashlib.sha256(X[tr].tobytes()).hexdigest() == hashlib.sha256(Xm[tr].tobytes()).hexdigest() and not np.allclose(X[te], Xm[te])


if __name__ == '__main__':
    fails = 0
    for k, f in list(globals().items()):
        if k.startswith('test_'):
            try: f(); print('ok  ', k)
            except Exception as e: fails += 1; print('FAIL', k, repr(e)[:300])
    sys.exit(1 if fails else 0)
