#!/usr/bin/env python3
"""v228 scoring library (docs/PREREG_v228.md sections 7 to 9). Imported by scripts/score_v228.py and scripts/test_v228.py ONLY. The fit scripts never import it.
It re-uses scripts/scorelib_v227.py (cell scores, CR2 intervals, gates) and points it at the v228 prediction files. Pure functions on tables are tested in scripts/test_v228.py."""
import sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import v227_lib as L, fit_v228 as F, scorelib_v227 as S0
S0.F = F   # the v227 helpers (expected_files, load_fold, score_job, score_mode, sum_seconds) now read the v228 job lists and files
DELTA = S0.DELTA; ci90 = S0.ci90; crossing = S0.crossing; add_gains = S0.add_gains; wide = S0.wide; avg_draws = S0.avg_draws; score_mode = S0.score_mode
missing_files = S0.missing_files; sum_seconds = S0.sum_seconds; gate_g1 = S0.gate_g1; gate_g2 = S0.gate_g2; k4_pooled = S0.k4_pooled; variance_components = S0.variance_components
US_ALL = (0.0, 0.125, 0.25, 0.375, 0.5, 1.0)


def baseline_correct(W, key='gB'):
    """Adds column key + '_c': the unit gain minus the mean gain of the u = 0 units in the same cell (cancer type), over all layers, kinds and draws. Cells with no u = 0 unit get NaN."""
    W = W.copy(); b = W[W.u == 0.0].groupby('cell')[key].mean(); W[key + '_base'] = W['cell'].map(b); W[key + '_c'] = W[key] - W[key + '_base']; return W


def curve(W, layer, key='gB_c', us=US_ALL, kinds=None):
    """Mean baseline-corrected gain by u for one layer (u = 0 is zero by construction). Returns (us, means) as lists. Uses only units with a baseline."""
    g = W[(W.layer == layer) & W[key].notna()]
    if kinds is not None: g = g[g.pkind.isin(kinds)]
    return list(us), [float(g[g.u == u][key].mean()) if u > 0 else 0.0 for u in us]


def u_star(W, layer, key='gB_c', delta=DELTA, kinds=None):
    us, ms = curve(W, layer, key, kinds=kinds)
    if any(np.isnan(ms)): return dict(u_star=None, flag='missing_u', us=us, ms=ms)
    v, flag = crossing(us, ms, delta); return dict(u_star=v, flag=flag, us=us, ms=ms)


def boot_u_star(W, layer, key='gB_c', delta=DELTA, B=2000, seed=2027):
    """Bootstrap of cancer types (clusters). One resample of the cancer types per replicate, the same for every u. Returns the 5th and 95th percentile of u* over replicates where u* exists,
    and the share of replicates where it is not reached."""
    g = W[(W.layer == layer) & W[key].notna()]; cl = np.array(sorted(g['cell'].unique())); G = len(cl); rng = np.random.RandomState(seed); Wt = rng.multinomial(G, np.ones(G) / G, size=B)
    sm = {u: np.array([g[(g.u == u) & (g['cell'] == c)][key].sum() for c in cl]) for u in US_ALL if u > 0}; nn = {u: np.array([float(((g.u == u) & (g['cell'] == c)).sum()) for c in cl]) for u in US_ALL if u > 0}
    vals, nr = [], 0
    for b in range(B):
        ms = [0.0] + [float((Wt[b] @ sm[u]) / max(Wt[b] @ nn[u], 1)) for u in US_ALL if u > 0]; v, flag = crossing(list(US_ALL), ms, delta)
        if v is None: nr += 1
        else: vals.append(v)
    return dict(lo=float(np.percentile(vals, 5)) if vals else None, hi=float(np.percentile(vals, 95)) if vals else None, share_not_reached=nr / B, n_boot=B)


def tost_row(W, col, delta=DELTA):
    """Tie test for one log ratio column over the units (cells). Clusters = cancer type. Uses the CR2 mean and the t distribution (L.tost). Returns the L.tost dict plus the word."""
    y = W[col].values; cl = W['cell'].values; t = L.tost(y, cl, delta); w = 'NOT SETTLED'
    if t.get('p') == t.get('p') and t['p'] < 0.05: w = 'TIE'
    elif t.get('hi90') is not None and t['hi90'] < float(np.exp(-delta)): w = 'FUSION AHEAD'
    elif t.get('lo90') is not None and t['lo90'] > float(np.exp(delta)): w = 'MRNA AHEAD'
    t['word'] = w; return t
