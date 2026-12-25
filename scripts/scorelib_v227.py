#!/usr/bin/env python3
"""v227 scoring library (docs/PREREG_v227.md sections 5.4, 7, 8, 9). Imported by scripts/score_pilot_v227.py and scripts/score_v227.py ONLY. The fit scripts never import it (L6).
Reads prediction files. Pure functions on tables are tested in scripts/test_v227.py."""
import sys, pickle
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import f1_score
sys.path.insert(0, str(Path(__file__).parent))
import v227_lib as L, fit_v227 as F

DELTA = L.MARGIN; DS = DELTA / 4
ROWS_ALL = ('MRNA', 'ENET_M', 'L2C_M', 'XGB_M', 'LE', 'late_stack', 'ENET', 'L2C', 'XGB', 'INT_M', 'INT', 'LE3', 'ORACLE_M', 'ORACLE_F', 'TABPFN_M', 'TABPFN')


# ---------------------------------------------------------------- files
def expected_files(mode):
    out = []
    for j, n, d, f in F.units(mode):
        for g in j['groups']:
            for xgb in (False, True):
                if (g == 'O' and xgb) or (g == 'T' and not xgb): continue
                out.append(F.pred_path(mode, j, n, d, f, g, xgb))
    return sorted(set(out))


def missing_files(modes): return [p for m in modes for p in expected_files(m) if not p.exists()]


def load_fold(mode, j, n, d, f):
    rows, te, y, sec = {}, None, None, 0.0
    for g in j['groups']:
        for xgb in (False, True):
            if (g == 'O' and xgb) or (g == 'T' and not xgb): continue
            z = pickle.load(open(F.pred_path(mode, j, n, d, f, g, xgb), 'rb'))
            if te is None: te, y = z['te'], z['y_te']
            else: assert np.array_equal(te, z['te']) and np.array_equal(y, z['y_te'])
            rows.update(z['rows']); sec += z['sec']
    return dict(te=te, y=y, rows=rows, sec=sec)


def proba(fold, name):
    r = fold['rows']
    if name == 'INT': return r[L.pick_int(r, list(L.INT_POOL))][0]
    if name == 'INT_M': return r[L.pick_int(r, list(L.INT_M_POOL))][0]
    if name == 'LE3': return np.mean([r['head_' + h][0] for h in ('mrna', 'meth', 'mirna')], 0)
    return r[name][0]


def pick_of(fold, name): return L.pick_int(fold['rows'], list(L.INT_POOL if name == 'INT' else L.INT_M_POOL))


def sum_seconds(modes):
    cpu = gpu = 0.0
    for m in modes:
        for p in expected_files(m):
            z = pickle.load(open(p, 'rb'))
            if z['xgb'] or z['group'] == 'T': gpu += z['sec']
            else: cpu += z['sec']
    return cpu / 3600, gpu / 3600


# ---------------------------------------------------------------- cell scores (macro-F1 of the out-of-fold calls inside a cancer type, pooled over the folds of the unit)
def macro_f1(y, pred):
    s = float(f1_score(y, pred, average='macro', zero_division=0)); return L.score_floor(s)


def cells_of(kind, te_groups, y, min_class=20):
    """Cells of one unit: the cancer type itself in the single-cancer arm, one pooled cell for a pooled shuffled-label run, else every group where each class has at least min_class scored patients."""
    if kind in ('planted_single', 'perm_single'): return [str(np.unique(te_groups)[0])]
    if kind == 'perm_pooled': return ['ALL']
    return [str(c) for c in np.unique(te_groups) if min(((y[te_groups == c] == 0).sum()), ((y[te_groups == c] == 1).sum())) >= min_class]


def score_job(mode, j, rows, groups_arr, min_class=20):
    """Long table: one record per size, draw, cell and row. s = macro-F1 floor 0.01, p = positive share of the cell, q = share of positive calls, n = scored patients."""
    recs = []
    for n, nd in j['sizes'].items():
        for d in range(nd):
            folds = [load_fold(mode, j, n, d, f) for f in j['folds']]; te = np.concatenate([x['te'] for x in folds]); y = np.concatenate([x['y'] for x in folds]); tg = np.asarray(groups_arr)[te]
            calls = {r: np.concatenate([proba(x, r).argmax(1) for x in folds]) for r in rows}
            for c in cells_of(j['kind'], tg, y, min_class):
                m = np.ones(len(y), bool) if c == 'ALL' else (tg == c)
                for r in rows: recs.append(dict(mode=mode, job=j['job'], size=n, draw=d, cell=c, row=r, s=macro_f1(y[m], calls[r][m]), p=float(y[m].mean()), q=float(calls[r][m].mean()), n=int(m.sum())))
    return pd.DataFrame(recs)


def score_mode(mode, rows, groups_arr, jobs_filter=None, min_class=20):
    parts = [score_job(mode, j, rows, groups_arr, min_class) for j in F.jobs(mode) if jobs_filter is None or jobs_filter(j)]
    return pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()


def avg_draws(S):
    """s = mean over draws (plan section 5.4)."""
    return S.groupby(['mode', 'job', 'size', 'cell', 'row'], as_index=False).agg(s=('s', 'mean'), q=('q', 'mean'), p=('p', 'mean'), n=('n', 'first'))


def wide(S, col='s'): return S.pivot_table(index=['mode', 'job', 'size', 'cell'], columns='row', values=col).reset_index()


# ---------------------------------------------------------------- statistics
def ci90(y, clusters):
    """Mean, 90 percent interval, CR2 standard error and df (same statistic as scripts/v222_common.tost)."""
    mu, se, df = L.cr2_mean(y, clusters)
    if df < 1 or se == 0: return dict(mu=float(mu), lo=float('nan'), hi=float('nan'), se=float(se), df=int(df), n=int(len(y)))
    q = stats.t.ppf(0.95, df); return dict(mu=float(mu), lo=float(mu - q * se), hi=float(mu + q * se), se=float(se), df=int(df), n=int(len(y)))


def variance_components(y, clusters):
    """SD within clusters and SD between clusters (method of moments), as scripts/v225_lib.variance_components."""
    y = np.asarray(y, float); clusters = np.asarray(clusters); gs = np.unique(clusters); N = len(y); G = len(gs)
    ss = sum(((y[clusters == g] - y[clusters == g].mean()) ** 2).sum() for g in gs); within = ss / max(N - G, 1)
    means = np.array([y[clusters == g].mean() for g in gs]); ns = np.array([(clusters == g).sum() for g in gs])
    between = max(0.0, (means.var(ddof=1) if G > 1 else 0.0) - within * float(np.mean(1.0 / ns))); return float(np.sqrt(within)), float(np.sqrt(between))


def p_upper(mu, se, df, null=0.0): return float(stats.t.sf((mu - null) / se, df)) if df >= 1 and se > 0 else float('nan')


def boot_cluster_means(y, clusters, B=2000, seed=2027):
    """Bootstrap of cancer types: the mean of y over units for B resamples of clusters. Returns an array (B,)."""
    y = np.asarray(y, float); cl = np.asarray(clusters); gs = np.unique(cl); sm = np.array([y[cl == g].sum() for g in gs]); nn = np.array([(cl == g).sum() for g in gs], float)
    rng = np.random.RandomState(seed); W = rng.multinomial(len(gs), np.ones(len(gs)) / len(gs), size=B); return (W @ sm) / np.maximum(W @ nn, 1)


def crossing(us, ms, delta=DELTA):
    """Smallest u where the mean gain m reaches delta, by straight lines between the u values. us ascending. Returns (u*, flag): flag 'at_or_below_first' if m at the first u is already at or above delta; None if not reached."""
    us = list(us); ms = list(ms)
    if ms[0] >= delta: return float(us[0]), 'at_or_below_first'
    for i in range(1, len(us)):
        if ms[i] >= delta: return float(us[i - 1] + (delta - ms[i - 1]) / (ms[i] - ms[i - 1]) * (us[i] - us[i - 1])), ''
    return None, 'not_reached'


def holm(ps, alpha=0.05):
    """Holm step-down on one-sided p values. Returns a list of booleans (reject) in the input order. NaN never rejects."""
    ps = np.asarray(ps, float); order = np.argsort(np.where(np.isnan(ps), 2, ps)); rej = np.zeros(len(ps), bool); m = len(ps)
    for rank, i in enumerate(order):
        if np.isnan(ps[i]) or ps[i] > alpha / (m - rank): break
        rej[i] = True
    return rej.tolist()


# ---------------------------------------------------------------- K4 shuffled labels (plan section 8.3)
def k4_single(S):
    """S: long table of the single-cancer P3 runs (cells are cancers, job names end in the permutation index). Per row: D = mean over cancers and permutations of (macro-F1 minus c(p, q)). SE = SD of the permutation means / sqrt(5). Band: max(0.02, 4.6 SE)."""
    S = S.copy(); S['perm'] = S.job.str.rsplit('__', n=1).str[1].astype(int); S['c'] = [L.chance_macro_f1(p, q) if 0 < q < 1 else 0.5 * (2 * (1 - p) / (2 - p) if q == 0 else 2 * p / (1 + p)) for p, q in zip(S.p, S.q)]
    S['dev'] = S.s - S.c; out = {}
    for r, g in S.groupby('row'):
        pm = g.groupby('perm').dev.mean().values; D = float(pm.mean()); se = float(pm.std(ddof=1) / np.sqrt(len(pm))) if len(pm) > 1 else float('nan'); band = max(0.02, 4.6 * se) if se == se else 0.02
        out[r] = dict(D=D, se=se, band=float(band), outside=bool(abs(D) > band), n_perm=int(len(pm)))
    return out


def k4_pooled(S, band=0.03):
    S = S.copy(); S['perm'] = S.job.str.rsplit('__', n=1).str[1].astype(int); S['c'] = [L.chance_macro_f1(p, q) if 0 < q < 1 else 0.5 * (2 * (1 - p) / (2 - p) if q == 0 else 2 * p / (1 + p)) for p, q in zip(S.p, S.q)]
    S['dev'] = S.s - S.c; out = {}
    for (size, r), g in S.groupby(['size', 'row']):
        D = float(g.groupby(['perm', 'draw']).dev.mean().mean()); out[f'{r}@{size}'] = dict(D=D, band=band, outside=bool(abs(D) > band))
    return out


# ---------------------------------------------------------------- gains
def add_gains(W):
    """W: wide table of scores per unit. Adds the log ratios. y_A = log(MRNA / LE), y_B = log(INT_M / INT), gain = minus y. Oracle gain = log(ORACLE_F / ORACLE_M)."""
    W = W.copy()
    for a, b, nm in (('MRNA', 'LE', 'yA'), ('INT_M', 'INT', 'yB'), ('MRNA', 'LE3', 'yA3'), ('MRNA', 'INT', 'yS3')):
        if a in W and b in W: W[nm] = np.log(W[a] / W[b])
    if 'ORACLE_F' in W and 'ORACLE_M' in W: W['gO'] = np.log(W['ORACLE_F'] / W['ORACLE_M'])
    for k in ('yA', 'yB'):
        if k in W: W['g' + k[1]] = -W[k]
    return W


def cluster_of(W, groups_by_job=None):
    """Cluster = the cancer type (or cohort) of the cell. Cells of single-cancer jobs carry the cancer name already."""
    return W['cell'].values


def gate_g1(Wu0, key, share_cap, require_ci):
    """False detection at u = 0 for one column (gO, gA or gB): share of units with gain above delta, and the upper end of the 90 percent interval of the mean gain."""
    g = Wu0[key].values; share = float((g > DELTA).mean()); ci = ci90(g, Wu0['cell'].values)
    ok = share <= share_cap and (not require_ci or (ci['hi'] < DELTA)); return dict(share=share, ci=ci, pass_=bool(ok), n=int(len(g)))


def gate_g2(Wu5, by_layer=None):
    """Oracle gate at u = 0.5 for one arm and size. Per layer: the lower end of the 90 percent interval of the mean oracle gain is above delta. Together: at least 0.80 of the units above delta.
    A layer passes only if both hold (reading fixed in A1: if the pooled share fails, every layer fails)."""
    allg = Wu5['gO'].values; share = float((allg > DELTA).mean()); out = {}
    for l, g in Wu5.groupby('layer'):
        ci = ci90(g['gO'].values, g['cell'].values); out[l] = dict(ci=ci, pass_=bool(ci['lo'] > DELTA and share >= 0.80))
    return dict(share_above=share, layers=out, n_fail=int(sum(not v['pass_'] for v in out.values())))
