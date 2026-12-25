#!/usr/bin/env python3
"""v227 shared code (docs/PREREG_v227.md sections 5 to 8). Started from scripts/v225_lib.py. Four blocks (mRNA, methylation, miRNA, RPPA) or the CPTAC blocks, a cancer-type (or cohort)
one-hot block that is in every block and is never filtered, nested stratified subsample orders, the rows, the planted labels and the statistics.
Fit functions return predictions and inner scores only (L6). Nothing here prints a metric."""
import time, hashlib, warnings
from pathlib import Path
import numpy as np
from scipy import stats
from scipy.stats import loguniform, uniform
from sklearn.base import clone
from sklearn.compose import ColumnTransformer
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score
from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler

warnings.filterwarnings('ignore')
SEED, NITER, PREFILTER = 2026, 20, 20000
PSEED = 2027
MARGIN = float(np.log(1 / 0.95))
TCGA_BLOCKS = ('mrna', 'meth', 'mirna', 'rppa'); CPTAC_BLOCKS = ('mrna', 'prot', 'phos')
MIN_FRAC = {'mrna': 0.0, 'meth': 0.0, 'mirna': 0.0, 'rppa': 0.70, 'prot': 0.70, 'phos': 0.50}
M_ROWS = ('MRNA', 'ENET_M', 'L2C_M', 'XGB_M'); F_ROWS = ('LE', 'late_stack', 'ENET', 'L2C', 'XGB')
INT_POOL = ('LE', 'late_stack', 'ENET', 'L2C', 'XGB'); INT_M_POOL = ('MRNA', 'ENET_M', 'L2C_M', 'XGB_M')


# ---------------------------------------------------------------- folds and nested subsample orders (section 5.2)
def outer_folds(strata, seed=SEED):
    """StratifiedKFold 5 folds, shuffled, seed 2026. Returns list of (tr, te). strata: cancer type (pooled arms) or the label (single-cancer arm)."""
    strata = np.asarray(strata); return list(StratifiedKFold(5, shuffle=True, random_state=seed).split(np.zeros(len(strata)), strata))


def subsample_order(tr, cancer, y, seed):
    """One random order of the training rows `tr`, stratified by cancer type and class: inside each stratum rows are shuffled and given the key (rank + u) / size, then all rows are
    sorted by key. So the first n rows hold every stratum in its share and sizes are nested (the first n rows of a longer order)."""
    rng = np.random.RandomState(seed); tr = np.asarray(tr); key = np.zeros(len(tr)); lab = np.char.add(np.asarray(cancer)[tr].astype(str), np.asarray(y)[tr].astype(str))
    for s in np.unique(lab):
        idx = np.where(lab == s)[0]; idx = idx[rng.permutation(len(idx))]; key[idx] = (np.arange(len(idx)) + rng.uniform(0, 1, len(idx))) / len(idx)
    return tr[np.argsort(key, kind='stable')]


def order_seed(label_index, draw): return SEED + label_index + 1000 * draw


# ---------------------------------------------------------------- prefilter (section 5.3). Fit on the training subsample rows only.
def prefilter_block(X, tr, min_frac, topk=PREFILTER, chunk=40000):
    """Keep features measured in at least min_frac of the training rows. Rank them by the variance of the column with its missing values set to the training mean (equal to the
    variance of the observed values times the observed share), keep the topk, and median-fill the kept columns with training medians. X may be a memmap. Returns float32, all rows.
    Deviation noted in STEP0_v227.md: the plan says median fill before ranking. The exact median of 395,000 columns is too slow, so ranking uses the mean fill."""
    tr = np.sort(np.asarray(tr)); p = X.shape[1]; score = np.full(p, -1.0)
    for c0 in range(0, p, chunk):
        Xc = np.asarray(X[:, c0:c0 + chunk])[tr].astype(np.float64); fin = np.isfinite(Xc); k = fin.sum(0); frac = k / len(tr)
        Xz = np.where(fin, Xc, 0.0); mu = Xz.sum(0) / np.maximum(k, 1)
        var = ((Xz - np.where(fin, mu, 0.0)) ** 2).sum(0) / len(tr)   # fill value = mean adds zero
        ok = (frac >= min_frac) & (k > 0); score[c0:c0 + chunk] = np.where(ok, var, -1.0)
    cand = np.where(score >= 0)[0]
    keep = cand if len(cand) <= topk else cand[np.argsort(-score[cand], kind='stable')[:topk]]; keep = np.sort(keep)
    Xk = np.asarray(X[:, keep]).astype(np.float32); med = np.nanmedian(Xk[tr], axis=0); med = np.where(np.isnan(med), 0, med).astype(np.float32)
    return np.where(np.isfinite(Xk), Xk, med)


def onehot(groups):
    g = np.asarray(groups).astype(str); u = np.unique(g); return (g[:, None] == u[None, :]).astype(np.float32)


def prefilter(blocks, tr, order):
    return {o: prefilter_block(blocks[o], tr, MIN_FRAC[o]) for o in order}


# ---------------------------------------------------------------- rows
def selector(widths, k, q):
    """Per-block SelectKBest and scaler, then the cancer-type block passed through (never filtered)."""
    cols, s = [], 0
    for o, w in widths.items():
        cols.append((o, Pipeline([('k', SelectKBest(f_classif, k=min(k, w))), ('sc', StandardScaler())]), list(range(s, s + w)))); s += w
    if q: cols.append(('cancer', 'passthrough', list(range(s, s + q))))
    return ColumnTransformer(cols)


def concat_spaces(widths, q, device, n_jobs_xgb=2):
    from xgboost import XGBClassifier
    ks = [500, 1000, 2000]
    return {
        'ENET': (Pipeline([('sel', selector(widths, 1000, q)), ('m', LogisticRegression(penalty='elasticnet', solver='saga', class_weight='balanced', max_iter=3000, tol=1e-3, random_state=SEED))]),
                 {'sel': [selector(widths, k, q) for k in ks], 'm__C': loguniform(1e-3, 10), 'm__l1_ratio': uniform(0, 1)}),
        'L2C': (Pipeline([('sel', selector(widths, 1000, q)), ('m', LogisticRegression(class_weight='balanced', max_iter=3000))]),
                {'sel': [selector(widths, k, q) for k in ks], 'm__C': loguniform(1e-4, 10)}),
        'XGB': (Pipeline([('sel', selector(widths, 1000, q)), ('m', XGBClassifier(n_jobs=n_jobs_xgb, tree_method='hist', device=device, random_state=SEED, eval_metric='mlogloss'))]),
                {'sel': [selector(widths, k, q) for k in ks], 'm__n_estimators': [200, 400, 800], 'm__max_depth': [2, 3, 4, 6], 'm__learning_rate': loguniform(1e-2, 3e-1),
                 'm__subsample': uniform(0.6, 0.4), 'm__colsample_bytree': uniform(0.3, 0.7), 'm__min_child_weight': [1, 3, 5]}),
    }


def head_pipe(w, q, k):
    ct = ColumnTransformer([('x', Pipeline([('k', SelectKBest(f_classif, k=min(k, w))), ('sc', StandardScaler())]), list(range(w)))] + ([('c', 'passthrough', list(range(w, w + q)))] if q else []))
    return Pipeline([('t', ct), ('m', LogisticRegression(class_weight='balanced', max_iter=3000))])


def head_search(Xb, C, y, tr, inner, n_jobs=1, niter=NITER):
    """One head on a block plus the cancer-type block (SelectKBest only on the block). k and C by inner CV on macro-F1."""
    w = Xb.shape[1]; q = C.shape[1] if C is not None else 0; X = np.hstack([Xb, C]) if q else Xb
    space = {'t__x__k__k': [min(k, w) for k in (250, 500, 1000, 2000)], 'm__C': loguniform(1e-4, 10)}
    rs = RandomizedSearchCV(head_pipe(w, q, 1000), space, n_iter=niter, cv=inner, scoring='f1_macro', random_state=SEED, n_jobs=n_jobs)
    rs.fit(X[tr], y[tr]); return rs, X


def heads_stack(pf, C, y, tr, te, ncls, inner, order, n_jobs=1, niter=NITER):
    P_te, OOF, inn = {}, {}, {}
    for o in order:
        rs, X = head_search(pf[o], C, y, tr, inner, n_jobs, niter); best = rs.best_estimator_
        P_te[o] = best.predict_proba(X[te]); inn[o] = float(rs.best_score_); oof = np.zeros((len(tr), ncls))
        for a, b in inner.split(np.zeros(len(tr)), y[tr]): oof[b] = clone(best).fit(X[tr[a]], y[tr][a]).predict_proba(X[tr[b]])
        OOF[o] = oof
    eq_te = np.mean([P_te[o] for o in order], 0); eq_oof = np.mean([OOF[o] for o in order], 0)
    H = np.hstack([OOF[o] for o in order]); meta = LogisticRegression(class_weight='balanced', max_iter=3000).fit(H, y[tr]); st_oof = np.zeros_like(eq_oof)
    for a, b in inner.split(np.zeros(len(tr)), y[tr]): st_oof[b] = LogisticRegression(class_weight='balanced', max_iter=3000).fit(H[a], y[tr][a]).predict_proba(H[b])
    out = {o: (P_te[o], inn[o]) for o in order}
    out['LE'] = (eq_te, float(f1_score(y[tr], eq_oof.argmax(1), average='macro')))
    out['late_stack'] = (meta.predict_proba(np.hstack([P_te[o] for o in order])), float(f1_score(y[tr], st_oof.argmax(1), average='macro')))
    return out


def concat_row(name, pf, C, y, tr, te, inner, device, order, n_jobs=1, niter=NITER):
    widths = {o: pf[o].shape[1] for o in order}; q = C.shape[1] if C is not None else 0
    X = np.hstack([pf[o] for o in order] + ([C] if q else [])); pipe, space = concat_spaces(widths, q, device)[name]
    rs = RandomizedSearchCV(pipe, space, n_iter=niter, cv=inner, scoring='f1_macro', random_state=SEED, n_jobs=n_jobs, error_score=0)
    rs.fit(X[tr], y[tr]); return rs.predict_proba(X[te]), float(rs.best_score_)


def fit_fold(blocks, C, y, tr, te, fi, group, order, device='cpu', n_jobs=1, niter=NITER, xgb_only=False, timing=None):
    """tr is the training SUBSAMPLE (rows inside the outer training fold), te the full test fold. group 'M' (MRNA, ENET_M, L2C_M, XGB_M) or 'F' (LE, late_stack, ENET, L2C, XGB).
    C is the cancer-type (or cohort) one-hot block or None. timing, if a dict, receives seconds per row. Returns {row: (proba on te, inner score)}. Nothing is scored."""
    y = np.asarray(y); ncls = int(y.max()) + 1; tr = np.asarray(tr); t0 = time.time(); pf = prefilter(blocks, tr, order)
    if timing is not None: timing['prefilter'] = time.time() - t0
    inner = StratifiedKFold(3, shuffle=True, random_state=SEED + fi); out = {}

    def tm(name, t):
        if timing is not None: timing[name] = time.time() - t
    if group == 'M':
        if not xgb_only:
            t = time.time(); rs, X = head_search(pf['mrna'], C, y, tr, inner, n_jobs, niter); out['MRNA'] = (rs.predict_proba(X[te]), float(rs.best_score_)); tm('MRNA', t)
            for nm, row in (('ENET', 'ENET_M'), ('L2C', 'L2C_M')):
                t = time.time(); out[row] = concat_row(nm, pf, C, y, tr, te, inner, device, ('mrna',), n_jobs, niter); tm(row, t)
        else:
            t = time.time(); out['XGB_M'] = concat_row('XGB', pf, C, y, tr, te, inner, device, ('mrna',), n_jobs, niter); tm('XGB_M', t)
    else:
        if not xgb_only:
            t = time.time(); hs = heads_stack(pf, C, y, tr, te, ncls, inner, order, n_jobs, niter); out['LE'] = hs['LE']; out['late_stack'] = hs['late_stack']; tm('LE+late_stack', t)
            for o in order: out['head_' + o] = hs[o]   # head probabilities, for LE3 (S2) and the head-left-out reading (S5)
            for nm in ('ENET', 'L2C'):
                t = time.time(); out[nm] = concat_row(nm, pf, C, y, tr, te, inner, device, order, n_jobs, niter); tm(nm, t)
        else:
            t = time.time(); out['XGB'] = concat_row('XGB', pf, C, y, tr, te, inner, device, order, n_jobs, niter); tm('XGB', t)
    return out


# ---------------------------------------------------------------- score pieces (used only by the scoring scripts; here for the unit tests)
def score_floor(s): return s if s > 0 else 0.01


def chance_macro_f1(p, q):
    """Expected macro-F1 of a caller that does not see the label (plan section 8.3). p: share of positives. q: share of positive calls."""
    return 0.5 * (2 * p * q / (p + q) + 2 * (1 - p) * (1 - q) / (2 - p - q))


def cr2_mean(y, clusters):
    y = np.asarray(y, float); clusters = np.asarray(clusters); N = len(y); mu = y.mean(); V = 0.0; G = 0
    for g in np.unique(clusters):
        m = clusters == g; V += (y[m] - mu).sum() ** 2 / (1 - m.sum() / N); G += 1
    return mu, float(np.sqrt(V) / N), G - 1


def tost(y, clusters, delta=MARGIN, alpha=0.05):
    mu, se, df = cr2_mean(y, clusters)
    if df < 1 or se == 0: return {'mu': mu, 'se': se, 'df': df, 'p': float('nan'), 'ratio': float(np.exp(mu)), 'n': len(y)}
    p_low = float(stats.t.sf((mu + delta) / se, df)); p_high = float(stats.t.cdf((mu - delta) / se, df)); q = stats.t.ppf(1 - alpha, df)
    return {'mu': float(mu), 'se': se, 'df': df, 'p_low': p_low, 'p_high': p_high, 'p': max(p_low, p_high), 'ratio': float(np.exp(mu)), 'lo90': float(np.exp(mu - q * se)), 'hi90': float(np.exp(mu + q * se)), 'n': len(y)}


def cell_slope(log2n, y):
    """Least-squares slope of y on log2(n) for one cell."""
    x = np.asarray(log2n, float); y = np.asarray(y, float); x = x - x.mean(); return float((x * (y - y.mean())).sum() / (x ** 2).sum())


def slope_cr2(slopes, clusters):
    """Mean slope over cells with its CR2 standard error by cancer type."""
    return cr2_mean(slopes, clusters)


# ---------------------------------------------------------------- planted labels (section 6.2). Labels only. No feature value changes.
def scale_within(X, groups):
    """Scale every feature to mean 0 and SD 1 inside each group (NaN ignored, then set to 0)."""
    X = np.asarray(X, np.float32).copy(); g = np.asarray(groups)
    for c in np.unique(g):
        m = g == c; mu = np.nanmean(X[m], 0); sd = np.nanstd(X[m], 0); X[m] = (X[m] - mu) / np.where(sd > 1e-6, sd, 1)
    return np.nan_to_num(X, nan=0.0)


def top_pcs(X, k):
    X = np.asarray(X, np.float64); X = X - X.mean(0); U, S, Vt = np.linalg.svd(X, full_matrices=False); return (U[:, :k] * S[:k]).astype(np.float64)


def ridge_residual(Xg, Y, nfold=5, seed=PSEED, lams=(1e1, 1e2, 1e3, 1e4, 1e5, 1e6), dual=False):
    """Y minus its ridge prediction from Xg, out of fold (5 folds, seed 2027), one penalty by out-of-fold R2 (mean over the columns of Y). Both are already scaled, so no intercept.
    Returns the residual matrix and the out-of-fold R2 per column at the chosen penalty."""
    from sklearn.model_selection import KFold
    n = len(Xg); preds = {l: np.zeros_like(Y, dtype=np.float32) for l in lams}
    for a, b in KFold(nfold, shuffle=True, random_state=seed).split(np.zeros(n)):
        Xa = Xg[a].astype(np.float64)
        if dual:   # kernel form for few rows: pred = Xb Xa' (Xa Xa' + l I)^-1 Y, the same ridge as the primal form (A1, single-cancer arm)
            w, V = np.linalg.eigh(Xa @ Xa.T); VtY = V.T @ Y[a].astype(np.float64); Kb = (Xg[b].astype(np.float64) @ Xa.T) @ V
            for l in lams: preds[l][b] = (Kb @ (VtY / (w + l)[:, None])).astype(np.float32)
            continue
        w, V = np.linalg.eigh(Xa.T @ Xa); XtY = V.T @ (Xa.T @ Y[a].astype(np.float64)); Xb = Xg[b].astype(np.float64) @ V
        for l in lams: preds[l][b] = (Xb @ (XtY / (w + l)[:, None])).astype(np.float32)
    def r2(P): ss = ((Y - P) ** 2).sum(0); st = ((Y - Y.mean(0)) ** 2).sum(0); return 1 - ss / np.maximum(st, 1e-9)
    best = max(lams, key=lambda l: float(np.mean(r2(preds[l])))); return (Y - preds[best]).astype(np.float32), r2(preds[best]), best


def draw_planted(PM, PR, Rsc, groups, u, kind, seed, per_group_dir=False):
    """One planted label on the rows given (all arrays cover the same rows). PM: top 10 PCs of the scaled mRNA matrix, PR: top 10 PCs of R, Rsc: R (rows x columns), groups: cancer types.
    z_M: random unit mix of PM. z_R dense: random unit mix of PR (a different mix in each group if per_group_dir). z_R sparse: mean of 20 random scaled columns of R.
    z_R is made uncorrelated with z_M inside each group, both are scaled to unit variance inside each group, e ~ N(0, 0.5). Label 1 if above the 70th percentile inside the group.
    Returns (y, zM, zR)."""
    rng = np.random.RandomState(seed); n = len(groups); g = np.asarray(groups); w = rng.normal(size=PM.shape[1]); w /= np.linalg.norm(w); zM = PM @ w
    if kind == 'dense':
        if per_group_dir:
            zR = np.zeros(n)
            for c in np.unique(g):
                wc = rng.normal(size=PR.shape[1]); wc /= np.linalg.norm(wc); m = g == c; zR[m] = PR[m] @ wc
        else:
            w2 = rng.normal(size=PR.shape[1]); w2 /= np.linalg.norm(w2); zR = PR @ w2
    else:
        cols = rng.choice(Rsc.shape[1], 20, replace=False); zR = np.zeros(n)
        for c in np.unique(g):
            m = g == c; Rc = Rsc[m][:, cols]; Rc = (Rc - Rc.mean(0)) / (Rc.std(0) + 1e-8); zR[m] = Rc.mean(1)
    e = rng.normal(0, 0.5, n); y = np.zeros(n, int); zM = zM.copy(); zR = zR.copy()
    for c in np.unique(g):
        m = g == c; zM[m] = (zM[m] - zM[m].mean()) / zM[m].std(); a = zR[m] - zR[m].mean(); a = a - (a @ zM[m]) / (zM[m] @ zM[m]) * zM[m]; zR[m] = a / a.std()
        s = np.sqrt(1 - u) * zM[m] + np.sqrt(u) * zR[m] + e[m]; y[m] = (s > np.quantile(s, 0.70)).astype(int)
    return y, zM, zR


def sha256_bytes(b): return hashlib.sha256(b).hexdigest()
def sha256_file(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


# ---------------------------------------------------------------- shuffled layers (NC1, section 8.4) and the INT pick (section 5.3)
def shuffle_layers(blocks, groups, label_index, keep=('mrna',)):
    """The non-mRNA layers are permuted across patients inside each cancer type (one permutation per label, the same for every layer, seed 2026 + label index).
    mRNA, labels and cancer type keep their rows. Returns (blocks, perm) where perm[i] is the source row of row i."""
    g = np.asarray(groups); rng = np.random.RandomState(SEED + label_index); perm = np.arange(len(g))
    for c in np.unique(g):
        idx = np.where(g == c)[0]; perm[idx] = idx[rng.permutation(len(idx))]
    return {k: (v if k in keep else np.asarray(v)[perm]) for k, v in blocks.items()}, perm


def pick_int(fold_rows, pool):
    """INT or INT_M for one outer fold: the row of `pool` with the best inner score; ties go to the first row in pool order. fold_rows: {row: (proba, inner score)}."""
    return max(pool, key=lambda k: (fold_rows[k][1], -pool.index(k)))
