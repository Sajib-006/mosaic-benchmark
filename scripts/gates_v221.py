#!/usr/bin/env python3
"""v221 A4b leak gates (docs/PREREG_v221_A4b.md section 5). They fit no row of the panel. A gate result can only stop A4b.

Choices fixed here, before any gate was run on real data:
- "Out of fold" = predictions pooled over the test parts of folds 0 to 4 (the first repeat of bench_data_v193.folds, a partition of the
  patients), then one AUC. Tree and probe AUCs are not folded (the model picks the direction); indicator and rank AUCs are folded.
- NaN cells are filled with the training median of the fold (as bench_data_v193.prefilter) before a tree or probe is fit; the in-sample
  rank AUC uses the whole-column median (as spike_v219.auc).
- G1 reference R per indicator type = max folded AUC over the 200 reference features where that indicator is not constant; 0.5 if none.
- G4 compares the count of planted features kept per omic (tolerance max(2, 2 percent of that omic's planted features)) in every fold.
"""
import hashlib
import numpy as np
from scipy.stats import skew
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.tree import DecisionTreeClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

SEED = 2026; NFOLD = 5


def fold_list(y):
    """Folds 0 to 4, exactly as bench_data_v193.folds makes them (RepeatedStratifiedKFold 5 x 5, seed 2026, on the label strings)."""
    sp = list(RepeatedStratifiedKFold(n_splits=5, n_repeats=5, random_state=SEED).split(np.zeros(len(y)), y))
    return [(np.asarray(a), np.asarray(b)) for a, b in sp[:NFOLD]]


def _auc(y01, s):
    s = np.asarray(s, float)
    if np.isnan(s).any(): s = np.where(np.isnan(s), np.nanmedian(s), s)
    if np.all(s == s[0]): return 0.5
    return float(roc_auc_score(y01, s))


def folded(a):
    return max(a, 1 - a)


# ---------------------------------------------------------------- G1
def indicators(X, omic):
    """Boolean indicators per column (NaN cells are False)."""
    with np.errstate(all='ignore'):
        lo = np.nanmin(X, 0); hi = np.nanmax(X, 0)
    d = {'is_zero': X == 0, 'at_floor': X == lo[None, :], 'at_ceiling': X == hi[None, :]}
    if omic == 'meth': d['is_one'] = X == 1.0
    return d


def ind_auc(B, y01):
    """Folded AUC of each boolean column against the class; 0.5 where the indicator is constant. Also returns the non-constant mask."""
    y = np.asarray(y01, bool); tpr = B[y].mean(0); fpr = B[~y].mean(0); a = 0.5 * (1 + tpr - fpr)
    nc = B.any(0) & (~B).any(0); a = np.where(nc, np.maximum(a, 1 - a), 0.5); return a, nc


def g1(Xp, X0, omic, y01, Xref):
    Ip, I0, Ir = indicators(Xp, omic), indicators(X0, omic), indicators(Xref, omic); out = {'R': {}, 'n_fail': 0, 'worst': [], 'n_features': int(Xp.shape[1])}
    for k in Ip:
        ar, ncr = ind_auc(Ir[k], y01); R = float(ar[ncr].max()) if ncr.any() else 0.5; out['R'][k] = R
        ap, _ = ind_auc(Ip[k], y01); a0, _ = ind_auc(I0[k], y01)
        bad = (ap > R + 0.02) & (np.abs(ap - a0) > 0.002); out['n_fail'] += int(bad.sum())
        for j in np.flatnonzero(bad)[np.argsort(-ap[bad])][:5]: out['worst'].append({'indicator': k, 'feature': int(j), 'auc': float(ap[j]), 'parent_auc': float(a0[j]), 'R': R})
        out[f'max_auc_{k}'] = float(ap.max()) if len(ap) else 0.5
    out['worst'] = sorted(out['worst'], key=lambda d: -d['auc'])[:10]; out['pass'] = out['n_fail'] == 0; return out


# ---------------------------------------------------------------- shared fitting helpers
def _fill(X, tr):
    med = np.nanmedian(X[tr], axis=0); med = np.where(np.isnan(med), 0, med); return np.where(np.isnan(X), med, X)


def oof(make, X, y01, folds):
    p = np.full(len(y01), np.nan)
    for tr, te in folds:
        Xf = _fill(X, tr); m = make(); m.fit(Xf[tr], y01[tr]); p[te] = m.predict_proba(Xf[te])[:, 1]
    return p


# ---------------------------------------------------------------- G2
def g2_stats(X, y01, folds):
    """Per feature: folded rank AUC (in sample), out-of-fold AUC of a depth-1 and a depth-2 tree (min_samples_leaf 5, balanced). n x 3 array."""
    y01 = np.asarray(y01, int); te_all = np.concatenate([te for _, te in folds]); rows = []
    for j in range(X.shape[1]):
        x = X[:, j:j + 1]; ra = folded(_auc(y01, x[:, 0])); ta = []
        for d in (1, 2):
            p = oof(lambda: DecisionTreeClassifier(max_depth=d, min_samples_leaf=5, class_weight='balanced', random_state=SEED), x, y01, folds)
            ta.append(_auc(y01[te_all], p[te_all]))
        rows.append((ra, ta[0], ta[1]))
    return np.array(rows) if rows else np.zeros((0, 3))


def g2(Xp, X0, y01, folds, oracle, oracle_part=True):
    """Amendment A1 G2 (matched null). Trees are fit on each planted feature and on the same column of the unplanted parent with the same
    classes. Gate (A1 as written): a feature fails if its depth-1 or depth-2 tree AUC beats the parent's tree AUC of the same depth by more
    than 0.03, or beats oracle + 0.03 (the oracle part is off for null tasks, which have no plant and no oracle).
    Also reported, not a gate: the old absolute rule, and an excess reading (tree AUC minus the feature's own rank AUC, planted vs parent)."""
    Sp, S0 = g2_stats(Xp, y01, folds), g2_stats(X0, y01, folds)
    if len(Sp) == 0: return {'n_features': 0, 'n_fail': 0, 'pass': True}
    tp, t0 = Sp[:, 1:3], S0[:, 1:3]
    f_par = (tp > t0 + 0.03).any(1); f_or = (tp > oracle + 0.03).any(1) if oracle_part else np.zeros(len(Sp), bool); bad = f_par | f_or
    ex_p, ex_0 = tp - Sp[:, [0]], t0 - S0[:, [0]]; f_ex = (ex_p > ex_0 + 0.03).any(1)
    old = (tp.max(1) > oracle + 0.03) | (tp.max(1) > Sp[:, 0] + 0.03)
    out = {'rule': 'A1 matched null: tree AUC vs parent tree AUC (same depth) + 0.03, or vs oracle + 0.03', 'n_features': int(len(Sp)), 'n_fail': int(bad.sum()),
           'n_fail_parent_part': int(f_par.sum()), 'n_fail_oracle_part': int(f_or.sum()), 'oracle_part_used': bool(oracle_part),
           'reported_n_fail_excess_reading': int((f_ex | f_or).sum()), 'reported_n_fail_old_absolute_rule': int(old.sum()),
           'max_tree_auc': float(tp.max()), 'max_tree_minus_parent_tree': float((tp - t0).max()), 'median_tree_minus_parent_tree': float(np.median((tp - t0).max(1)))}
    o = np.argsort(-(tp - t0).max(1))[:10]
    out['worst'] = [{'feature': int(i), 'rank_auc': float(Sp[i, 0]), 'tree1_auc': float(tp[i, 0]), 'tree2_auc': float(tp[i, 1]), 'parent_tree1_auc': float(t0[i, 0]),
                     'parent_tree2_auc': float(t0[i, 1]), 'parent_rank_auc': float(S0[i, 0])} for i in o]
    out['pass'] = out['n_fail'] == 0; return out


# ---------------------------------------------------------------- G3
def probe_aucs(X, y01, folds):
    """Small XGB (CPU, depth 2, 200 trees, lr 0.1, seed 2026) and L2 logistic (C 1, standardized), out of fold over folds 0 to 4."""
    import xgboost as xgb
    from sklearn.pipeline import make_pipeline
    y01 = np.asarray(y01, int); te = np.concatenate([t for _, t in folds])
    px = oof(lambda: xgb.XGBClassifier(max_depth=2, n_estimators=200, learning_rate=0.1, random_state=SEED, tree_method='hist', n_jobs=4, verbosity=0), X, y01, folds)
    pl = oof(lambda: make_pipeline(StandardScaler(), LogisticRegression(C=1.0, max_iter=5000)), X, y01, folds)
    return _auc(y01[te], px[te]), _auc(y01[te], pl[te])


N_TWINS = 50   # A1.6


def twin_classes(n, n1, cohort_index, k=N_TWINS):
    """A1.5 and A1.6: the 50 random-class twins of a cohort (same class sizes, fixed seeds 2026 + 5000 + 100 x cohort index + i)."""
    out = []
    for i in range(k):
        rng = np.random.default_rng(SEED + 5000 + 100 * cohort_index + i); y01 = np.zeros(n, int); y01[rng.choice(n, n1, replace=False)] = 1; out.append(y01)
    return out


def twin_limits(X0, twins):
    """A1.6 null limits from the twins on the same (unplanted parent) columns: limit = max(0.03, max over the twins of the statistic + 0.02).
    Oracle side: twin XGB AUC - 0.5. L2 side: twin XGB AUC - twin L2 AUC."""
    ax, al = [], []
    for y01 in twins:
        a, b = probe_aucs(X0, y01, fold_list(y01.astype(str))); ax.append(a); al.append(b)
    ax, al = np.array(ax), np.array(al)
    return {'lim_oracle': float(max(0.03, (ax - 0.5).max() + 0.02)), 'lim_l2': float(max(0.03, (ax - al).max() + 0.02)), 'n_twins': int(len(ax)),
            'twin_xgb_auc': ax.round(4).tolist(), 'twin_l2_auc': al.round(4).tolist()}


def g3(X, y01, folds, oracle, lim):
    """A1.5 task-level gate. Fail if XGB AUC - oracle AUC > lim_oracle, or XGB AUC - L2 AUC > lim_l2 (limits from the twins)."""
    ax, al = probe_aucs(X, y01, folds)
    po, pl = bool(ax - oracle <= lim['lim_oracle']), bool(ax - al <= lim['lim_l2'])
    return {'xgb_auc': ax, 'l2_auc': al, 'oracle_auc': float(oracle), 'xgb_minus_oracle': float(ax - oracle), 'xgb_minus_l2': float(ax - al),
            'lim_oracle': lim['lim_oracle'], 'lim_l2': lim['lim_l2'], 'pass_vs_oracle': po, 'pass_vs_l2': pl, 'pass': bool(po and pl),
            'reported_old_rule_pass': bool(ax <= oracle + 0.03 and ax <= al + 0.05)}


# ---------------------------------------------------------------- G4
_PCACHE = {}


def g4(P, Q, idx, folds, keepfn):
    """Prefilter (bench_data_v193.prefilter, index form) on the training part of each fold, planted vs parent; count planted features kept."""
    out = {'folds': [], 'pass': True}; kept_share = {}
    for f, (tr, _) in enumerate(folds):
        row = {'fold': f}
        for o, jj in idx.items():
            X0, Xq = (P.mrna, Q.mrna) if o == 'mrna' else (P.meth, Q.meth)
            key = (id(X0), o, hashlib.sha1(np.asarray(tr).tobytes()).hexdigest())
            if key not in _PCACHE:
                if len(_PCACHE) > 64: _PCACHE.clear()
                _PCACHE[key] = keepfn(X0, tr)
            k0 = _PCACHE[key]; kq = k0 if Xq is X0 else keepfn(Xq, tr)
            n0 = int(np.isin(jj, k0).sum()); nq = int(np.isin(jj, kq).sum()); tol = max(2, 0.02 * len(jj)); ok = abs(n0 - nq) <= tol
            row[o] = {'planted': int(len(jj)), 'kept_parent': n0, 'kept_planted': nq, 'tol': tol, 'pass': bool(ok)}
            kept_share.setdefault(o, []).append(nq / max(len(jj), 1)); out['pass'] &= bool(ok)
        out['folds'].append(row)
    out['kept_share_planted'] = {o: float(np.mean(v)) for o, v in kept_share.items()}; out['pass'] = bool(out['pass']); return out


# ---------------------------------------------------------------- G5 (reported)
def _mom(X, y01):
    y = np.asarray(y01, bool)
    with np.errstate(all='ignore'):
        s1, s0 = np.nanstd(X[y], 0), np.nanstd(X[~y], 0); lr = np.log(np.where(s0 > 0, s1, np.nan) / np.where(s0 > 0, s0, np.nan))
        k = skew(X[y], 0, nan_policy='omit') - skew(X[~y], 0, nan_policy='omit')
    return np.asarray(lr, float), np.asarray(k, float)


def g5(Xp, y01, Xref):
    lp, kp = _mom(Xp, y01); lr, kr = _mom(Xref, y01); out = {}
    for nm, a, b in (('log_sd_ratio', lp, lr), ('skew_diff', kp, kr)):
        b = b[np.isfinite(b)]; a = a[np.isfinite(a)]
        if len(b) == 0 or len(a) == 0: out[nm] = None; continue
        lo, hi = np.percentile(b, [1, 99]); out[nm] = {'share_outside_ref_1_99': float(((a < lo) | (a > hi)).mean()), 'planted_median': float(np.median(a)), 'ref_1': float(lo), 'ref_99': float(hi)}
    return out
