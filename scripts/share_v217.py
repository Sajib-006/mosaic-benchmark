#!/usr/bin/env python3
"""v212 bio step 2: stable biomarkers. One-vs-rest L1 logistic on per-omic top-variance features (mRNA 2000, promoter methylation per gene 2000, miRNA 300),
z-scored on training rows. Folds 0 to 9 of the shared 5 x 5 scheme (artifacts/bench_v193/folds). C chosen once per cohort by inner 3-fold CV (macro-F1) on fold 0 training rows.
Also single-omic models (same C) on the same folds for per-class AUC. Old cohorts only."""
import sys, json, warnings, numpy as np, pandas as pd
from pathlib import Path
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score, roc_auc_score
from sklearn.model_selection import StratifiedKFold
warnings.filterwarnings('ignore')
ROOT = Path(str(__import__('pathlib').Path(__file__).resolve().parents[1])); OUT = ROOT / 'artifacts/share_v217'
name = sys.argv[1]; assert not name.startswith('f_')
CG = [0.01, 0.03, 0.1, 0.3, 1.0]; KTOP = {'mrna': 2000, 'meth': 2000, 'mirna': 300}; OM = ['mrna', 'meth', 'mirna']
c = np.load(OUT / f'_cache/{name}.npz', allow_pickle=True); cls = np.unique(c['y']); y = np.searchsorted(cls, c['y']); K = len(cls)
RAW = {'mrna': c['mrna'], 'meth': c['meth_gene'], 'mirna': c['mirna']}; NAMES = {'mrna': c['mrna_names'], 'meth': c['meth_names'], 'mirna': c['mirna_names']}
folds = [(np.array(a), np.array(b)) for a, b in json.loads((ROOT / f'artifacts/bench_v193/folds/{name}.json').read_text())][:10]


def build(tr, omics=OM):
    cols, feats = [], []
    for o in omics:
        X = RAW[o]; v = X[tr].var(0); keep = np.argsort(-v)[:KTOP[o]]; mu = X[tr][:, keep].mean(0); sd = X[tr][:, keep].std(0); sd = np.where(sd < 1e-6, 1, sd)
        cols.append((X[:, keep] - mu) / sd); feats += [(o, NAMES[o][j]) for j in keep]
    return np.hstack(cols).astype(np.float32), feats


def fit(X, yy, C):
    ks = [1] if K == 2 else range(K); W = np.zeros((K, X.shape[1])); b = np.zeros(K)
    for k in ks:
        m = LogisticRegression(penalty='l1', solver='liblinear', C=C, class_weight='balanced', max_iter=2000).fit(X, (yy == k).astype(int)); W[k] = m.coef_[0]; b[k] = m.intercept_[0]
    if K == 2: W[0] = -W[1]; b[0] = -b[1]
    return W, b


def score(W, b, X): return X @ W.T + b


def macro(yy, S): return f1_score(yy, S.argmax(1), average='macro')


tr0 = folds[0][0]; cv = StratifiedKFold(3, shuffle=True, random_state=2026); res = {}
for C in CG:
    f = []
    for a, bq in cv.split(np.zeros(len(tr0)), y[tr0]):
        X, _ = build(tr0[a]); W, b = fit(X[tr0[a]], y[tr0[a]], C); f.append(macro(y[tr0[bq]], score(W, b, X[tr0[bq]])))
    res[C] = float(np.mean(f)); print(name, 'C', C, res[C], flush=True)
Cbest = max(res, key=res.get); print(name, 'best C', Cbest, flush=True)
W_all, rows, feats0 = [], [], None
for fi, (tr, te) in enumerate(folds):
    X, feats = build(tr); W, b = fit(X[tr], y[tr], Cbest); S = score(W, b, X[te])
    auc = [roc_auc_score(y[te] == k, S[:, k]) for k in range(K)]; r = {'fold': fi, 'omics': 'all', 'f1': macro(y[te], S), **{f'auc_{cls[k]}': auc[k] for k in range(K)}}; rows.append(r)
    W_all.append((W, feats))
    for o in OM:
        Xo, fo = build(tr, [o]); Wo, bo = fit(Xo[tr], y[tr], Cbest); So = score(Wo, bo, Xo[te])
        rows.append({'fold': fi, 'omics': o, 'f1': macro(y[te], So), **{f'auc_{cls[k]}': roc_auc_score(y[te] == k, So[:, k]) for k in range(K)}})
    print(name, 'fold', fi, 'f1', round(r['f1'], 3), 'nnz', int((W != 0).sum()), flush=True)
pd.DataFrame(rows).assign(C=Cbest).to_csv(OUT / f'perf_{name}.csv', index=False)
# stable biomarkers
tab = {}; share = {k: np.zeros((10, 3)) for k in range(K)}; nsel = {k: np.zeros((10, 3)) for k in range(K)}
for fi, (W, feats) in enumerate(W_all):
    om = np.array([o for o, _ in feats]); nm = [n for _, n in feats]
    for k in range(K):
        for j in np.nonzero(W[k])[0]: tab.setdefault((k, om[j], nm[j]), []).append(W[k, j])
        for oi, o in enumerate(OM): share[k][fi, oi] = np.abs(W[k][om == o]).sum(); nsel[k][fi, oi] = (W[k][om == o] != 0).sum()
out = []
for (k, o, n), v in tab.items():
    if len(v) >= 8:
        v = np.array(v); sg = np.sign(np.median(v)); out.append({'class': cls[k], 'feature': n, 'omic': o, 'folds_selected': len(v), 'sign': '+' if sg > 0 else '-', 'sign_agree': float((np.sign(v) == sg).mean()), 'mean_coef': float(v.mean() * 1.0), 'mean_abs_coef': float(np.abs(v).mean())})
df = pd.DataFrame(out).sort_values(['class', 'mean_abs_coef'], ascending=[True, False]); df.to_csv(OUT / f'{name}.csv', index=False)
sh = []
for k in range(K):
    s = share[k].mean(0); sh.append({'cohort': name, 'class': cls[k], 'share_mrna': s[0] / s.sum(), 'share_meth': s[1] / s.sum(), 'share_mirna': s[2] / s.sum(), 'nnz_mrna': nsel[k][:, 0].mean(), 'nnz_meth': nsel[k][:, 1].mean(), 'nnz_mirna': nsel[k][:, 2].mean(), 'n_stable': int((df['class'] == cls[k]).sum())})
pd.DataFrame(sh).to_csv(OUT / f'share_{name}.csv', index=False); print(name, 'done; stable', len(df), flush=True)
