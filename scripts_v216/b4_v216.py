#!/usr/bin/env python3
"""v216 B4: shared errors are boundary tumors. Bars and details: docs/PREREG_bio_v216.md (commit 50cfe00, addenda A2 and A2e).
Usage: b4_v216.py <outdir>"""
import sys, os, json, glob
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
R = str(__import__('pathlib').Path(__file__).resolve().parents[1]); S = f'{R}/data/raw/bench_v192/sets'; FD = f'{R}/artifacts/bench_v193/folds'
A = f'{R}/artifacts/bench_v193/simple'; DP = f'{R}/artifacts/bench_v193/deep'; M = f'{R}/artifacts/bench_v204/mrna_only_lr'
O = sys.argv[1]; os.makedirs(O, exist_ok=True)
SIMPLE = ['enet_concat', 'l2_concat', 'svm_rbf', 'xgboost', 'late_equal', 'late_stack']
def dump(name, res): json.dump(res, open(f'{O}/{name}.json', 'w'), indent=1, default=float); print(json.dumps(res, indent=1, default=float)[:6000], flush=True)
TASKS = sorted(os.path.basename(f)[:-4] for f in glob.glob(S + '/*.npz') if os.path.basename(f).startswith(('f_', 'm_', 'd_')))

def per_method_preds(name, y, cls, folds):
    P = {}  # method -> list of (idx array, pred array)
    def add(m, idx, pr): P.setdefault(m, []).append((np.asarray(idx), np.asarray(pr)))
    for k in range(len(folds)):
        f = f'{A}/{name}/pred_fold{k}.csv'
        if os.path.exists(f):
            g = pd.read_csv(f); pc = [c for c in g.columns if c.startswith('p_')]
            for m in SIMPLE:
                h = g[g.method == m]
                if len(h): add(m, h.idx.values, [c[2:] for c in np.array(pc)[h[pc].values.argmax(1)]])
        for dm in sorted(glob.glob(f'{DP}/*/{name}/pred_fold{k}.csv')):
            g = pd.read_csv(dm); pc = [c for c in g.columns if c.startswith('p_')]
            add(dm.split('/')[-3], g.idx.values, [c[2:] for c in np.array(pc)[g[pc].values.argmax(1)]])
        pm = f'{M}/{name}/prob_fold{k}.npy'
        if os.path.exists(pm):
            Pm = np.load(pm); te = np.array(folds[k][1])
            if Pm.shape == (len(te), len(cls)): add('mrna_only_lr', te, np.array(cls)[Pm.argmax(1)])
    out = {}
    for m, L in P.items():
        idx = np.concatenate([a for a, _ in L]); pr = np.concatenate([b for _, b in L])
        d = pd.DataFrame({'idx': idx, 'pr': pr})
        def mode(v):
            vc = v.value_counts(); top = vc[vc == vc.max()].index; return sorted(top, key=cls.index)[0]
        out[m] = d.groupby('idx').pr.agg(mode)
    return out

rows = []; tumor_rows = []
for name in TASKS:
    z = np.load(f'{S}/{name}.npz', allow_pickle=True); y = z['y'].astype(str); ids = z['ids'].astype(str); cls = sorted(set(y.tolist()))
    folds = json.load(open(f'{FD}/{name}.json'))
    P = per_method_preds(name, y, cls, folds); methods = sorted(P)
    r = dict(task=name, n_methods=len(methods), methods=';'.join(methods))
    if len(methods) < 7: r['status'] = 'fewer than 7 methods'; rows.append(r); continue
    W = pd.DataFrame({m: P[m] for m in methods})  # rows idx with out-of-fold preds
    W = W.dropna(); truth = y[W.index.values]
    wrong = (W.values != truth[:, None]); frac = wrong.mean(1); shared = frac >= 9 / 11
    # mRNA centroid evidence, all rows
    X = z['mrna_X'].astype(np.float32); med = np.nanmedian(X, 0); med = np.where(np.isnan(med), 0, med); X = np.where(np.isnan(X), med, X)
    keep = np.argsort(-X.var(0))[:2000]; Z = X[:, keep]; Z = (Z - Z.mean(0)) / (Z.std(0) + 1e-6)
    C = np.stack([Z[y == c].mean(0) for c in cls]); Zc = Z - Z.mean(1, keepdims=True); Cc = C - C.mean(1, keepdims=True)
    corr = (Zc @ Cc.T) / (np.linalg.norm(Zc, axis=1)[:, None] * np.linalg.norm(Cc, axis=1)[None, :])
    srt = np.sort(corr, 1); gap = srt[:, -1] - srt[:, -2]; nearest = np.array(cls)[corr.argmax(1)]
    low = gap <= np.quantile(gap, 0.25); flag_all = (nearest != y) | low
    fl = flag_all[W.index.values]
    t = [[int((shared & fl).sum()), int((shared & ~fl).sum())], [int((~shared & fl).sum()), int((~shared & ~fl).sum())]]
    r.update(n_tumors=len(W), n_shared=int(shared.sum()), table=t)
    for i, ix in enumerate(W.index.values):
        tumor_rows.append(dict(task=name, patient=ids[ix], truth=truth[i], frac_wrong=float(frac[i]), shared=bool(shared[i]), nearest=nearest[ix], gap=float(gap[ix]), low_gap=bool(low[ix]), flag=bool(fl[i])))
    if shared.sum() < 8: r['status'] = 'NOT TESTABLE (fewer than 8 shared errors)'; rows.append(r); continue
    orr, p = fisher_exact(t); r.update(status='tested', odds_ratio=float(orr), p=float(p), flag_rate_shared=float(fl[shared].mean()), flag_rate_other=float(fl[~shared].mean()),
                                      pass_task=bool(orr >= 2 and p < 0.01))
    rows.append(r); print(name, r['n_methods'], r['n_shared'], r.get('odds_ratio'), r.get('p'), flush=True)
tb = pd.DataFrame(rows); tb.to_csv(f'{O}/b4_tasks.csv', index=False); pd.DataFrame(tumor_rows).to_csv(f'{O}/b4_tumors.csv', index=False)
n_pass = int(tb.get('pass_task', pd.Series(dtype=bool)).fillna(False).astype(bool).sum())
res = dict(n_tasks=len(tb), n_tested=int((tb.status == 'tested').sum()), n_pass=n_pass, PASS=bool(n_pass >= 3),
           rows=tb.drop(columns=['methods']).to_dict('records'))
dump('b4', res); open(f'{O}/COMPLETE', 'w').close()
