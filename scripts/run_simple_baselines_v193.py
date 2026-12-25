#!/usr/bin/env python3
"""v193 step 1: tuned simple baselines on the fixed 5 x 5 folds (docs/PLAN_v193_method.md).
Each method: 20 random settings, chosen by inner stratified 3-fold CV (macro-F1) on the outer training part only.
Supervised feature selection (ANOVA top-k per omic) sits inside the pipeline, so it is refit in every inner fold."""
from pathlib import Path
import argparse, json, sys, time, warnings
import numpy as np
import pandas as pd
from scipy.stats import loguniform, uniform
from sklearn.base import clone
from sklearn.compose import ColumnTransformer
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import accuracy_score, f1_score, roc_auc_score
from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler, LabelEncoder
from sklearn.svm import SVC
from xgboost import XGBClassifier

sys.path.insert(0, '/mnt/disk/sajibacharjeedip/projects/MOSAIC/scripts')
import bench_data_v193 as BD

import platform, os
HOST = platform.node()
OUT = BD.ROOT / 'artifacts/bench_v193/simple'; SEED = 2026; NITER = 20; warnings.filterwarnings('ignore')


def selector(widths, k):
    cols, s = [], 0
    for o, w in widths.items(): cols.append((o, Pipeline([('k', SelectKBest(f_classif, k=min(k, w))), ('sc', StandardScaler())]), list(range(s, s + w)))); s += w
    return ColumnTransformer(cols)


def spaces(widths, ncls, device='cpu'):
    sel = lambda: selector(widths, 1000)
    ks = [500, 1000, 2000]
    return {
        'enet_concat': (Pipeline([('sel', sel()), ('m', LogisticRegression(penalty='elasticnet', solver='saga', class_weight='balanced', max_iter=3000, tol=1e-3))]),
                        {'sel': [selector(widths, k) for k in ks], 'm__C': loguniform(1e-3, 10), 'm__l1_ratio': uniform(0, 1)}),
        'l2_concat': (Pipeline([('sel', sel()), ('m', LogisticRegression(class_weight='balanced', max_iter=3000))]),
                      {'sel': [selector(widths, k) for k in ks], 'm__C': loguniform(1e-4, 10)}),
        'svm_rbf': (Pipeline([('sel', sel()), ('m', SVC(probability=True, class_weight='balanced', random_state=SEED))]),
                    {'sel': [selector(widths, k) for k in ks], 'm__C': loguniform(1e-1, 100), 'm__gamma': loguniform(1e-5, 1e-2)}),
        'xgboost': (Pipeline([('sel', sel()), ('m', XGBClassifier(n_jobs=2, tree_method='hist', device=device, random_state=SEED, eval_metric='mlogloss'))]),
                    {'sel': [selector(widths, k) for k in ks], 'm__n_estimators': [200, 400, 800], 'm__max_depth': [2, 3, 4, 6], 'm__learning_rate': loguniform(1e-2, 3e-1),
                     'm__subsample': uniform(0.6, 0.4), 'm__colsample_bytree': uniform(0.3, 0.7), 'm__min_child_weight': [1, 3, 5]}),
    }


def per_omic_stack(X, y, tr, te, widths, ncls, inner, drop=None):
    """Late fusion: tuned L2 logistic per omic (k, C by inner CV), then equal average and a stacked LR on inner OOF probabilities."""
    s, P_te, OOF = 0, [], []
    for o, w in widths.items():
        idx = list(range(s, s + w)); s += w
        pipe = Pipeline([('k', SelectKBest(f_classif)), ('sc', StandardScaler()), ('m', LogisticRegression(class_weight='balanced', max_iter=3000))])
        rs = RandomizedSearchCV(pipe, {'k__k': [min(k, w) for k in (250, 500, 1000, 2000)], 'm__C': loguniform(1e-4, 10)}, n_iter=NITER, cv=inner, scoring='f1_macro', random_state=SEED, n_jobs=6)
        rs.fit(X[np.ix_(tr, idx)], y[tr]); best = rs.best_estimator_
        P_te.append(best.predict_proba(X[np.ix_(te, idx)]))
        oof = np.zeros((len(tr), ncls))
        for a, b in inner.split(np.zeros(len(tr)), y[tr]):
            m = clone(best).fit(X[np.ix_(tr[a], idx)], y[tr][a]); oof[b] = m.predict_proba(X[np.ix_(tr[b], idx)])
        OOF.append(oof)
    eq_te, eq_oof = np.mean([p for p, o in zip(P_te, widths) if o != drop], 0), np.mean(OOF, 0)
    meta = LogisticRegression(class_weight='balanced', max_iter=3000).fit(np.hstack(OOF), y[tr])
    st_oof = np.zeros_like(eq_oof)
    for a, b in inner.split(np.zeros(len(tr)), y[tr]):
        st_oof[b] = LogisticRegression(class_weight='balanced', max_iter=3000).fit(np.hstack(OOF)[a], y[tr][a]).predict_proba(np.hstack(OOF)[b])
    return {'late_equal': (eq_te, f1_score(y[tr], eq_oof.argmax(1), average='macro')),
            'late_stack': (meta.predict_proba(np.hstack(P_te)), f1_score(y[tr], st_oof.argmax(1), average='macro'))}


def metrics(y, p, ncls):
    pred = p.argmax(1); d = {'acc': accuracy_score(y, pred), 'f1_macro': f1_score(y, pred, average='macro'), 'f1_weighted': f1_score(y, pred, average='weighted')}
    if ncls == 2: d['auc'] = roc_auc_score(y, p[:, 1])
    return d


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--dataset', required=True); ap.add_argument('--device', default='cpu'); ap.add_argument('--max-folds', type=int, default=25); ap.add_argument('--noise', type=float, default=0.0); ap.add_argument('--label-frac', type=float, default=1.0); a = ap.parse_args()
    tag = (f'_noise{int(round(a.noise * 100))}' if a.noise > 0 else '') + (f'_lf{int(round(a.label_frac * 100))}' if a.label_frac < 1 else ''); out = OUT / (a.dataset + tag); out.mkdir(parents=True, exist_ok=True)
    import sklearn, xgboost
    (out / 'environment.json').write_text(json.dumps({'host': HOST, 'cpu': platform.processor(), 'n_cpu': os.cpu_count(), 'python': platform.python_version(),
        'numpy': np.__version__, 'sklearn': sklearn.__version__, 'xgboost': xgboost.__version__, 'device': a.device,
        'gpu': os.popen('nvidia-smi --query-gpu=name --format=csv,noheader').read().strip(), 'cuda_visible': os.environ.get('CUDA_VISIBLE_DEVICES'),
        'note': 'shared server; these timings are for bookkeeping only, not for the paper'}, indent=2))
    blocks, ystr, ids = BD.load(a.dataset); le = LabelEncoder().fit(ystr); y0 = le.transform(ystr); ncls = len(le.classes_)
    rows, preds = [], []
    done = pd.read_csv(out / 'folds.csv') if (out / 'folds.csv').exists() else None
    for fi, (tr, te) in enumerate(BD.folds(a.dataset, ystr)):
        if fi >= a.max_folds: break
        y = BD.noisy(y0, tr, a.noise, SEED + fi); tr = BD.subsample(tr, y, a.label_frac, SEED + fi)
        if done is not None and fi in set(done.fold): rows += done[done.fold == fi].to_dict('records'); continue
        t0 = time.time(); pf = BD.prefilter(blocks, tr); widths = {o: v.shape[1] for o, v in pf.items()}; X = np.hstack([pf[o] for o in widths])
        inner = StratifiedKFold(3, shuffle=True, random_state=SEED + fi); res, times = {}, {}
        for name, (pipe, space) in spaces(widths, ncls, a.device).items():
            rs = RandomizedSearchCV(pipe, space, n_iter=NITER, cv=inner, scoring='f1_macro', random_state=SEED, n_jobs=6 if name != 'xgboost' else 3, error_score=0)
            t1 = time.time(); rs.fit(X[tr], y[tr]); t_tune = time.time() - t1
            t1 = time.time(); clone(rs.best_estimator_).fit(X[tr], y[tr]); t_fit = time.time() - t1
            t1 = time.time(); p = rs.predict_proba(X[te]); t_pred = time.time() - t1
            res[name] = (p, rs.best_score_); times[name] = (t_tune, t_fit, t_pred)
        t1 = time.time(); res.update(per_omic_stack(X, y, tr, te, widths, ncls, inner)); tl = time.time() - t1
        times['late_equal'] = times['late_stack'] = (tl, float('nan'), float('nan'))
        best = max(res, key=lambda k: res[k][1]); res['best_simple'] = (res[best][0], res[best][1]); times['best_simple'] = (sum(v[0] for v in times.values()), float('nan'), float('nan'))
        for name, (p, inner_f1) in res.items():
            tt = times.get(name, (float('nan'),) * 3)
            rows.append({'dataset': a.dataset, 'fold': fi, 'method': name, 'inner_f1': inner_f1, 'pick': best if name == 'best_simple' else '',
                         'sec_tuning': tt[0], 'sec_single_fit': tt[1], 'sec_predict': tt[2], 'device': a.device, 'host': HOST, **metrics(y[te], p, ncls)})
            preds.append(pd.DataFrame(p, columns=[f'p_{c}' for c in le.classes_]).assign(dataset=a.dataset, fold=fi, method=name, idx=te, truth=ystr[te]))
        pd.DataFrame(rows).to_csv(out / 'folds.csv', index=False); pd.concat(preds).to_csv(out / f'pred_fold{fi}.csv', index=False); preds = []
        print(f'  {a.dataset} fold {fi} {time.time() - t0:.0f}s', {k: round(metrics(y[te], v[0], ncls)['f1_macro'], 3) for k, v in res.items()}, 'pick', best, flush=True)
    g = pd.DataFrame(rows).groupby('method')[['acc', 'f1_macro', 'f1_weighted'] + (['auc'] if ncls == 2 else [])].agg(['mean', 'sem']).round(4)
    print(g.to_string()); g.to_csv(out / 'summary.csv'); (out / 'COMPLETE').write_text('complete\n')


if __name__ == '__main__':
    main()
