#!/usr/bin/env python3
"""v222 analysis 1: learning curves (docs/PREREG_v222_standard.md section 2). Simple rows plus MRNA on the CPU; deep rows (--deep) on one GPU card type.
Nested stratified subsets of each outer training fold (v222_common.subsample_nested), sizes 10, 25, 50, 75, 100 percent, folds 0 to 9, test rows never changed.
Output: artifacts/curves_v222/<task>/f<size>/folds.csv (+ pred_fold<k>.csv); done guard per (task, size, fold). Only this task list is run:
    python curves_v222.py --task NAME [--folds 10] [--deep] [--shuffle-control]"""
import argparse, json, os, platform, sys, time, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.base import clone
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import LabelEncoder
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import v222_common as C
import bench_data_v193 as BD
warnings.filterwarnings('ignore')
SEED = 2026; OUT = BD.ROOT / 'artifacts/curves_v222'; HOST = platform.node()


def simple_cell(blocks, y, ncls, tr, te, fi, device='cpu'):
    """All simple rows plus MRNA on the kept rows tr. Returns {row: (prob, inner_f1)}, picks, times. Same code path as run_simple_baselines_v193.main."""
    import run_simple_baselines_v193 as S, candidates_v204 as K
    pf = BD.prefilter(blocks, tr); widths = {o: v.shape[1] for o, v in pf.items()}; X = np.hstack([pf[o] for o in widths])
    inner = StratifiedKFold(3, shuffle=True, random_state=SEED + fi); res, times = {}, {}
    from sklearn.model_selection import RandomizedSearchCV
    for name, (pipe, space) in S.spaces(widths, ncls, device).items():
        rs = RandomizedSearchCV(pipe, space, n_iter=S.NITER, cv=inner, scoring='f1_macro', random_state=SEED, n_jobs=6 if name != 'xgboost' else 3, error_score=0)
        t1 = time.time(); rs.fit(X[tr], y[tr]); res[name] = (rs.predict_proba(X[te]), rs.best_score_); times[name] = time.time() - t1
    t1 = time.time(); st, heads = C.stack_with_heads(X, y, tr, te, widths, ncls, inner); res.update(st); tl = time.time() - t1; times['late_equal'] = times['late_stack'] = tl
    best = max(res, key=lambda k: res[k][1]); res['best_simple'] = (res[best][0], res[best][1])
    t1 = time.time(); p = K.mrna_only_lr(pf, y, tr, te, ncls, SEED + fi); times['mrna_only_lr'] = time.time() - t1; res['mrna_only_lr'] = (p, float('nan'))
    assert np.allclose(p, heads[0], atol=1e-12), 'L1d: LE without the meth and miRNA heads differs from MRNA'   # LE(mRNA head only) == MRNA exactly
    cand = {k: res[k][1] for k in ('late_equal', 'enet_concat', 'xgboost', 'l2_concat')}; ip = max(cand, key=cand.get); res['INT'] = (res[ip][0], cand[ip])   # inner-CV pick, no hindsight
    return res, {'best_simple': best, 'INT': ip}, times


def deep_cell(blocks, y, ncls, tr, te, fi, method):
    import run_deep_baselines_v193 as D
    pf = BD.prefilter(blocks, tr); extra = {}
    if method in ('mmdynamics', 'mogonet'):
        run, grid = (D.mmdyn_run, D.MM_GRID) if method == 'mmdynamics' else (D.mogonet_run, D.mo_grid('x'))
        prob, f_val, extra, t_tune, t_fit = D.select_and_fit(run, grid, pf, y, tr, te, SEED + fi, ncls)
    elif method == 'cmgl':
        prob, kk, t_tune = D.cmgl_fit(pf, y, tr, te, fi, ncls); extra = {'setting': json.dumps({'knn_k': int(kk)})}
    else:
        prob, t_fit, t_pred = D.tabpfnwide_fit(pf, y, tr, te, ncls); t_tune = t_fit
    bad = ~np.isfinite(prob).all(1)
    if bad.any(): prob = prob.copy(); prob[bad] = np.bincount(y[tr], minlength=ncls) / len(tr); extra['nan_rows'] = int(bad.sum())
    return prob, extra, t_tune


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--task', required=True); ap.add_argument('--folds', type=int, default=10); ap.add_argument('--deep', action='store_true')
    ap.add_argument('--methods', nargs='+', default=['mmdynamics', 'tabpfnwide', 'cmgl']); ap.add_argument('--device', default='cpu'); ap.add_argument('--shuffle-control', action='store_true')
    ap.add_argument('--sizes', nargs='+', type=float, default=C.SIZES); ap.add_argument('--out', default=None); a = ap.parse_args()
    out_root = Path(a.out) if a.out else OUT / ('shuffle_control' if a.shuffle_control else ('deep' if a.deep else 'simple'))
    blocks, ystr, ids = BD.load(a.task); le = LabelEncoder().fit(ystr); y0 = le.transform(ystr); ncls = len(le.classes_); fl = BD.folds(a.task, ystr)
    rng = np.random.default_rng(7)
    # L1a: eligibility is decided from labels only, for every fold, before any fit. A size with one failing fold is "not scored" for the task.
    elig = {}
    for f in a.sizes:
        elig[f] = all(C.eligible(C.subsample_nested(fl[fi][0], y0, f, SEED + fi), y0, ncls) for fi in range(min(a.folds, len(fl))))
    d0 = out_root / a.task; d0.mkdir(parents=True, exist_ok=True)
    (d0 / 'eligibility.json').write_text(json.dumps({str(f): bool(v) for f, v in elig.items()}))
    print(a.task, 'eligibility', elig, flush=True)
    jobs = [(m, f) for m in (a.methods if a.deep else ['simple']) for f in a.sizes]
    for fi in range(min(a.folds, len(fl))):
        tr_full, te = fl[fi]
        for m, f in jobs:
            if not elig[f]: continue
            tag = f'f{int(round(f * 100)):03d}'; d = d0 / (m if a.deep else '') / tag if a.deep else d0 / tag; d.mkdir(parents=True, exist_ok=True)
            fp = d / 'folds.csv'; rows = pd.read_csv(fp).to_dict('records') if fp.exists() else []
            if any(r['fold'] == fi for r in rows): continue
            kept = C.subsample_nested(tr_full, y0, f, SEED + fi)
            assert set(kept) <= set(tr_full) and not (set(kept) & set(te)) and (te == fl[fi][1]).all()    # L1a
            y = y0
            if a.shuffle_control:   # L1b: training labels shuffled among the kept rows; test labels shuffled the same way for the chance level
                y = y0.copy(); r2 = np.random.default_rng(100 + fi); y[kept] = y0[kept][r2.permutation(len(kept))]; yt = y0[te][r2.permutation(len(te))]
            t0 = time.time()
            if not a.deep:
                res, picks, times = simple_cell(blocks, y, ncls, kept, te, fi, a.device); ytest = y0[te]
                from sklearn.metrics import f1_score
                preds = []
                for name, (p, inner_f1) in res.items():
                    pr = p.argmax(1); rows.append({'task': a.task, 'size': f, 'fold': fi, 'method': name, 'n_kept': len(kept), 'inner_f1': inner_f1, 'f1_macro': f1_score(ytest, pr, average='macro'),
                                                   'acc': float((pr == ytest).mean()), 'f1_chance': (f1_score(yt, pr, average='macro') if a.shuffle_control else float('nan')), 'pick': picks.get(name, ''), 'sec': times.get(name, float('nan')), 'host': HOST, 'device': a.device})
                    preds.append(pd.DataFrame(p, columns=[f'p_{c}' for c in le.classes_]).assign(task=a.task, size=f, fold=fi, method=name, idx=te, truth=ystr[te]))
                pd.concat(preds).to_csv(d / f'pred_fold{fi}.csv', index=False)
                print(f'  {a.task} {tag} fold {fi} {time.time() - t0:.0f}s', {r["method"]: round(r['f1_macro'], 3) for r in rows if r['fold'] == fi}, flush=True)
            else:
                prob, extra, t_tune = deep_cell(blocks, y, ncls, kept, te, fi, m)
                from sklearn.metrics import f1_score
                pr = prob.argmax(1); rows.append({'task': a.task, 'size': f, 'fold': fi, 'method': m, 'n_kept': len(kept), 'f1_macro': f1_score(y0[te], pr, average='macro'), 'acc': float((pr == y0[te]).mean()),
                                                  'sec': time.time() - t0, 'sec_tuning': t_tune, 'host': HOST, 'gpu': os.popen('nvidia-smi --query-gpu=name --format=csv,noheader').read().strip(), **extra})
                pd.DataFrame(prob, columns=[f'p_{c}' for c in le.classes_]).assign(task=a.task, size=f, fold=fi, method=m, idx=te, truth=ystr[te]).to_csv(d / f'pred_fold{fi}.csv', index=False)
                print(f'  {m} {a.task} {tag} fold {fi} {time.time() - t0:.0f}s f1 {rows[-1]["f1_macro"]:.3f}', flush=True)
            pd.DataFrame(rows).to_csv(fp, index=False)
    (d0 / 'COMPLETE').write_text('complete\n')


if __name__ == '__main__':
    main()
