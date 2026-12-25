#!/usr/bin/env python3
"""v222 analysis 2: missing omics (docs/PREREG_v222_standard.md section 3).
2a  --mode testtime : per fold one model fit on three omics; conditions at test time: full, drop_meth, drop_mirna, drop_mrna, drop_meth_mirna.
    mask  : the test block is set to the training median (the prefilter's own fill rule; only test rows are touched)
    drop  : LE only, the head of the missing omic is left out of the equal average (MRNA: unchanged, or cannot run when mRNA is missing)
    refit : ENET, L2C, XGB refit on the omics left (same grid, same inner folds)
2b  --mode allpat   : complete-case vs all-patient training, same complete-case test patients (sets a_<task>.npz hold the added patients, see build_allpat_v222.py)
Usage: python missing_v222.py --task NAME --mode testtime|allpat [--folds 5|10] [--no-xgb-refit]"""
import argparse, hashlib, json, platform, sys, time, warnings
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import loguniform
from sklearn.base import clone
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score
from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import LabelEncoder, StandardScaler
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import v222_common as C
import bench_data_v193 as BD
warnings.filterwarnings('ignore')
SEED = 2026; NITER = 20; HOST = platform.node(); OUT = BD.ROOT / 'artifacts/missing_v222'
OM = ['mrna', 'meth', 'mirna']
CONDS = {'full': [], 'drop_meth': ['meth'], 'drop_mirna': ['mirna'], 'drop_mrna': ['mrna'], 'drop_meth_mirna': ['meth', 'mirna']}


def head_search(Xo, y, rows, w, inner):
    """One tuned L2 logistic head (same pipeline, grid, search seed as per_omic_stack and mrna_only_lr). Fit on `rows`."""
    pipe = Pipeline([('k', SelectKBest(f_classif)), ('sc', StandardScaler()), ('m', LogisticRegression(class_weight='balanced', max_iter=3000))])
    rs = RandomizedSearchCV(pipe, {'k__k': [min(k, w) for k in (250, 500, 1000, 2000)], 'm__C': loguniform(1e-4, 10)}, n_iter=NITER, cv=inner, scoring='f1_macro', random_state=SEED, n_jobs=6)
    rs.fit(Xo[rows], y[rows]); return rs.best_estimator_


def concat_search(name, X, y, tr, widths, ncls, inner, device='cpu'):
    import run_simple_baselines_v193 as S
    pipe, space = S.spaces(widths, ncls, device)[name]
    rs = RandomizedSearchCV(pipe, space, n_iter=NITER, cv=inner, scoring='f1_macro', random_state=SEED, n_jobs=6 if name != 'xgboost' else 3, error_score=0)
    rs.fit(X[tr], y[tr]); return rs


def sub_cols(widths, keep):
    off, s = {}, 0
    for o, w in widths.items(): off[o] = np.arange(s, s + w); s += w
    cols = np.concatenate([off[o] for o in widths if o in keep]); return cols, {o: widths[o] for o in widths if o in keep}


def f1(y, p): return float(f1_score(y, p.argmax(1), average='macro'))


def stored_check(task, fi, got):
    """L2a: full condition reproduces the stored fold scores. LE, L2C, MRNA within 1e-6 (same code, CPU); ENET within 0.01; XGB reported only."""
    sp = BD.ROOT / f'artifacts/bench_v193/simple/{task}/folds.csv'; mp = BD.ROOT / f'artifacts/bench_v204/mrna_only_lr/{task}/folds.csv'; out = {}
    if sp.exists():
        g = pd.read_csv(sp); g = g[g.fold == fi].set_index('method').f1_macro
        for r, tol in (('late_equal', 1e-6), ('l2_concat', 1e-6), ('enet_concat', 0.01)):
            if r in g.index and r in got: out[r] = (float(got[r]), float(g[r]), bool(abs(got[r] - g[r]) <= tol))
        if 'xgboost' in g.index and 'xgboost' in got: out['xgboost'] = (float(got['xgboost']), float(g['xgboost']), True)
    if mp.exists():
        g = pd.read_csv(mp); g = g[g.fold == fi]
        if len(g) and 'mrna_only_lr' in got: out['mrna_only_lr'] = (float(got['mrna_only_lr']), float(g.f1_macro.iloc[0]), bool(abs(got['mrna_only_lr'] - g.f1_macro.iloc[0]) <= 1e-6))
    return out


def run_testtime(task, folds, no_xgb_refit, device='cpu'):
    import candidates_v204 as K
    blocks, ystr, ids = BD.load(task); le = LabelEncoder().fit(ystr); y = le.transform(ystr); ncls = len(le.classes_); fl = BD.folds(task, ystr)
    d = OUT / 'testtime' / task; d.mkdir(parents=True, exist_ok=True); fp = d / 'folds.csv'; rows = pd.read_csv(fp).to_dict('records') if fp.exists() else []; log = []
    for fi in range(folds):
        if any(r['fold'] == fi for r in rows): continue
        tr, te = fl[fi]; t0 = time.time(); pf = BD.prefilter(blocks, tr); widths = {o: pf[o].shape[1] for o in OM}; X = np.hstack([pf[o] for o in OM])
        off = {}; s = 0
        for o in OM: off[o] = np.arange(s, s + widths[o]); s += widths[o]
        med = {o: np.median(pf[o][tr], axis=0) for o in OM}; inner = StratifiedKFold(3, shuffle=True, random_state=SEED + fi); hash0 = hashlib.sha256(X[tr].tobytes()).hexdigest()
        def masked(drop):
            Xm = X.copy()
            for o in drop: Xm[np.ix_(te, off[o])] = med[o]     # only test rows are touched
            assert hashlib.sha256(Xm[tr].tobytes()).hexdigest() == hash0                       # L2b: training matrix identical in every condition
            return Xm
        # heads (one per omic)
        heads = {o: head_search(pf[o], y, tr, widths[o], inner) for o in OM}
        P = {o: heads[o].predict_proba(pf[o][te]) for o in OM}; Pm = {o: heads[o].predict_proba(np.tile(med[o], (len(te), 1))) for o in OM}
        pm = K.mrna_only_lr(pf, y, tr, te, ncls, SEED + fi); assert np.allclose(pm, P['mrna'], atol=1e-12), 'L2a: MRNA differs from the mRNA head'
        yt = y[te]; rec = lambda row, mode, cond, p: rows.append({'task': task, 'fold': fi, 'row': row, 'mode': mode, 'cond': cond, 'f1_macro': (f1(yt, p) if p is not None else float('nan')),
                                                                 'acc': (float((p.argmax(1) == yt).mean()) if p is not None else float('nan')), 'host': HOST})
        for cond, drop in CONDS.items():
            keep = [o for o in OM if o not in drop]
            if cond == 'full': rec('late_equal', 'full', 'full', np.mean([P[o] for o in OM], 0)); continue
            ple = np.mean([P[o] for o in keep], 0); rec('late_equal', 'drop', cond, ple)
            rec('late_equal', 'mask', cond, np.mean([(Pm[o] if o in drop else P[o]) for o in OM], 0))
            if cond == 'drop_meth_mirna': assert np.allclose(ple, pm, atol=1e-12), 'L2a: LE with meth and miRNA heads dropped differs from MRNA'
            rec('mrna_only_lr', 'drop', cond, None if 'mrna' in drop else pm)
        rec('mrna_only_lr', 'full', 'full', pm)
        for name in ('enet_concat', 'l2_concat', 'xgboost'):
            rs = concat_search(name, X, y, tr, widths, ncls, inner, device); rec(name, 'full', 'full', rs.predict_proba(X[te]))
            for cond, drop in CONDS.items():
                if cond == 'full': continue
                rec(name, 'mask', cond, rs.predict_proba(masked(drop)[te]))
                if name == 'xgboost' and no_xgb_refit: continue
                keep = [o for o in OM if o not in drop]; cols, w2 = sub_cols(widths, keep); rs2 = concat_search(name, X[:, cols], y, tr, w2, ncls, inner, device); rec(name, 'refit', cond, rs2.predict_proba(X[np.ix_(te, cols)]))
        got = {r['row']: r['f1_macro'] for r in rows if r['fold'] == fi and r['mode'] == 'full'}
        if fi == 0:
            chk = stored_check(task, 0, got); (d / 'l2a_check.json').write_text(json.dumps(chk, indent=1))
            bad = [k for k, v in chk.items() if not v[2] and k != 'enet_concat']   # saga has no seed (v220 A8): an ENET miss above 0.01 is recorded (WARN_enet) and reported, the exact rows stop the run
            if 'enet_concat' in chk and not chk['enet_concat'][2]: (d / 'WARN_enet').write_text(json.dumps(chk['enet_concat']))
            if bad: (d / 'FAIL_L2a').write_text(json.dumps(chk)); print('L2a FAILED', task, chk, flush=True); sys.exit(3)
        pd.DataFrame(rows).to_csv(fp, index=False); print(f'  {task} fold {fi} {time.time() - t0:.0f}s', flush=True)
    (d / 'COMPLETE').write_text('complete\n')


# ---------------------------------------------------------------- 2b
def load_allpat(task):
    """Complete-case set plus the added patients (a_<task>.npz: ids, y, blocks with NaN, mask). Added rows are appended after the complete-case rows, so the stored fold indices stay valid."""
    blocks, ystr, ids = BD.load(task); z = np.load(BD.B / f'sets/a_{task}.npz', allow_pickle=True); n_cc = len(ystr)
    assert not (set(z['ids'].astype(str)) & set(np.asarray(ids).astype(str))), 'added id inside the complete-case set'
    B2 = {o: np.vstack([blocks[o], z[f'{o}_X']]).astype(np.float32) for o in OM}; y2 = np.r_[ystr.astype(str), z['y'].astype(str)]
    return B2, y2, np.r_[np.asarray(ids).astype(str), z['ids'].astype(str)], n_cc, z['mask']


def run_allpat(task, folds, device='cpu'):
    import candidates_v204 as K
    B2, y2s, ids2, n_cc, mask = load_allpat(task); le = LabelEncoder().fit(y2s); y = le.transform(y2s); ncls = len(le.classes_)
    fl = BD.folds(task, y2s[:n_cc]); added = np.arange(n_cc, len(y)); obs = np.ones((len(y), 3), bool); obs[n_cc:] = mask.astype(bool); d = OUT / 'allpat' / task; d.mkdir(parents=True, exist_ok=True); fp = d / 'folds.csv'
    rows = pd.read_csv(fp).to_dict('records') if fp.exists() else []
    for fi in range(folds):
        if any(r['fold'] == fi for r in rows): continue
        tr_cc, te = fl[fi]; assert te.max() < n_cc and not (set(added) & set(te))      # L2c: no added patient in a test fold, test fold equals the stored one
        tr_all = np.r_[tr_cc, added]; t0 = time.time(); inner_seed = SEED + fi; yt = y[te]
        for arm, tr in (('cc', tr_cc), ('all', tr_all)):
            pf = BD.prefilter(B2, tr); widths = {o: pf[o].shape[1] for o in OM}; X = np.hstack([pf[o] for o in OM]); inner = StratifiedKFold(3, shuffle=True, random_state=inner_seed)
            rows_by = {o: (tr[obs[tr, i]] if arm == 'all' else tr) for i, o in enumerate(OM)}    # a head trains on the patients that have that omic
            ps = {}
            for o in OM:
                inner_o = StratifiedKFold(3, shuffle=True, random_state=inner_seed); h = head_search(pf[o], y, rows_by[o], widths[o], inner_o); ps[o] = h.predict_proba(pf[o][te])
            res = {'late_equal': np.mean([ps[o] for o in OM], 0), 'mrna_only_lr': ps['mrna']}
            for name in ('enet_concat', 'l2_concat', 'xgboost'): res[name] = concat_search(name, X, y, tr, widths, ncls, inner, device).predict_proba(X[te])
            for r, p in res.items(): rows.append({'task': task, 'fold': fi, 'arm': arm, 'row': r, 'f1_macro': f1(yt, p), 'acc': float((p.argmax(1) == yt).mean()), 'n_train': len(tr), 'host': HOST})
        if fi == 0:
            got = {r['row']: r['f1_macro'] for r in rows if r['fold'] == 0 and r['arm'] == 'cc'}; chk = stored_check(task, 0, got); (d / 'l2a_check.json').write_text(json.dumps(chk, indent=1))
            bad = [k for k, v in chk.items() if not v[2] and k != 'enet_concat']
            if 'enet_concat' in chk and not chk['enet_concat'][2]: (d / 'WARN_enet').write_text(json.dumps(chk['enet_concat']))
            if bad: (d / 'FAIL_L2a').write_text(json.dumps(chk)); print('check FAILED', task, chk, flush=True); sys.exit(3)
        pd.DataFrame(rows).to_csv(fp, index=False); print(f'  {task} allpat fold {fi} {time.time() - t0:.0f}s', flush=True)
    (d / 'COMPLETE').write_text('complete\n')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--task', required=True); ap.add_argument('--mode', required=True, choices=['testtime', 'allpat']); ap.add_argument('--folds', type=int, default=None)
    ap.add_argument('--no-xgb-refit', action='store_true'); ap.add_argument('--device', default='cpu'); a = ap.parse_args()
    if a.mode == 'testtime': run_testtime(a.task, a.folds or 5, a.no_xgb_refit, a.device)
    else: run_allpat(a.task, a.folds or 10, a.device)
