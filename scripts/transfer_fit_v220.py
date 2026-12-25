#!/usr/bin/env python3
"""v220 steps 5 and 8/9: reproduction check (--repro) and transfer fits (--fit). Docs: docs/PREREG_v220_transfer.md sections 3.7, 4.
NO path to the labels folder. --fit refuses unless docs/FREEZE_v220.md exists and its sha256 equals docs/FREEZE_v220.hash (the value in the ledger).
Rows are the v217 rows, code unchanged (run_simple_baselines_v193.spaces / per_omic_stack, candidates_v204.mrna_only_lr).
Usage: python3 transfer_fit_v220.py --mode repro|fit --tasks t1 t2 ... [--device cuda]"""
import sys, os, json, time, hashlib, zipfile, argparse, platform, warnings
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold
from sklearn.metrics import f1_score
from sklearn.preprocessing import LabelEncoder
warnings.filterwarnings('ignore')
sys.path.insert(0, str(Path(__file__).parent))
import tasks_v220 as TK
import bench_data_v193 as BD
import run_simple_baselines_v193 as S
import candidates_v204 as C
ROOT = BD.ROOT; SETS = BD.B / 'sets'; H = ROOT / 'data/transfer_v220/harm'; HF = H; OUT = ROOT / 'artifacts/transfer_v220'; SEED = 2026; NITER = S.NITER


def load_set(s, omics):
    z = zipfile.ZipFile(SETS / f'{s}.npz'); rd = lambda n: np.lib.format.read_array(z.open(n + '.npy'), allow_pickle=True)
    return {o: rd(f'{o}_X').astype(np.float32) for o in omics}, rd('y').astype(str)


def prefilter_keep(X, tr):
    """Same code as bench_data_v193.prefilter, but returns median and kept columns so the outside rows get the same selection."""
    med = np.nanmedian(X[tr], axis=0); med = np.where(np.isnan(med), 0, med); Xf = np.where(np.isnan(X), med, X)
    v = Xf[tr].var(0); keep = np.argsort(-v)[:BD.PREFILTER] if X.shape[1] > BD.PREFILTER else np.arange(X.shape[1])
    return med, keep


def run_rows(pf, y, tr, te, ncls, device, rows, done=lambda r: False, save=lambda r, p, inner: None, seed=SEED):
    """pf = {omic: matrix over all rows (train rows first)}; te indexes rows of those matrices. fi = 0 as in the fold-0 runs."""
    widths = {o: v.shape[1] for o, v in pf.items()}; X = np.hstack([pf[o] for o in widths]); inner = StratifiedKFold(3, shuffle=True, random_state=seed); res = {}
    need = [r for r in rows if not done(r)]
    for name in ('enet_concat', 'l2_concat', 'xgboost', 'svm_rbf'):
        if name not in need: continue
        pipe, space = S.spaces(widths, ncls, device)[name]
        rs = RandomizedSearchCV(pipe, space, n_iter=NITER, cv=inner, scoring='f1_macro', random_state=SEED, n_jobs=6 if name != 'xgboost' else 3, error_score=0)
        rs.fit(X[tr], y[tr]); res[name] = (rs.predict_proba(X[te]), rs.best_score_); save(name, *res[name]); print('   row', name, 'inner', round(rs.best_score_, 3), flush=True)
    if 'late_equal' in need or 'late_stack' in need:
        r2 = S.per_omic_stack(X, y, tr, te, widths, ncls, inner); res['late_equal'] = r2['late_equal']; res['late_stack'] = r2['late_stack']
        save('late_equal', *res['late_equal']); save('late_stack', *res['late_stack']); print('   row late_equal / late_stack', flush=True)
    if 'mrna_only_lr' in need and 'mrna' in pf:
        p = C.mrna_only_lr({'mrna': pf['mrna']}, y, tr, te, ncls, seed); res['mrna_only_lr'] = (p, float('nan')); save('mrna_only_lr', p, float('nan')); print('   row mrna_only_lr', flush=True)
    return res


def ids_and_classes(s):
    blocks, ystr = load_set(s, ['mrna']); le = LabelEncoder().fit(ystr); return le


def do_repro(task, a):
    """Fold 0 of the TCGA set: full features vs features shared with the outside cohort. Writes artifacts/transfer_v220/repro/<task>.json."""
    sp = TK.T[task]; s = sp['tcga']; out = OUT / ('repro' + a.tag); out.mkdir(parents=True, exist_ok=True); f = out / f'{task}.json'
    if f.exists(): print(task, 'repro done'); return
    omics = ['mrna', 'meth', 'mirna']; blocks, ystr = load_set(s, omics); le = LabelEncoder().fit(ystr); y = le.transform(ystr); ncls = len(le.classes_)
    tr, te = BD.folds(s, ystr)[0]; rep = {'task': task, 'tcga': s, 'device': a.device}
    stored = pd.read_csv(ROOT / f'artifacts/bench_v193/simple/{s}/folds.csv'); stored = stored[stored.fold == 0].set_index('method').f1_macro
    stored_m = pd.read_csv(ROOT / f'artifacts/bench_v204/mrna_only_lr/{s}/folds.csv'); stored_m = stored_m[stored_m.fold == 0].f1_macro.iloc[0]
    hz = np.load(H / f'{sp["cohort"]}__{s}.npz', allow_pickle=True) if (H / f'{sp["cohort"]}__{s}.npz').exists() else None
    if hz is None: sys.exit(f'{task}: harmonised file missing, rerun after harmonisation (nothing written)')
    for variant in ('full', 'shared'):
        bl = blocks if variant == 'full' else {o: blocks[o][:, hz[f'{o}_idx']] for o in omics}
        pf = BD.prefilter(bl, tr); t0 = time.time()
        res = run_rows(pf, y, tr, te, ncls, a.device, ['late_equal', 'enet_concat', 'xgboost', 'l2_concat', 'mrna_only_lr'])
        sc = {r: float(f1_score(y[te], res[r][0].argmax(1), average='macro')) for r in TK.ROWS}; rep[variant] = {'f1': sc, 'sec': time.time() - t0, 'n_features': {o: int(v.shape[1]) for o, v in bl.items()}}
        print(task, variant, {TK.ROWNAME[k]: round(v, 4) for k, v in sc.items()}, flush=True)
    st = {'late_equal': stored['late_equal'], 'enet_concat': stored['enet_concat'], 'xgboost': stored['xgboost'], 'l2_concat': stored['l2_concat'], 'mrna_only_lr': stored_m}
    rep['stored_fold0'] = {k: float(v) for k, v in st.items()}
    rep['diff_full_vs_stored'] = {k: rep['full']['f1'][k] - st[k] for k in TK.ROWS}
    rep['pass'] = all(abs(d) <= (0.01 if k == 'xgboost' else 1e-6) for k, d in rep['diff_full_vs_stored'].items())
    f.write_text(json.dumps(rep, indent=1)); print(task, 'REPRO PASS' if rep['pass'] else 'REPRO MISS', flush=True)


def guard_freeze():
    fz = ROOT / 'docs/FREEZE_v220.md'; hh = ROOT / 'docs/FREEZE_v220.hash'
    if not fz.exists() or not hh.exists(): sys.exit('refuse: docs/FREEZE_v220.md or its hash file is missing')
    if hashlib.sha256(fz.read_bytes()).hexdigest() != hh.read_text().split()[0]: sys.exit('refuse: FREEZE_v220.md hash differs from the ledger value')


def do_fit(task, a):
    sp = TK.T[task]; s = sp['tcga']; k = sp['cohort']; om = list(TK.COHORT[k]['omics']); od = OUT / task; od.mkdir(parents=True, exist_ok=True)
    rows = TK.ROWS if sp['tier'] == 'T3' else ['mrna_only_lr']
    extra = ['svm_rbf', 'late_stack', 'best_simple'] if sp['tier'] == 'T3' else []
    if sp['tier'] == 'T3' and all((od / f'{r}.npz').exists() for r in rows + extra): print(task, 'fit done'); return
    if sp['tier'] == 'T1' and (od / 'mrna_only_lr.npz').exists(): print(task, 'fit done'); return
    hz = np.load(HF / f'{k}__{s}.npz', allow_pickle=True); blocks, ystr = load_set(s, om); le = LabelEncoder().fit(ystr); y = le.transform(ystr); ncls = len(le.classes_)
    n = len(y); m = len(hz['patients']); tr = np.arange(n); te = np.arange(n, n + 2 * m); pf = {}
    for o in om:
        T = blocks[o][:, hz[f'{o}_idx']]; med, keep = prefilter_keep(T, tr)
        Tf = np.where(np.isnan(T), med, T)[:, keep]
        Omm, Oqm = [np.where(np.isnan(hz[f'{o}_{v}']), med, hz[f'{o}_{v}'])[:, keep] for v in ('mm', 'qm')]
        pf[o] = np.vstack([Tf, Omm, Oqm]).astype(np.float32)
    meta = {'task': task, 'tcga': s, 'cohort': k, 'classes': list(le.classes_), 'n_tcga': n, 'n_outside': m, 'device': a.device, 'host': platform.node(), 'seed': SEED,
            'features_after_prefilter': {o: int(v.shape[1]) for o, v in pf.items()}}
    def done(r): return (od / f'{r}.npz').exists() and ((od / 'late_equal.npz').exists() if r == 'late_stack' else True)
    def save(r, p, inner):
        np.savez(str(od / f'{r}.tmp.npz'), patients=hz['patients'], proba_mm=p[:m], proba_qm=p[m:], classes=np.array(le.classes_), inner=inner); os.replace(str(od / f'{r}.tmp.npz'), od / f'{r}.npz')
    t0 = time.time(); want = rows + extra
    res = run_rows(pf, y, tr, te, ncls, a.device, want, done=done, save=save)
    if sp['tier'] == 'T3' and not done('best_simple'):
        cand = {}
        for r in ('enet_concat', 'l2_concat', 'xgboost', 'svm_rbf', 'late_equal', 'late_stack'):
            z = np.load(od / f'{r}.npz', allow_pickle=True); cand[r] = (np.vstack([z['proba_mm'], z['proba_qm']]), float(z['inner']))
        b = max(cand, key=lambda r: cand[r][1]); save('best_simple', cand[b][0], cand[b][1]); meta['best_simple_pick'] = b
    meta['sec'] = time.time() - t0; (od / 'meta.json').write_text(json.dumps(meta, indent=1)); (od / 'COMPLETE').write_text('complete\n'); print(task, 'fit complete', round(meta['sec']), 's', flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--mode', required=True, choices=['repro', 'fit']); ap.add_argument('--tasks', nargs='+', required=True); ap.add_argument('--device', default='cpu'); ap.add_argument('--smoke', action='store_true'); ap.add_argument('--tag', default=''); a = ap.parse_args()
    if a.smoke: OUT = ROOT / 'artifacts/transfer_v220_smoke'; HF = ROOT / 'data/transfer_v220/harm_smoke'   # code test with TCGA rows standing in for outside rows (scripts/smoke_prep_v220.py)
    if a.mode == 'fit' and not a.smoke: guard_freeze()
    for t in a.tasks: (do_repro if a.mode == 'repro' else do_fit)(t, a)
