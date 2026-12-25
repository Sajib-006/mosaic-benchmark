#!/usr/bin/env python3
"""v208 (copy of v206 expert_cache with 4 new experts, per-part checkpoints, merge mode and blind printing). Original v206 text: honest expert cache (docs/PLAN_v206_next.md, section E1).
For every dev set and outer fold: 5-fold cross-fitting on the outer-training rows (split seed SEED+fi+7, never used for tuning). For each of the
5 parts, every expert's WHOLE pipeline (including its own tuning) is re-run on the 4/5 part and predicts the held-out 1/5 (out-of-fold, 'oof') and the
outer test rows ('te_bag' = mean over the 5 parts). 'te_full' = the expert refit on all outer-training rows (LE, SVM, TAB) or the stored outer
prediction (MM, CMGL); TW is recomputed here with a per-omic cap of 5000 columns (top variance on the fitting rows) because 40k features ran out of GPU memory.
Experts: LE (tuned per-omic L2 logistic, averaged), SVM (RBF on concatenated ANOVA features, tuned), TAB (per-omic TabPFN v2), TW (TabPFN-Wide, capped),
MM (MMDynamics: setting from the stored outer run, epoch chosen on a 20% validation split of the 4/5 part), CMGL (official pipeline, own validation and k search).
Output: artifacts/bench_v206/cache/<dataset>/fold<fi>.npz, one file per fold, written as soon as the fold is done. Checks: row order equals the stored deep predictions;
te_full_LE reproduces the stored late_equal macro-F1 of the fold exactly."""
import argparse, json, sys, time, warnings
import numpy as np, pandas as pd
from sklearn.metrics import f1_score
from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold, train_test_split
from sklearn.preprocessing import LabelEncoder
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'scripts'))
import bench_data_v193 as BD
import candidates_v204 as C
import run_deep_baselines_v193 as DB
from run_simple_baselines_v193 import spaces, per_omic_stack
warnings.filterwarnings('ignore'); SEED = 2026; OUT = BD.ROOT / 'artifacts/bench_v208/cache'; OLD6 = ['LE', 'SVM', 'TAB', 'TW', 'MM', 'CMGL']; NEW4 = ['ENET', 'L2C', 'XGB', 'LST']; EXPERTS = OLD6 + NEW4; CAP = 5000
SIMPLE_NAME = {'ENET': 'enet_concat', 'L2C': 'l2_concat', 'XGB': 'xgboost', 'LST': 'late_stack'}


def pad(p, ncls): return p


def le_pred(pf, y, fit, pred, ncls, seed): return np.mean(list(C.per_omic_lr(pf, y, fit, pred, ncls, seed)[0].values()), 0)


def svm_pred(pf, y, fit, pred, ncls, seed):
    X = np.hstack([pf[o] for o in pf]); widths = {o: v.shape[1] for o, v in pf.items()}; pipe, space = spaces(widths, ncls)['svm_rbf']
    rs = RandomizedSearchCV(pipe, space, n_iter=C.NITER, cv=StratifiedKFold(3, shuffle=True, random_state=seed), scoring='f1_macro', random_state=2026, n_jobs=6, error_score=0).fit(X[fit], y[fit])
    return rs.predict_proba(X[pred])


def tab_pred(pf, y, fit, pred, ncls, seed): return np.mean(list(C._tabpfn_per_omic(pf, y, fit, pred, ncls, seed).values()), 0)


def tw_pred(pf, y, fit, pred, ncls, seed):
    """TabPFN-Wide with a per-omic cap; predicts in chunks (halving the chunk on out-of-memory) because a one-shot predict on 150-200 rows ran out of GPU memory."""
    import torch
    from tabpfnwide.classifier import TabPFNWideClassifier
    cols = {o: np.argsort(-np.nanvar(X[fit], 0))[:CAP] for o, X in pf.items()}; X = np.hstack([np.nan_to_num(pf[o][:, cols[o]]) for o in pf])
    clf = TabPFNWideClassifier(model_name="wide-v2-5k", device=str(DB.DEV)); clf.fit(X[fit], y[fit]); n = 32; out = None
    while out is None:
        try: out = np.concatenate([clf.predict_proba(X[pred[i:i + n]]) for i in range(0, len(pred), n)])
        except Exception as e:
            if 'out of memory' not in str(e).lower() or n <= 2: raise
            torch.cuda.empty_cache(); n //= 2
    torch.cuda.empty_cache(); return out


def mm_pred(pf, y, fit, pred, ncls, seed, p, j):
    a1, a2 = train_test_split(fit, test_size=0.2, stratify=y[fit], random_state=seed + 100 + j)
    trv, (vav,) = DB.prep_views(pf, y, a1, [a2], p['k']); track = DB.mmdyn_run(trv, y[a1], vav, None, p, ncls)
    ep = max(track, key=lambda t: DB.macro(y[a2], t[1]))[0]; trv, (pv,) = DB.prep_views(pf, y, fit, [pred], p['k'])
    return finite_or_prior(DB.mmdyn_run(trv, y[fit], pv, None, p, ncls, stop_epoch=ep)[-1][1], y[fit], ncls), ep


def cmgl_pred(pf, y, fit, pred, ncls, fold):
    import torch
    r = DB.cmgl_fit(pf, y, fit, pred, fold, ncls); torch.cuda.empty_cache(); return r[0], int(r[1])


def finite_or_prior(p, y_fit, ncls):
    """Crash handling (FREEZE v208 allows crash fixes): rows with non-finite probabilities (a diverged deep run) get the training class frequencies."""
    bad = ~np.isfinite(p).all(1)
    if bad.any(): p = p.copy(); p[bad] = np.bincount(y_fit, minlength=ncls) / len(y_fit); print(f'  NOTE: {int(bad.sum())} non-finite probability rows replaced by the training class frequencies', flush=True)
    return p


def stored(d, m, fi, te, K):
    pr = pd.read_csv(DB.OUT / m / d / f'pred_fold{fi}.csv'); assert (pr.idx.values == te).all(), f'row order mismatch {m} {d} {fi}'
    return pr[[c for c in pr.columns if c.startswith('p_')]].to_numpy()


def simple_pred(name, pf, y, fit, pred, ncls, seed, device):
    """enet_concat / l2_concat / xgboost exactly as in run_simple_baselines_v193 (20 random settings, inner stratified 3-fold CV by macro-F1, ANOVA top-k inside the pipeline)."""
    X = np.hstack([pf[o] for o in pf]); widths = {o: v.shape[1] for o, v in pf.items()}; pipe, space = spaces(widths, ncls, device)[SIMPLE_NAME[name]]
    rs = RandomizedSearchCV(pipe, space, n_iter=C.NITER, cv=StratifiedKFold(3, shuffle=True, random_state=seed), scoring='f1_macro', random_state=2026, n_jobs=3 if name == 'XGB' else 6, error_score=0).fit(X[fit], y[fit])
    return rs.predict_proba(X[pred])


def stack_pred(pf, y, fit, pred, ncls, seed):
    """Returns (late_equal probs, late_stack probs) from ONE per_omic_stack call (the per-omic tuning is shared)."""
    X = np.hstack([pf[o] for o in pf]); widths = {o: v.shape[1] for o, v in pf.items()}; r = per_omic_stack(X, y, fit, pred, widths, ncls, StratifiedKFold(3, shuffle=True, random_state=seed))
    return r['late_equal'][0], r['late_stack'][0]


def stored_simple(d, name, fi, te):
    pr = pd.read_csv(DB.OUT.parent / 'simple' / d / f'pred_fold{fi}.csv'); pr = pr[pr.method == SIMPLE_NAME[name]]; assert (pr.idx.values == te).all(), f'row order mismatch {name} {d} {fi}'
    return pr[[c for c in pr.columns if c.startswith('p_')]].to_numpy()


def run_part(e_list, d, fi, j, pf, y, fit, pred, K, seed, mmset, device):
    """All requested experts on one cross-fit part. Returns {expert: probs on pred}, plus info."""
    out, info = {}, {}
    if 'LE' in e_list and 'LST' in e_list: out['LE'], out['LST'] = stack_pred(pf, y, fit, pred, K, seed + 10 * j)
    elif 'LST' in e_list: out['LST'] = stack_pred(pf, y, fit, pred, K, seed + 10 * j)[1]
    for e in e_list:
        if e in out: continue
        if e == 'LE': out[e] = le_pred(pf, y, fit, pred, K, seed + 10 * j)
        elif e == 'SVM': out[e] = svm_pred(pf, y, fit, pred, K, seed + 10 * j)
        elif e == 'TAB': out[e] = tab_pred(pf, y, fit, pred, K, seed + 10 * j)
        elif e == 'TW': out[e] = tw_pred(pf, y, fit, pred, K, seed)
        elif e == 'MM': out[e], ep = mm_pred(pf, y, fit, pred, K, seed, mmset, j); info.setdefault('mm_ep', []).append(ep)
        elif e == 'CMGL': out[e], kk = cmgl_pred(pf, y, fit, pred, K, 1000 * fi + j); info.setdefault('cmgl_k', []).append(kk)
        elif e in ('ENET', 'L2C', 'XGB'): out[e] = simple_pred(e, pf, y, fit, pred, K, seed + 10 * j, device)
    return out, info


def main():
    import torch
    ap = argparse.ArgumentParser(); ap.add_argument('--datasets', nargs='+', required=True); ap.add_argument('--folds', type=int, default=10); ap.add_argument('--first', type=int, default=0); ap.add_argument('--only', nargs='*', default=EXPERTS)
    ap.add_argument('--merge-from', default=''); ap.add_argument('--blind', action='store_true'); ap.add_argument('--verify-new', action='store_true'); a = ap.parse_args(); device = 'cuda' if torch.cuda.is_available() else 'cpu'
    pr_ = (lambda *x, **k: None) if a.blind else (lambda *x, **k: print(*x, **k))
    for d in a.datasets:
        blocks, ystr, _ = BD.load(d); y = LabelEncoder().fit_transform(ystr); K = int(y.max()) + 1; out = OUT / d; out.mkdir(parents=True, exist_ok=True)
        ref = pd.read_csv(BD.ROOT / f'artifacts/bench_v193/simple/{d}/folds.csv'); ref = ref[ref.method == 'late_equal'].set_index('fold').f1_macro
        mmrows = pd.read_csv(DB.OUT / 'mmdynamics' / d / 'folds.csv').set_index('fold') if any(e in a.only for e in ('MM',)) else None
        for fi, (tr, te) in enumerate(BD.folds(d, ystr)):
            if fi >= a.folds: break
            if fi < a.first: continue
            f = out / f'fold{fi}.npz'
            if f.exists(): continue
            t0 = time.time(); seed = SEED + fi; pf = BD.prefilter(blocks, tr); ntr = len(tr); part = np.zeros(ntr, int); splits = list(StratifiedKFold(5, shuffle=True, random_state=SEED + fi + 7).split(np.zeros(ntr), y[tr]))
            for j, (_, ib) in enumerate(splits): part[ib] = j
            old = None
            if a.merge_from:
                old = dict(np.load(f'{BD.ROOT}/{a.merge_from}/{d}/fold{fi}.npz', allow_pickle=True)); assert (old['cv_part'] == part).all() and (old['tr'] == tr).all() and (old['te'] == te).all(), 'cross-fit split differs from the old cache'
            only = [e for e in a.only if old is None or f'oof_{e}' not in old]; mmset = json.loads(mmrows.loc[fi, 'setting']) if (mmrows is not None and 'MM' in only) else {}
            R = {'oof': {e: np.zeros((ntr, K)) for e in only}, 'bag': {e: np.zeros((len(te), K)) for e in only}}; info = {'mm': mmset, 'mm_ep': [], 'cmgl_k': []}
            for j, (ia, ib) in enumerate(splits):
                ck = out / f'fold{fi}_part{j}.npz'
                ok = False
                if ck.exists():
                    try: np.load(ck, allow_pickle=True)['mm_ep']; ok = True
                    except Exception: ck.unlink(missing_ok=True); print(f'  corrupt checkpoint {ck.name} removed, recomputing', flush=True)
                if ok:
                    z = np.load(ck, allow_pickle=True); [R['oof'][e].__setitem__(ib, z[f'oof_{e}']) for e in only]; [R['bag'][e].__iadd__(z[f'bag_{e}']) for e in only]; info['mm_ep'] += list(z['mm_ep']); info['cmgl_k'] += list(z['cmgl_k']); continue
                fit = tr[ia]; pred = np.concatenate([tr[ib], te]); nb = len(ib); P, inf = run_part(only, d, fi, j, pf, y, fit, pred, K, seed, mmset, device)
                for e in only: R['oof'][e][ib] = P[e][:nb]; R['bag'][e] += P[e][nb:] / 5
                info['mm_ep'] += inf.get('mm_ep', []); info['cmgl_k'] += inf.get('cmgl_k', [])
                np.savez_compressed(ck, mm_ep=np.array(inf.get('mm_ep', [])), cmgl_k=np.array(inf.get('cmgl_k', [])), **{f'oof_{e}': P[e][:nb] for e in only}, **{f'bag_{e}': P[e][nb:] / 5 for e in only})
                print(f'  {d} fold {fi} part {j} done {time.time() - t0:.0f}s', flush=True)
            full = {}
            for e in only:
                if e == 'LE': full[e] = le_pred(pf, y, tr, te, K, seed)
                elif e == 'SVM': full[e] = svm_pred(pf, y, tr, te, K, seed)
                elif e == 'TAB': full[e] = tab_pred(pf, y, tr, te, K, seed)
                elif e == 'TW': full[e] = tw_pred(pf, y, tr, te, K, seed)
                elif e == 'MM': full[e] = stored(d, 'mmdynamics', fi, te, K)
                elif e == 'CMGL': full[e] = stored(d, 'cmgl', fi, te, K)
                elif e in NEW4: full[e] = stored_simple(d, e, fi, te)
            if 'LE' in only:
                f1 = f1_score(y[te], full['LE'].argmax(1), average='macro'); assert abs(f1 - ref[fi]) < 1e-6, ('te_full_LE differs from the stored late_equal (fold %d)' % fi) if a.blind else f'te_full_LE {f1} != stored late_equal {ref[fi]} (fold {fi})'
            if a.verify_new:  # recompute the stored outer rows of the new experts and report the gap (smoke test only)
                for e in [e for e in only if e in ('ENET', 'L2C')]:
                    g = f1_score(y[te], simple_pred(e, pf, y, tr, te, K, seed, device).argmax(1), average='macro') - f1_score(y[te], full[e].argmax(1), average='macro'); print(f'  verify {e}: recomputed minus stored macro-F1 = {g:+.4f}', flush=True)
            arrs = {k: old[k] for k in old if k not in ('info',)} if old is not None else dict(tr=tr, te=te, y_tr=y[tr], y_te=y[te], cv_part=part)
            info_all = json.dumps(info if old is None else {**json.loads(str(old['info'])), 'new_info': info}, default=lambda o: o.item() if hasattr(o, 'item') else int(o))
            np.savez_compressed(f, info=info_all, **arrs, **{f'oof_{e}': R['oof'][e] for e in only}, **{f'te_bag_{e}': R['bag'][e] for e in only}, **{f'te_full_{e}': full[e] for e in only})
            for j in range(5): (out / f'fold{fi}_part{j}.npz').unlink(missing_ok=True)
            print(f'{d} fold {fi} saved {time.time() - t0:.0f}s' + ('' if a.blind else ' ' + ' '.join(f'{e}: oof {f1_score(y[tr], R["oof"][e].argmax(1), average="macro"):.3f} full {f1_score(y[te], full[e].argmax(1), average="macro"):.3f} bag {f1_score(y[te], R["bag"][e].argmax(1), average="macro"):.3f}' for e in only)), flush=True)


if __name__ == '__main__':
    main()
