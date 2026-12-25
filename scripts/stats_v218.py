#!/usr/bin/env python3
"""v218: noise test (A2) and secondary metrics (A3) from stored predictions. See docs/PREREG_stats_v218.md. No model is fit."""
import os, sys, glob, json
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import f1_score, balanced_accuracy_score, roc_auc_score, average_precision_score
IN = sys.argv[1]; OUT = sys.argv[2]; os.makedirs(OUT, exist_ok=True)
NPERM = 10000; SEED = 2026
SIMPLE = {'late_equal': 'LE', 'late_stack': 'late_stack', 'l2_concat': 'l2_concat', 'enet_concat': 'enet_concat', 'svm_rbf': 'svm_rbf', 'xgboost': 'xgboost'}
DEEP = ['mmdynamics', 'cmgl', 'tabpfnwide', 'mogonet']
EXP10 = ['LE', 'SVM', 'TAB', 'TW', 'MM', 'CMGL', 'ENET', 'L2C', 'XGB', 'LST']
DESIGN = ['brca', 'brca_tcga', 'coadread', 'hnsc', 'kipan', 'lgg', 'prad', 'rosmap', 'stad', 'ucec', 'd_blca_e2f3', 'd_hnsc_egfr', 'd_lgg_codel', 'd_lihc_8p', 'd_paad_cdkn2a', 'd_prad_rb1']
F = sorted(os.path.basename(p) for p in glob.glob(f'{IN}/bench_v193/simple/f_*'))
M = sorted(os.path.basename(p) for p in glob.glob(f'{IN}/bench_v193/simple/m_*'))
GROUP = {**{t: 'design' for t in DESIGN}, **{t: 'heldout' for t in F}, **{t: 'panel' for t in M}}


def mf1(y, p, K):
    return f1_score(y, p, average='macro')


def metrics(y, P):
    """y int labels, P (n,K) probs. Returns dict. Non-finite probs give NaN."""
    K = P.shape[1]
    if not np.isfinite(P).all(): return dict(bal_acc=np.nan, auroc=np.nan, auprc=np.nan, logloss=np.nan, ece=np.nan, nonfinite=1)
    pred = P.argmax(1); out = dict(nonfinite=0, bal_acc=balanced_accuracy_score(y, pred))
    cls = [k for k in range(K) if (y == k).any()]
    if len(cls) == 2 and K == 2: pass
    au, ap = [], []
    for k in cls:
        yb = (y == k).astype(int)
        if yb.sum() in (0, len(yb)): continue
        au.append(roc_auc_score(yb, P[:, k])); ap.append(average_precision_score(yb, P[:, k]))
    out['auroc'] = float(np.mean(au)) if au else np.nan; out['auprc'] = float(np.mean(ap)) if ap else np.nan
    Pn = P / np.clip(P.sum(1, keepdims=True), 1e-15, None); out['logloss'] = float(-np.mean(np.log(np.clip(Pn[np.arange(len(y)), y], 1e-15, 1))))
    conf = P.max(1); corr = (pred == y).astype(float); bins = np.linspace(0, 1, 16); ece = 0.0
    for a, b in zip(bins[:-1], bins[1:]):
        m = (conf > a) & (conf <= b) if a > 0 else (conf >= a) & (conf <= b)
        if m.any(): ece += m.mean() * abs(corr[m].mean() - conf[m].mean())
    out['ece'] = float(ece); return out


def load_task(t):
    """Returns S (dict row -> f1 per fold), PR (dict row -> list of (y, P) per fold), classes, folds."""
    sd = f'{IN}/bench_v193/simple/{t}'; fo = pd.read_csv(f'{sd}/folds.csv'); folds = sorted(fo[fo.method == 'late_equal'].fold.unique())
    le = {f: pd.read_csv(f'{sd}/pred_fold{f}.csv') for f in folds}
    # pred files hold all methods in one csv? check method column
    S, PR = {}, {}; cls = None
    def pcols(d): return [c for c in d.columns if c.startswith('p_')]
    for m, name in SIMPLE.items():
        g = fo[fo.method == m].drop_duplicates('fold').set_index('fold')
        if not set(folds) <= set(g.index): continue
        S[name] = np.array([g.loc[f, 'f1_macro'] for f in folds]); lst = []
        for f in folds:
            d = pd.read_csv(f'{sd}/pred_fold{f}.csv'); d = d[d.method == m]; pc = pcols(d); cls = [c[2:] for c in pc]
            lst.append((d.truth.astype(str).map({c: i for i, c in enumerate(cls)}).values, d[pc].values, d.idx.values))
        PR[name] = lst
    ref = {f: (PR['LE'][i][0], PR['LE'][i][2]) for i, f in enumerate(folds)}
    for m in DEEP:
        dd = f'{IN}/bench_v193/deep/{m}/{t}'
        if not os.path.exists(f'{dd}/folds.csv'): continue
        g = pd.read_csv(f'{dd}/folds.csv').drop_duplicates('fold').set_index('fold')
        if not set(folds) <= set(g.index) or not all(os.path.exists(f'{dd}/pred_fold{f}.csv') for f in folds): continue
        S[m] = np.array([g.loc[f, 'f1_macro'] for f in folds]); lst = []
        for f in folds:
            d = pd.read_csv(f'{dd}/pred_fold{f}.csv'); pc = pcols(d); lst.append((d.truth.astype(str).map({c: i for i, c in enumerate(cls)}).values, d[pc].values, d.idx.values))
        PR[m] = lst
    md = f'{IN}/bench_v204/mrna_only_lr/{t}'
    if os.path.exists(f'{md}/folds.csv'):
        g = pd.read_csv(f'{md}/folds.csv').drop_duplicates('fold').set_index('fold')
        if set(folds) <= set(g.index) and all(os.path.exists(f'{md}/prob_fold{f}.npy') for f in folds):
            S['mrna_only_lr'] = np.array([g.loc[f, 'f1_macro'] for f in folds]); PR['mrna_only_lr'] = [(ref[f][0], np.load(f'{md}/prob_fold{f}.npy'), ref[f][1]) for f in folds]
    if t.startswith('f_') and os.path.exists(f'{IN}/bench_v208/cache/{t}'):
        zs = [np.load(f'{IN}/bench_v208/cache/{t}/fold{f}.npz', allow_pickle=True) for f in folds]
        for e in EXP10:
            for v in ['bag', 'full']:
                lst = [(z['y_te'], z[f'te_{v}_{e}'].astype(float), None) for z in zs]
                S[f'{e}_{v}'] = np.array([mf1(y, P.argmax(1), P.shape[1]) for y, P, _ in lst]); PR[f'{e}_{v}'] = lst
    return S, PR, cls, folds


def nb(d, ratio=0.25):
    n = len(d); v = d.var(ddof=1)
    if n < 2 or v <= 0: return (np.nan, np.nan, np.nan, np.nan) if v > 0 or n < 2 else (0.0, 1.0, d.mean(), d.mean())
    se = np.sqrt((1 / n + ratio) * v); t = d.mean() / se; p = 2 * stats.t.sf(abs(t), n - 1); h = stats.t.ppf(0.975, n - 1) * se
    return t, p, d.mean() - h, d.mean() + h


def holm(p):
    p = np.array(p, float); o = np.argsort(p); m = len(p); adj = np.empty(m); run = 0
    for r, i in enumerate(o): run = max(run, (m - r) * p[i]); adj[i] = min(1, run)
    return adj


def best_idx(mean, names):
    i = int(np.argmax(mean)); le = names.index('LE')
    return le if mean[le] >= mean[i] - 1e-12 else i


def crossrepeat(Sm, names, nf):
    le = names.index('LE'); rep = np.arange(nf) // 5
    if nf >= 25: splits = [(np.isin(rep, [0, 1]), ~np.isin(rep, [0, 1]))]
    else: splits = [(rep == 0, rep == 1), (rep == 1, rep == 0)]
    g, r, hit, same = [], [], [], []
    for pk, sc in splits:
        b = best_idx(Sm[:, pk].mean(1), names); ms = Sm[:, sc].mean(1)
        g.append(ms[b] - ms[le]); r.append(ms.max() - ms[b]); same.append(ms.max() - ms[le]); hit.append(names[b])
    return float(np.mean(g)), float(np.mean(r)), float(np.mean(same)), '|'.join(hit)


def main():
    rng = np.random.default_rng(SEED); A2, XR, A3R, LOG = [], [], [], []; nulls = {}
    for t in sorted(GROUP):
        if not os.path.exists(f'{IN}/bench_v193/simple/{t}/folds.csv'): print('missing', t); continue
        try: S, PR, cls, folds = load_task(t)
        except Exception as ex: print('FAIL', t, ex); LOG.append((t, 'load_fail', str(ex))); continue
        names = list(S); Sm = np.stack([S[n] for n in names]); nf = Sm.shape[1]; le = names.index('LE'); mean = Sm.mean(1)
        b = best_idx(mean, names); d = Sm[b] - Sm[le]; tt, p, lo, hi = nb(d)
        # null: permute row labels within each fold
        ranks = rng.random((NPERM, Sm.shape[0], nf)).argsort(1)  # per perm per fold a permutation of rows
        perm = np.take_along_axis(np.broadcast_to(Sm, (NPERM,) + Sm.shape), ranks, 1)  # perm[k, r, f] = score of the row now labelled r
        pm = perm.mean(2); ng = pm.max(1) - pm[:, le]; obs = mean[b] - mean[le]; nulls[t] = ng
        A2.append(dict(task=t, group=GROUP[t], n_rows=len(names), n_folds=nf, best_row=names[b], LE=mean[le], best=mean[b], gap=obs, ci_lo=lo, ci_hi=hi, t=tt, p=p,
                       null_mean=ng.mean(), null_p95=np.quantile(ng, .95), null_p=(1 + (ng >= obs - 1e-12).sum()) / (NPERM + 1)))
        g, rg, sg, pk = crossrepeat(Sm, names, nf)
        XR.append(dict(task=t, group=GROUP[t], n_folds=nf, picked=pk, honest_gain_vs_LE=g, same_fold_regret=rg, same_fold_gap_vs_LE=sg, beats_LE=int(g > 1e-9), loses_to_LE=int(g < -1e-9)))
        # A3
        for n in names:
            rows = [metrics(y, P) for y, P, _ in PR[n]]; df = pd.DataFrame(rows)
            rec = dict(task=t, group=GROUP[t], row=n, f1_macro=mean[names.index(n)], n_nonfinite_folds=int(df.nonfinite.sum()), n_folds=nf)
            for k in ['bal_acc', 'auroc', 'auprc', 'logloss', 'ece']: rec[k] = df[k].mean() if df[k].notna().all() else np.nan
            # check stored F1 against probs
            f1c = np.mean([mf1(y, P.argmax(1), P.shape[1]) for y, P, _ in PR[n] if np.isfinite(P).all()]) if df.nonfinite.sum() < nf else np.nan
            rec['f1_from_probs'] = f1c; A3R.append(rec)
        print(t, GROUP[t], len(names), nf, names[b], round(obs, 4), flush=True)
    a2 = pd.DataFrame(A2); a2['p_holm'] = np.nan; a2['null_p_holm'] = np.nan
    for g in a2.group.unique():
        m = a2.group == g; a2.loc[m, 'p_holm'] = holm(a2.loc[m, 'p'].fillna(1)); a2.loc[m, 'null_p_holm'] = holm(a2.loc[m, 'null_p'])
    a2['real'] = ((a2.p_holm < .05) & (a2.null_p_holm < .05)).astype(int)
    a2.to_csv(f'{OUT}/a2_tests.csv', index=False); xr = pd.DataFrame(XR); xr.to_csv(f'{OUT}/a2_crossrepeat.csv', index=False)
    # group level
    GR = []
    for g in ['design', 'heldout', 'panel']:
        ts = list(a2[a2.group == g].task); ng = np.mean([nulls[t] for t in ts], 0); obs = a2[a2.group == g].gap.mean(); x = xr[xr.group == g]
        w, l = int(x.beats_LE.sum()), int(x.loses_to_LE.sum()); sp = stats.binomtest(w, w + l, .5).pvalue if w + l else 1.0
        sub = a2[a2.group == g]
        GR.append(dict(group=g, n_tasks=len(ts), obs_mean_gap=obs, null_mean_gap=ng.mean(), null_p95=np.quantile(ng, .95), null_p=(1 + (ng >= obs - 1e-12).sum()) / (NPERM + 1),
                       obs_over_null_mean=obs / ng.mean(), honest_gain_mean=x.honest_gain_vs_LE.mean(), same_fold_regret_mean=x.same_fold_regret.mean(), picked_beats_LE=w, picked_loses_to_LE=l, sign_p_two_sided=sp,
                       n_task_holm_sig=int((sub.p_holm < .05).sum()), n_task_real=int(sub.real.sum()), real_tasks=';'.join(sub[sub.real == 1].task)))
    gr = pd.DataFrame(GR); gr['within_noise'] = ((gr.null_p >= .05) & ~((gr.honest_gain_mean > 0) & (gr.sign_p_two_sided < .05))).astype(int); gr.to_csv(f'{OUT}/a2_group.csv', index=False)
    np.savez_compressed(f'{OUT}/a2_null_gaps.npz', **{t: v.astype(np.float32) for t, v in nulls.items()})
    # A3
    a3 = pd.DataFrame(A3R); a3.to_csv(f'{OUT}/a3_row_metrics.csv', index=False)
    mets = ['bal_acc', 'auroc', 'auprc', 'logloss', 'ece']; sign = {'bal_acc': 1, 'auroc': 1, 'auprc': 1, 'logloss': -1, 'ece': -1}; TAU = []
    for t, d in a3.groupby('task'):
        rec = dict(task=t, group=GROUP[t]); top_f1 = d.loc[d.f1_macro.idxmax(), 'row']; rec['top_f1'] = top_f1
        for m in mets:
            dd = d.dropna(subset=[m])
            if len(dd) < 3: rec[f'tau_{m}'] = np.nan; rec[f'top_{m}'] = ''; continue
            rec[f'tau_{m}'] = stats.kendalltau(dd.f1_macro, sign[m] * dd[m])[0]; rec[f'top_{m}'] = dd.loc[(sign[m] * dd[m]).idxmax(), 'row']
        TAU.append(rec)
    tau = pd.DataFrame(TAU); tau.to_csv(f'{OUT}/a3_tau.csv', index=False); SUM = []
    for g in ['design', 'heldout', 'panel', 'all']:
        x = tau if g == 'all' else tau[tau.group == g]
        for m in mets:
            SUM.append(dict(group=g, metric=m, n_tasks=int(x[f'tau_{m}'].notna().sum()), median_tau=x[f'tau_{m}'].median(), min_tau=x[f'tau_{m}'].min(), share_same_top=float((x[f'top_{m}'] == x.top_f1)[x[f'tau_{m}'].notna()].mean())))
    pd.DataFrame(SUM).to_csv(f'{OUT}/a3_summary.csv', index=False)
    pd.DataFrame(LOG, columns=['task', 'what', 'detail']).to_csv(f'{OUT}/load_log.csv', index=False)


main()
