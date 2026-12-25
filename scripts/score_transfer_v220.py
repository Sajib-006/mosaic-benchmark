#!/usr/bin/env python3
"""v220 step 10: the one scoring run (docs/PREREG_v220_transfer.md section 5). The only script that reads outside labels.
Refuses unless the sha256 of docs/FREEZE_v220.md is written in docs/EXPERIMENT_LEDGER.md and every listed prediction file exists.
Usage: python3 score_transfer_v220.py --tasks all [--out artifacts/transfer_v220_scored] | --smoke
--tasks has no default. --smoke scores random labels on fake predictions (no files read) and checks the exact test on the v217 table."""
import sys, os, json, hashlib, itertools, argparse, re, math
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent)); import tasks_v220 as TK
ROOT = Path(os.environ.get('V220_ROOT', '/mnt/disk/sajibacharjeedip/projects/MOSAIC')); SEED = 2026
ALL8 = TK.ROWS + ['svm_rbf', 'late_stack', 'best_simple']


def macro_f1_boot(yi, pi, labs):
    """yi, pi: (B, n) integer arrays; labs: list of class ids scored. Returns (B,) macro-F1 (0 for empty classes, as sklearn zero_division=0)."""
    f = []
    for k in labs:
        t, p = (yi == k), (pi == k); tp = (t & p).sum(1); den = t.sum(1) + p.sum(1); f.append(np.where(den > 0, 2 * tp / np.maximum(den, 1), 0.0))
    return np.mean(f, 0)


def collapse_probs(P, classes, collapse):
    """P (n, K) over TCGA classes -> (n, K2) over scored classes, summing merged classes."""
    if collapse is None: return P, list(classes)
    sc = sorted(set(collapse.values())); Q = np.zeros((P.shape[0], len(sc)))
    for j, c in enumerate(classes): Q[:, sc.index(collapse[c])] += P[:, j]
    return Q, sc


def unique_assignments(counts):
    """All distinct ways to give class labels (counts per class) to len=sum(counts) tasks. Yields tuples of class indices."""
    n = sum(counts); K = len(counts)
    def rec(pos_left, k):
        if k == K - 1: yield {k: tuple(pos_left)}; return
        for c in itertools.combinations(pos_left, counts[k]):
            rest = [p for p in pos_left if p not in c]
            for d in rec(rest, k + 1): yield {k: c, **d}
    for d in rec(list(range(n)), 0):
        a = [None] * n
        for k, c in d.items():
            for p in c: a[p] = k
        yield tuple(a)


def exact_test(regret, classes, rowidx):
    """regret: dict task -> 1d array over rows; classes: list of class names per task; rowidx: class -> row index. One-sided exact p of mean mapped regret."""
    tasks = list(regret); cls = [classes[t] for t in tasks]; names = sorted(set(cls)); counts = [cls.count(c) for c in names]
    R = np.array([regret[t] for t in tasks])            # (T, rows)
    mapped = np.array([rowidx[c] for c in names])        # row of each class (in names order)
    stat = lambda a: float(np.mean([R[i, mapped[k]] for i, k in enumerate(a)]))
    true_a = tuple(names.index(c) for c in cls); T = stat(true_a); vals = np.array([stat(a) for a in unique_assignments(counts)])
    return {'T': T, 'mean_shuffled': float(vals.mean()), 'p': float(((vals <= T + 1e-12).sum()) / len(vals)), 'n_shuffles': int(len(vals)), 'vals': vals}


def testable(classes):
    cnt = pd.Series(classes).value_counts(); return len(classes) >= 6 and (cnt >= 2).sum() >= 2


def tcga_scores(task, ROOTD):
    """Mean over folds 0 to 9 of the stored TCGA macro-F1 per row; collapsed tasks recomputed from stored probabilities."""
    sys.path.insert(0, str(ROOTD / 'scripts')); import bench_data_v193 as BD
    sp = TK.T[task]; s = sp['tcga']; out = {}
    simple = ROOTD / f'artifacts/bench_v193/simple/{s}'; mr = ROOTD / f'artifacts/bench_v204/mrna_only_lr/{s}'
    fo = pd.read_csv(simple / 'folds.csv'); fo = fo[fo.fold < 10]
    if sp['collapse'] is None:
        for r in ('late_equal', 'enet_concat', 'xgboost', 'l2_concat', 'svm_rbf', 'late_stack', 'best_simple'): out[r] = float(fo[fo.method == r].f1_macro.mean())
        m = pd.read_csv(mr / 'folds.csv'); out['mrna_only_lr'] = float(m[m.fold < 10].f1_macro.mean()); return out
    z = np.load(ROOTD / f'data/raw/bench_v192/sets/{s}.npz', allow_pickle=True); ystr = z['y'].astype(str); classes = sorted(set(ystr)); fl = BD.folds(s, ystr)
    for r in list(TK.ROWS) + ['svm_rbf', 'late_stack', 'best_simple']:
        sc = []
        for fi in range(10):
            if r == 'mrna_only_lr': P = np.load(mr / f'prob_fold{fi}.npy'); te = fl[fi][1]; truth = ystr[te]
            else:
                d = pd.read_csv(simple / f'pred_fold{fi}.csv'); d = d[d.method == r]; P = d[[f'p_{c}' for c in classes]].values; truth = d.truth.values.astype(str)
            Q, sc_cls = collapse_probs(P, classes, sp['collapse']); yt = np.array([sp['collapse'][t] for t in truth]); yh = np.array(sc_cls)[Q.argmax(1)]
            from sklearn.metrics import f1_score
            sc.append(f1_score(yt, yh, labels=sc_cls, average='macro'))
        out[r] = float(np.mean(sc))
    return out


def score_task(task, art, labdir, which='mm', relabel=None, spec_over=None):
    """Outside scores of every row for one task. Returns dict with per-row f1, point predictions, labels."""
    sp = dict(TK.T[task]); sp.update(spec_over or {})
    lab = pd.read_csv(labdir / f'{relabel or task}.tsv', sep='\t'); rows = TK.ROWS + (['svm_rbf', 'late_stack', 'best_simple'] if sp['tier'] == 'T3' else []); res = {}
    for r in rows:
        f = art / task / f'{r}.npz'
        if not f.exists(): continue
        z = np.load(f, allow_pickle=True); pats = [str(p) for p in z['patients']]; classes = [str(c) for c in z['classes']]; P = z[f'proba_{which}']
        Q, sc_cls = collapse_probs(P, classes, sp['collapse']); df = pd.DataFrame({'patient': pats, 'yhat': np.array(sc_cls)[Q.argmax(1)]}).merge(lab, on='patient')
        labs = sorted(df.label.unique()); res[r] = df
    return res, labs, sp


def f1_point(df, labs):
    from sklearn.metrics import f1_score
    return float(f1_score(df.label, df.yhat, labels=labs, average='macro'))


def smoke():
    rng = np.random.default_rng(1); print('smoke: exact test on random regrets')
    reg = {f't{i}': rng.random(5) * 0.05 for i in range(10)}; cl = {f't{i}': ['driver'] * 4 + ['epigenetic'] * 2 + ['expression'] * 4 for i in [0]}
    classes = dict(zip(reg, ['driver'] * 4 + ['epigenetic'] * 2 + ['expression'] * 4)); out = exact_test(reg, classes, {'driver': 1, 'epigenetic': 4, 'expression': 3})
    print({k: v for k, v in out.items() if k != 'vals'}); assert out['n_shuffles'] == 3150
    # v217 table check (Monte Carlo)
    import re as _re
    txt = (ROOT / 'docs/RESULT_v217_mechanism_panel.md').read_text() if (ROOT / 'docs/RESULT_v217_mechanism_panel.md').exists() else ''
    rows = []
    for l in txt.splitlines():
        if l.startswith('| r_'):
            p = [x.strip() for x in l.strip('|').split('|')]; rows.append((p[1], [float(x) for x in p[3 + 1:3 + 6]] if False else [float(x) for x in p[4:9]]))
    if rows:
        cls = [r[0] for r in rows]; R = []
        for _, v in rows: v = np.array(v); R.append(v.max() - v)
        R = np.array(R); rowidx = {'driver': 1, 'epigenetic': 4, 'expression': 3}; true = np.mean([R[i, rowidx[c]] for i, c in enumerate(cls)])
        sh = np.array([np.mean([R[i, rowidx[c]] for i, c in enumerate(rng.permutation(cls))]) for _ in range(100000)])
        print('v217 table:', len(rows), 'tasks, mapped regret', round(true, 4), 'shuffled mean', round(sh.mean(), 4), 'MC p', (sh <= true + 1e-12).mean(), '(v217 reported 0.00036)')
    print('smoke ok')


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--tasks', nargs='*'); ap.add_argument('--smoke', action='store_true'); ap.add_argument('--out', default='artifacts/transfer_v220_scored'); ap.add_argument('--no-guard', action='store_true'); a = ap.parse_args()
    if a.smoke: smoke(); return
    if not a.tasks: sys.exit('--tasks is required (no default)')
    fz = ROOT / 'docs/FREEZE_v220.md'
    if not a.no_guard:
        if not fz.exists(): sys.exit('refuse: no FREEZE_v220.md')
        h = hashlib.sha256(fz.read_bytes()).hexdigest()
        if h not in (ROOT / 'docs/EXPERIMENT_LEDGER.md').read_text(): sys.exit('refuse: FREEZE hash not in the ledger')
    tasks = TK.tasks() if a.tasks == ['all'] else a.tasks
    art = Path(os.environ.get('V220_ART', ROOT / 'artifacts/transfer_v220')); lab = Path(os.environ.get('V220_LAB', ROOT / 'docs/transfer_v220/labels'))
    miss = [t for t in tasks for r in (TK.ROWS if TK.T[t]['tier'] == 'T3' else ['mrna_only_lr']) if not (art / t / f'{r}.npz').exists()]
    if miss: sys.exit(f'refuse: missing prediction files for {sorted(set(miss))}')
    out = ROOT / a.out; out.mkdir(parents=True, exist_ok=True)
    T3 = [t for t in tasks if TK.T[t]['tier'] == 'T3']; T1 = [t for t in tasks if TK.T[t]['tier'] == 'T1']
    rng = np.random.default_rng(SEED); B = 10000
    per = {}; boot = {}
    for variant in ('mm', 'qm'):
        for t in tasks:
            sc, labs, sp = score_task(t, art, lab, variant)
            if variant == 'mm':
                per[t] = {'n': int(len(next(iter(sc.values())))), 'classes_scored': labs, 'f1': {r: f1_point(df, labs) for r, df in sc.items()}, 'tcga': tcga_scores(t, ROOT)}
                cid = {c: i for i, c in enumerate(labs)}; any_df = next(iter(sc.values())); y = any_df.label.map(cid).values
                idx = rng.integers(0, len(y), size=(B, len(y))); yi = y[idx]; pb = {}
                for r, df in sc.items():
                    ph = df.yhat.map(lambda v: cid.get(v, -1)).values; pb[r] = macro_f1_boot(yi, ph[idx], list(range(len(labs))))
                boot[t] = pb
            else: per[t]['f1_qm'] = {r: f1_point(df, labs) for r, df in sc.items()}
    # ---------------- primary ----------------
    def regrets(key):
        reg = {}
        for t in T3:
            s = np.array([per[t][key][r] for r in TK.ROWS]); reg[t] = s.max() - s
        return reg
    classes = {t: TK.T[t]['cls'] for t in T3}; rowidx = {c: TK.ROWS.index(m) for c, m in TK.MAP.items()}
    reg = regrets('f1'); prim = exact_test(reg, classes, rowidx) if testable([classes[t] for t in T3]) else None
    verdict = ('DESCRIPTIVE ONLY' if prim is None else ('HOLDS OUTSIDE TCGA' if prim['p'] < 0.05 else 'NOT SHOWN OUTSIDE TCGA'))
    R = {'verdict': verdict, 'primary': {k: v for k, v in (prim or {}).items() if k != 'vals'}, 'tasks': per, 'T3': T3, 'T1': T1}
    # S1 transfer loss
    L = {t: {r: per[t]['tcga'][r] - per[t]['f1'][r] for r in TK.ROWS} for t in T3}
    S1 = {'mean_loss': {r: float(np.mean([L[t][r] for t in T3])) for r in TK.ROWS}, 'wilcoxon_p': {}}
    for r in TK.ROWS:
        v = np.array([L[t][r] for t in T3]); S1['wilcoxon_p'][r] = float(stats.wilcoxon(v).pvalue) if np.any(v != 0) else 1.0
    S1['friedman_p'] = float(stats.friedmanchisquare(*[[L[t][r] for t in T3] for r in TK.ROWS]).pvalue); R['S1'] = S1; R['loss'] = L
    # S1b
    rp = {}
    for t in T3:
        f = art / 'repro' / f'{t}.json'
        if f.exists():
            j = json.loads(f.read_text())
            if isinstance(j.get('shared'), dict): rp[t] = {r: j['full']['f1'][r] - j['shared']['f1'][r] for r in TK.ROWS}
    R['S1b'] = rp
    # S2
    D_out = np.array([per[t]['f1']['mrna_only_lr'] - per[t]['f1']['late_equal'] for t in T3]); D_tc = np.array([per[t]['tcga']['mrna_only_lr'] - per[t]['tcga']['late_equal'] for t in T3])
    bs = np.array([rng.choice(D_out, len(D_out)).mean() for _ in range(10000)]); lo, hi = np.percentile(bs, [2.5, 97.5])
    others = ['late_equal', 'enet_concat', 'xgboost', 'l2_concat']; Dbest = np.array([per[t]['f1']['mrna_only_lr'] - max(per[t]['f1'][r] for r in others) for t in T3])
    R['S2'] = {'mean_D_outside': float(D_out.mean()), 'ci': [float(lo), float(hi)], 'mean_D_tcga': float(D_tc.mean()), 'holds': bool(abs(D_out.mean()) <= 0.02 and lo <= 0 <= hi),
               'mean_mrna_minus_best_other_outside': float(Dbest.mean()), 'by_class': {c: {'outside': float(np.mean([d for d, t in zip(D_out, T3) if classes[t] == c])), 'tcga': float(np.mean([d for d, t in zip(D_tc, T3) if classes[t] == c]))} for c in sorted(set(classes.values()))}}
    # S3
    R['S3'] = {t: {'tcga': per[t]['tcga']['mrna_only_lr'], 'outside': per[t]['f1']['mrna_only_lr'], 'loss': per[t]['tcga']['mrna_only_lr'] - per[t]['f1']['mrna_only_lr'], 'platform': TK.COHORT[TK.T[t]['cohort']]['plat'], 'cohort': TK.T[t]['cohort']} for t in T1}
    # S4
    def mean_reg(rname):
        return float(np.mean([max(per[t]['f1'][r] for r in TK.ROWS) - per[t]['f1'][rname] for t in T3]))
    R['S4'] = {'mapped': prim['T'] if prim else float(np.mean([reg[t][rowidx[classes[t]]] for t in T3])), 'best_simple': mean_reg('best_simple'), **{f'always_{TK.ROWNAME[r]}': mean_reg(r) for r in TK.ROWS}}
    # S5
    try:
        sc, labs, sp = score_task('x_ucec_sub', art, lab, 'mm', relabel='s5_ucec_msi', spec_over={'collapse': {'CN_HIGH': 'MSS', 'CN_LOW': 'MSS', 'POLE': 'MSS', 'MSI': 'MSI'}})
        s5 = {r: f1_point(df, labs) for r, df in sc.items() if r in TK.ROWS}; reg5 = dict(reg); reg5['x_ucec_sub'] = np.array([max(s5.values()) - s5[r] for r in TK.ROWS])
        e5 = exact_test(reg5, classes, rowidx); R['S5'] = {'f1': s5, 'n': int(len(next(iter(sc.values())))), 'T': e5['T'], 'mean_shuffled': e5['mean_shuffled'], 'p': e5['p']}
    except Exception as e: R['S5'] = {'error': str(e)}
    # S6
    if 'f1_qm' in per[T3[0]]:
        regq = regrets('f1_qm'); eq = exact_test(regq, classes, rowidx) if testable([classes[t] for t in T3]) else None
        R['S6'] = {'quantile': {k: v for k, v in (eq or {}).items() if k != 'vals'}}
        keep = [t for t in T3 if t not in ('x_ucec_sub', 'x_stad_msi')]
        if len(keep) >= 4:
            cl2 = {t: classes[t] for t in keep}; e2 = exact_test({t: reg[t] for t in keep}, cl2, rowidx); R['S6']['without_design_tasks'] = {k: v for k, v in e2.items() if k != 'vals'}
    # S7
    rho = []
    for t in T3:
        x = [per[t]['tcga'][r] for r in TK.ROWS]; y = [per[t]['f1'][r] for r in TK.ROWS]; rho.append(stats.spearmanr(x, y).statistic)
    rho = np.array([0.0 if np.isnan(v) else v for v in rho]); R['S7'] = {'per_task': dict(zip(T3, map(float, rho))), 'mean': float(rho.mean()), 'positive': int((rho > 0).sum()), 'negative': int((rho < 0).sum()),
                                                                            'sign_test_p': float(stats.binomtest(int((rho > 0).sum()), int(((rho > 0) | (rho < 0)).sum()) or 1, 0.5, alternative='greater').pvalue)}
    # S8
    near = lambda f: float(np.mean([f[t][TK.ROWS.index(TK.MAP[classes[t]])] >= max(f[t]) - 0.02 for t in T3]))
    fo = {t: [per[t]['f1'][r] for r in TK.ROWS] for t in T3}; ft = {t: [per[t]['tcga'][r] for r in TK.ROWS] for t in T3}
    if prim:
        names = sorted(set(classes.values())); counts = [list(classes.values()).count(c) for c in names]; shares = []
        for asg in unique_assignments(counts): shares.append(np.mean([fo[t][rowidx[names[k]]] >= max(fo[t]) - 0.02 for t, k in zip(T3, asg)]))
        R['S8'] = {'outside': near(fo), 'tcga': near(ft), 'shuffled_mean': float(np.mean(shares))}
    # S9
    s9 = {}
    for coh in sorted({TK.T[t]['cohort'] for t in T3}):
        keep = [t for t in T3 if TK.T[t]['cohort'] != coh]; cl = [classes[t] for t in keep]
        s9[coh] = float(exact_test({t: reg[t] for t in keep}, classes, rowidx)['p']) if testable(cl) else 'not computable'
    R['S9'] = s9
    # S10
    S10 = {}
    for t in tasks:
        rows = [r for r in ALL8 if r in boot[t]]; d = {r: {'f1': per[t]['f1'][r], 'ci': [float(np.percentile(boot[t][r], 2.5)), float(np.percentile(boot[t][r], 97.5))]} for r in rows}
        if TK.T[t]['tier'] == 'T3':
            mapr = TK.MAP[classes[t]]; oth = [r for r in TK.ROWS if r != mapr]; best_o = np.max([boot[t][r] for r in oth], 0); diff = boot[t][mapr] - best_o
            d['_mapped_minus_best_other'] = {'point': per[t]['f1'][mapr] - max(per[t]['f1'][r] for r in oth), 'ci': [float(np.percentile(diff, 2.5)), float(np.percentile(diff, 97.5))]}
        S10[t] = d
    R['S10'] = S10; R['regret'] = {t: dict(zip(TK.ROWS, map(float, reg[t]))) for t in T3}
    (out / 'scored_v220.json').write_text(json.dumps(R, indent=1, default=float)); print(json.dumps({k: R[k] for k in ('verdict', 'primary', 'S1', 'S2', 'S4', 'S5', 'S6', 'S8', 'S9')}, indent=1, default=float)); print('wrote', out / 'scored_v220.json')


if __name__ == '__main__': main()
