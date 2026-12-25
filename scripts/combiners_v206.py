#!/usr/bin/env python3
"""v206 E2: combiner panel on the E1 cache (docs/PLAN_v206_next.md). CPU only. Each combiner fits on 'oof_*' and y_tr only, then is applied to the test
predictions ('te_full_*' or 'te_bag_*'). The test-prediction choice is made from the OOF-vs-test gap table of the deep experts on the two BRCA sets
(rule in the plan), before any combiner test score is read: bag if any of MM, CMGL, TW has a gap above 0.012 there, else full. --test overrides.
P0 LE only | P1 equal over all experts | P2 best of all subsets by OOF macro-F1 (equal weights) | P3 LE-anchored shrunk stacking (primary) |
P4 bagged ensemble selection (secondary). P3: temperature-calibrate each expert by OOF log-loss; simplex weights minimising pooled OOF log-loss;
w = a * w_SL + (1 - a) * e_LE; a in {0, .25, .5, .75, 1} by 5-fold CV over OOF rows with the one-standard-error rule toward smaller a."""
import argparse, glob, itertools, json, os
import numpy as np, pandas as pd
from scipy.optimize import minimize
from sklearn.metrics import f1_score
from sklearn.model_selection import StratifiedKFold
ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[1]); CACHE = f'{ROOT}/artifacts/bench_v206/cache'; EXP = ['LE', 'SVM', 'TAB', 'TW', 'MM', 'CMGL']; DATASETS = ['brca_tcga', 'brca', 'rosmap', 'lgg', 'kipan']; EPS = 1e-9
F1 = lambda y, p: f1_score(y, p.argmax(1), average='macro')


def load(d, nmax=10):
    out = []
    for fi in range(nmax):
        f = f'{CACHE}/{d}/fold{fi}.npz'
        if os.path.exists(f): z = np.load(f, allow_pickle=True); out.append({'fold': fi, **{k: z[k] for k in z.files if k != 'info'}})
    return out


def nll(p, y): return -np.log(p[np.arange(len(y)), y] + EPS).mean()


def temper(p, T): q = np.exp(np.log(p + EPS) / T); return q / q.sum(1, keepdims=True)


def fit_T(p, y, grid=np.exp(np.linspace(np.log(0.3), np.log(6), 25))): return grid[int(np.argmin([nll(temper(p, T), y) for T in grid]))]


def simplex_fit(O, y, starts=4, seed=0):
    """O: experts x n x K calibrated OOF probabilities. Weights on the simplex minimising pooled log-loss."""
    rng = np.random.default_rng(seed); n = len(y); idx = np.arange(n)
    def f(z): w = np.exp(z - z.max()); w /= w.sum(); p = np.tensordot(w, O, 1); return -np.log(p[idx, y] + EPS).mean()
    best = None
    for s in range(starts):
        r = minimize(f, rng.normal(scale=0.5, size=len(O)) if s else np.zeros(len(O)), method='L-BFGS-B')
        if best is None or r.fun < best.fun: best = r
    w = np.exp(best.x - best.x.max()); return w / w.sum()


def p3_weights(O_raw, y, names, seed=0, anchor='LE'):
    """O_raw: experts x n x K raw OOF probs. Returns (T per expert, weights, chosen a). anchor: expert that the weights are shrunk toward (P3: LE; P6: best OOF macro-F1)."""
    il = names.index(anchor); eLE = np.zeros(len(names)); eLE[il] = 1; grid = [0, .25, .5, .75, 1]; cvl = {a: [] for a in grid}
    for tr, va in StratifiedKFold(5, shuffle=True, random_state=seed).split(np.zeros(len(y)), y):
        T = [fit_T(O_raw[e][tr], y[tr]) for e in range(len(names))]; Oc = np.stack([temper(O_raw[e], T[e]) for e in range(len(names))]); wsl = simplex_fit(Oc[:, tr], y[tr], starts=2, seed=seed)
        for a in grid: w = a * wsl + (1 - a) * eLE; cvl[a].append(nll(np.tensordot(w, Oc[:, va], 1), y[va]))
    m = {a: np.mean(v) for a, v in cvl.items()}; se = {a: np.std(v) / np.sqrt(len(v)) for a, v in cvl.items()}; am = min(m, key=m.get)
    a = min([g for g in grid if m[g] <= m[am] + se[am]])
    T = [fit_T(O_raw[e], y) for e in range(len(names))]; Oc = np.stack([temper(O_raw[e], T[e]) for e in range(len(names))]); wsl = simplex_fit(Oc, y, seed=seed)
    return T, a * wsl + (1 - a) * eLE, a, wsl


def p4_weights(Oc, y, names, B=100, steps=20, seed=0):
    rng = np.random.default_rng(seed); n = len(y); W = np.zeros(len(names)); il = names.index('LE')
    for b in range(B):
        ix = rng.integers(0, n, n); yb = y[ix]; cnt = np.zeros(len(names)); cnt[il] = 1; pool = Oc[il][ix].copy(); tot = 1
        for _ in range(steps - 1):
            best, bj = None, None
            for e in range(len(names)):
                v = nll((pool + Oc[e][ix]) / (tot + 1), yb)
                if best is None or v < best: best, bj = v, e
            cnt[bj] += 1; pool += Oc[bj][ix]; tot += 1
        W += cnt / cnt.sum()
    return W / B


def run_dataset(d, test_kind, names):
    folds = load(d); exf = {e: [F1(z['y_te'], z[f'te_full_{e}']) for z in folds] for e in names}; exb = {e: [F1(z['y_te'], z[f'te_bag_{e}']) for z in folds] for e in names}; res = {k: [] for k in ['P0', 'P1', 'P2', 'P3', 'P4', 'P6']}; wts = {'P3': [], 'P4': [], 'P6': []}; aa = []; ex = {e: [] for e in names}
    for z in folds:
        y = z['y_tr']; yt = z['y_te']; O = np.stack([z[f'oof_{e}'] for e in names]); Tt = np.stack([z[f'te_{test_kind}_{e}'] for e in names]); il = names.index('LE')
        for i, e in enumerate(names): ex[e].append(F1(yt, Tt[i]))
        res['P0'].append(F1(yt, Tt[il])); res['P1'].append(F1(yt, Tt.mean(0)))
        best = (-1, None)
        for r in range(1, len(names) + 1):
            for sub in itertools.combinations(range(len(names)), r):
                f = F1(y, O[list(sub)].mean(0))
                if f > best[0] + 1e-9: best = (f, sub)
        res['P2'].append(F1(yt, Tt[list(best[1])].mean(0)))
        T, w, a, wsl = p3_weights(O, y, names); Tc = np.stack([temper(Tt[e], T[e]) for e in range(len(names))]); res['P3'].append(F1(yt, np.tensordot(w, Tc, 1))); wts['P3'].append(w); aa.append(a)
        anc = names[int(np.argmax([F1(y, O[e]) + (1e-6 if names[e] == 'LE' else 0) for e in range(len(names))]))]; T6, w6, a6, _ = p3_weights(O, y, names, anchor=anc); Tc6 = np.stack([temper(Tt[e], T6[e]) for e in range(len(names))]); res['P6'].append(F1(yt, np.tensordot(w6, Tc6, 1))); wts['P6'].append(w6)
        Oc = np.stack([temper(O[e], T[e]) for e in range(len(names))]); w4 = p4_weights(Oc, y, names); res['P4'].append(F1(yt, np.tensordot(w4, Tc, 1))); wts['P4'].append(w4)
    return folds, res, wts, aa, ex, exf, exb


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--datasets', nargs='*', default=DATASETS); ap.add_argument('--test', choices=['auto', 'full', 'bag'], default='auto'); ap.add_argument('--experts', nargs='*', default=EXP); a = ap.parse_args()
    names = a.experts; gap = {}
    for d in a.datasets:
        fs = load(d)
        if not fs: continue
        for e in names: gap[(d, e)] = np.mean([F1(z['y_tr'], z[f'oof_{e}']) for z in fs]) - np.mean([F1(z['y_te'], z[f'te_full_{e}']) for z in fs])
    G = pd.Series(gap).unstack(0); print('OOF minus test macro-F1 (te_full), per expert and set:'); print(G.round(3).to_string())
    if a.test == 'auto':
        deep = [e for e in ['MM', 'CMGL', 'TW'] if e in names]; big = [abs(G.loc[e, d]) for e in deep for d in ['brca', 'brca_tcga'] if d in G.columns and e in G.index]
        kind = 'bag' if big and max(big) > 0.012 else 'full'; print(f'test prediction rule -> {kind} (max |gap| of deep experts on BRCA sets = {max(big) if big else float("nan"):.3f})')
    else: kind = a.test
    ref = {}
    for d in a.datasets:
        r = {}
        for m in ['late_equal', 'late_stack', 'l2_concat', 'enet_concat', 'svm_rbf', 'xgboost']:
            g = pd.read_csv(f'{ROOT}/artifacts/bench_v193/simple/{d}/folds.csv'); g = g[g.method == m]; r[m] = g.set_index('fold').f1_macro
        for m in ['mmdynamics', 'cmgl', 'tabpfnwide', 'mogonet']:
            f = f'{ROOT}/artifacts/bench_v193/deep/{m}/{d}/folds.csv'
            if os.path.exists(f): r[m] = pd.read_csv(f).set_index('fold').f1_macro
        ref[d] = r
    rng = np.random.default_rng(0); rows = []
    for d in a.datasets:
        folds, res, wts, aa, ex, exf, exb = run_dataset(d, kind, names)
        if not folds: continue
        idx = [z['fold'] for z in folds]; cands = {m: ref[d][m].loc[idx].mean() for m in ref[d]}; cands.update({f'{e}_full': np.mean(v) for e, v in exf.items()}); cands.update({f'{e}_bag': np.mean(v) for e, v in exb.items()}); best_single = max(cands, key=cands.get); bs = cands[best_single]; le = np.array(res['P0'])
        for k in res:
            v = np.array(res[k]); df = v - le; bsmp = [rng.choice(df, len(df)).mean() for _ in range(2000)]
            rows.append(dict(dataset=d, combiner=k, n=len(v), f1=v.mean(), vs_LE=df.mean(), lo=np.percentile(bsmp, 2.5), hi=np.percentile(bsmp, 97.5), regret=bs - v.mean(), best_single=best_single))
        print(f'{d}: chosen a per fold {aa}; P3 mean weights {dict(zip(names, np.round(np.mean(wts["P3"], 0), 2)))}; P3 weight sd {np.round(np.std(wts["P3"], 0), 2)}; expert test means {({e: round(np.mean(v), 3) for e, v in ex.items()})}')
    R = pd.DataFrame(rows); print(R.round(3).to_string(index=False)); P = R.pivot(index='combiner', columns='dataset', values='vs_LE'); P['mean'] = P.mean(1); print('\nvs LE:'); print(P.round(3).to_string())
    Q = R.pivot(index='combiner', columns='dataset', values='regret'); Q['max'] = Q.max(1); print('\nregret to best single method:'); print(Q.round(3).to_string()); R.to_csv(f'{ROOT}/artifacts/bench_v206/combiners_{kind}.csv', index=False)


if __name__ == '__main__':
    main()
