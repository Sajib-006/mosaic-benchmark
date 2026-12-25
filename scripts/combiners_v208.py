#!/usr/bin/env python3
"""v208: combiners for the 10-expert library (docs/PLAN_v208_fresh_benchmark.md, sections 3.2, 4, 5). CPU only. Uses the functions of combiners_v206.py.
Candidates (10 experts, bag test predictions): P3-X (anchor LE), P6-X (anchor = best OOF macro-F1 expert), P7-X (anchor = best OOF expert only if the 5th percentile of the paired
bootstrap of OOF macro-F1 (e*) minus (LE) is above 0, else LE). Reference rows: P0 LE, P1 equal over all experts, P2-X best subset by OOF macro-F1 (<= 1023 subsets), P4-X bagged ensemble
selection, S1 best single expert by OOF macro-F1, S3 equal average of the top 3 experts by OOF macro-F1, P6-6 = the v206 frozen method on the six old experts (anchor best OOF).
Modes: --choose (Stage 0 on the 10 old sets: apply the choice rule of plan 4.2) and --score (F: keep rules F-K1..F-K3 and statistics). --sets has no default.
Usage: python3 combiners_v208.py --sets a b c --choose | --score --candidate P7-X"""
import argparse, itertools, json, os, sys
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import f1_score
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import combiners_v206 as C6
from combiners_v206 import F1, temper, p3_weights, p4_weights
ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[1]); CACHE = f'{ROOT}/artifacts/bench_v208/cache'; OUTD = f'{ROOT}/artifacts/bench_v208'; SEED = 2026
OLD6 = ['LE', 'SVM', 'TAB', 'TW', 'MM', 'CMGL']; EXP10 = OLD6 + ['ENET', 'L2C', 'XGB', 'LST']
STORED_SIMPLE = ['late_equal', 'late_stack', 'l2_concat', 'enet_concat', 'svm_rbf', 'xgboost']; STORED_DEEP = ['mmdynamics', 'cmgl', 'tabpfnwide']


def load(d, nmax=10):
    out = []
    for fi in range(nmax):
        f = f'{CACHE}/{d}/fold{fi}.npz'
        if os.path.exists(f):
            z = np.load(f, allow_pickle=True); r = {'fold': fi, **{k: z[k] for k in z.files if k != 'info'}}
            # crash fix 2026-11-05 (FREEZE_v208 addendum item 3 rule): rows with non-finite expert probabilities get the training class frequencies
            prior = np.bincount(r['y_tr'], minlength=max(int(r['y_tr'].max()), int(r['y_te'].max())) + 1) / len(r['y_tr'])
            for k in list(r):
                if k.startswith(('oof_', 'te_bag_', 'te_full_')) and np.ndim(r[k]) == 2:
                    bad = ~np.isfinite(r[k]).all(1)
                    if bad.any():
                        a = r[k].astype(float).copy(); a[bad] = prior[:a.shape[1]]; r[k] = a
                        print(f'NOTE nonfinite {d} fold{fi} {k} rows {int(bad.sum())}/{len(bad)} set to training class frequencies', flush=True)
            out.append(r)
    return out


def anchor_p7(O, y, names, fi, B=1000):
    il = names.index('LE'); f = [F1(y, O[e]) for e in range(len(names))]; e = int(np.argmax([f[i] + (1e-9 if i == il else 0) for i in range(len(names))]))
    if e == il: return 'LE'
    rng = np.random.default_rng(SEED + fi); n = len(y); pe, pl = O[e].argmax(1), O[il].argmax(1); d = np.empty(B)
    for b in range(B): ix = rng.integers(0, n, n); d[b] = f1_score(y[ix], pe[ix], average='macro') - f1_score(y[ix], pl[ix], average='macro')
    return names[e] if np.percentile(d, 5) > 0 else 'LE'


def p3_family(O, Tt, y, names, anchor):
    T, w, a, _ = p3_weights(O, y, names, anchor=anchor); Tc = np.stack([temper(Tt[e], T[e]) for e in range(len(names))]); return np.tensordot(w, Tc, 1), a, w


def run_set(d, names, only=None):
    """Returns dict candidate -> list of fold macro-F1, plus per-fold diagnostics."""
    folds = load(d); R = {}; diag = {'anchor7': [], 'a3': [], 'a7': [], 'w7': []}; cache_f = {}
    for z in folds:
        y, yt, fi = z['y_tr'], z['y_te'], z['fold']; O = np.stack([z[f'oof_{e}'] for e in names]); Tt = np.stack([z[f'te_bag_{e}'] for e in names]); il = names.index('LE')
        put = lambda k, v: R.setdefault(k, []).append(v)
        put('P0', F1(yt, Tt[il])); put('P1', F1(yt, Tt.mean(0)))
        fo = [F1(y, O[e]) for e in range(len(names))]; put('S1', F1(yt, Tt[int(np.argmax(fo))])); put('S3', F1(yt, Tt[np.argsort(fo)[::-1][:3]].mean(0)))
        best = (-1, None)
        for r in range(1, len(names) + 1):
            for sub in itertools.combinations(range(len(names)), r):
                f = F1(y, O[list(sub)].mean(0))
                if f > best[0] + 1e-9: best = (f, sub)
        put('P2-X', F1(yt, Tt[list(best[1])].mean(0)))
        p3, a3, _ = p3_family(O, Tt, y, names, 'LE'); put('P3-X', F1(yt, p3)); diag['a3'].append(a3)
        anc6 = names[int(np.argmax([fo[i] + (1e-9 if names[i] == 'LE' else 0) for i in range(len(names))]))]; p6, _, _ = p3_family(O, Tt, y, names, anc6); put('P6-X', F1(yt, p6))
        anc7 = anchor_p7(O, y, names, fi); p7, a7, w7 = p3_family(O, Tt, y, names, anc7); put('P7-X', F1(yt, p7)); diag['anchor7'].append(anc7); diag['a7'].append(a7); diag['w7'].append(w7)
        T, w, a, _ = p3_weights(O, y, names, anchor='LE'); Oc = np.stack([temper(O[e], T[e]) for e in range(len(names))]); Tc = np.stack([temper(Tt[e], T[e]) for e in range(len(names))]); put('P4-X', F1(yt, np.tensordot(p4_weights(Oc, y, names), Tc, 1)))
        if all(e in names for e in OLD6):  # P6-6: the v206 frozen method on the six old experts
            ix = [names.index(e) for e in OLD6]; O6, T6 = O[ix], Tt[ix]; f6 = [F1(y, O6[i]) for i in range(6)]; a6 = OLD6[int(np.argmax([f6[i] + (1e-9 if OLD6[i] == 'LE' else 0) for i in range(6)]))]
            p66, _, _ = p3_family(O6, T6, y, OLD6, a6); put('P6-6', F1(yt, p66))
        for i, e in enumerate(names): put(f'{e}_bag', F1(yt, Tt[i])); put(f'{e}_full', F1(yt, z[f'te_full_{e}']))
    return folds, R, diag


def stored_refs(d, idx):
    out = {}
    for m in STORED_SIMPLE:
        g = pd.read_csv(f'{ROOT}/artifacts/bench_v193/simple/{d}/folds.csv'); g = g[g.method == m].set_index('fold').f1_macro; out[m] = float(np.mean([g.loc[i] for i in idx]))
    for m in STORED_DEEP:
        f = f'{ROOT}/artifacts/bench_v193/deep/{m}/{d}/folds.csv'
        if os.path.exists(f): g = pd.read_csv(f).set_index('fold').f1_macro; out[m] = float(np.mean([g.loc[i] for i in idx]))
    return out


def nb_t(diff, ratio=0.25):
    """Corrected resampled t-test (Nadeau and Bengio); returns one-sided p for 'method worse than LE' and for 'method better than LE'."""
    n = len(diff); v = np.var(diff, ddof=1)
    if v < 1e-12: return 0.5, 0.5
    t = np.mean(diff) / np.sqrt((1 / n + ratio) * v); return stats.t.cdf(t, n - 1), stats.t.sf(t, n - 1)


def holm(p, alpha=0.05):
    p = np.asarray(p); o = np.argsort(p); m = len(p); rej = np.zeros(m, bool)
    for k, i in enumerate(o):
        if p[i] <= alpha / (m - k): rej[i] = True
        else: break
    return rej


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--sets', nargs='+', required=True); ap.add_argument('--choose', action='store_true'); ap.add_argument('--score', action='store_true'); ap.add_argument('--candidate', default='P7-X'); ap.add_argument('--experts', nargs='*', default=EXP10); a = ap.parse_args()
    names = a.experts; summary = {}
    for d in a.sets:
        folds, R, diag = run_set(d, names); idx = [z['fold'] for z in folds]
        if not idx: continue
        refs = stored_refs(d, idx); le = np.array(R['P0']); singles = dict(refs); singles.update({k: float(np.mean(v)) for k, v in R.items() if k.endswith('_bag') or k.endswith('_full')}); bs = max(singles, key=singles.get)
        row = {'n_folds': len(idx), 'best_single': bs, 'best_single_f1': singles[bs], 'LE': float(le.mean())}
        for k, v in R.items():
            if k.endswith('_bag') or k.endswith('_full'): continue
            diff = np.array(v) - le; pw, pb = nb_t(diff); row[k] = {'f1': float(np.mean(v)), 'gain': float(diff.mean()), 'regret': singles[bs] - float(np.mean(v)), 'p_worse': pw, 'p_better': pb}
        row['diag'] = {'anchor7_counts': pd.Series(diag['anchor7']).value_counts().to_dict(), 'a3': diag['a3'], 'a7': diag['a7'], 'w7_mean': dict(zip(names, np.round(np.mean(diag['w7'], 0), 2).tolist()))}; summary[d] = row
        print(f'{d}: n={len(idx)} LE {row["LE"]:.3f} best single {bs} {singles[bs]:.3f} | ' + ' '.join(f'{k} {row[k]["gain"]:+.3f}/{row[k]["regret"]:.3f}' for k in ['P1', 'S1', 'S3', 'P2-X', 'P3-X', 'P6-X', 'P7-X', 'P4-X', 'P6-6'] if k in row), flush=True)
    cands = ['P3-X', 'P7-X', 'P6-X']
    if a.choose:
        print('\nStage 0 choice (plan 4.2): candidate: min gain over sets, max regret')
        stat = {c: (min(summary[d][c]['gain'] for d in summary), max(summary[d][c]['regret'] for d in summary)) for c in cands}
        for c, (g, r) in stat.items(): print(f'  {c}: min gain {g:+.4f}, max regret {r:.4f}')
        elig = [c for c in cands if stat[c][0] >= -0.005]
        if elig:
            mr = min(stat[c][1] for c in elig); close = [c for c in elig if stat[c][1] <= mr + 0.005]; pick = sorted(close, key=lambda c: cands.index(c))[0]
        else: pick = max(cands, key=lambda c: stat[c][0])
        print(f'CHOICE -> {pick} (eligible: {elig})'); json.dump({'choice': pick, 'stat': stat}, open(f'{OUTD}/stage0_choice.json', 'w'), default=float)
    if a.score:
        c = a.candidate; gains = np.array([summary[d][c]['gain'] for d in summary]); reg = np.array([summary[d][c]['regret'] for d in summary]); pw = [summary[d][c]['p_worse'] for d in summary]
        k1 = (gains >= -0.005).sum() >= len(gains) - 1 and (gains >= -0.015).all() and not holm(pw).any()
        k2 = (reg <= 0.020).sum() >= len(gains) - 1 and (reg <= 0.030).all() and np.median(reg) <= 0.010
        w = stats.wilcoxon(gains, alternative='greater') if (gains != 0).any() else None; k3 = gains.mean() >= 0.010 and w is not None and w.pvalue < 0.05
        cancers = {}
        for d in summary: cancers.setdefault(d.split('_')[1], []).append(summary[d][c]['gain'])
        cg = np.array([np.mean(v) for v in cancers.values()]); w6 = stats.wilcoxon(cg, alternative='greater') if (cg != 0).any() else None
        print(f'\nF keep rules for {c} on {len(gains)} sets: K1 safety {k1} (gains {np.round(gains, 3).tolist()}), K2 regret {k2} (regret {np.round(reg, 3).tolist()}, median {np.median(reg):.3f}), '
              f'K3 gain {k3} (mean {gains.mean():+.4f}, Wilcoxon p {w.pvalue if w is not None else float("nan"):.4f}); cancer-level Wilcoxon p {w6.pvalue if w6 is not None else float("nan"):.4f}')
        json.dump({'candidate': c, 'K1': bool(k1), 'K2': bool(k2), 'K3': bool(k3), 'summary': summary}, open(f'{OUTD}/F_result.json', 'w'), default=float, indent=1)


if __name__ == '__main__':
    main()
