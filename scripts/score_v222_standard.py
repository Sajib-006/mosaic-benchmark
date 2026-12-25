#!/usr/bin/env python3
"""v222 scoring for analyses 1, 2, 3 and 5 (docs/PREREG_v222_standard.md sections 2 to 4 and 6). Each part is scored ONCE, after its runs are COMPLETE.
    python score_v222_standard.py --part curves|missing|runtime|diablo [--dry] [--root DIR]
Writes docs/v222_scores/<part>.json and one CSV per figure panel in figures/v222/. --dry only checks that every file is present and prints counts (no score).
All rules (floors, margins, bars, readings) are the ones written in the plan; nothing is chosen here after seeing a score."""
import argparse, json, os, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import v222_common as C
ROOT = C.ROOT; ART = Path(os.environ.get('V222_ART', ROOT / 'artifacts')); SC = Path(os.environ.get('V222_SC', ROOT / 'docs/v222_scores')); FIG = Path(os.environ.get('V222_FIG', ROOT / 'figures/v222'))
FLOOR = 0.01; SIMPLE_ROWS = ['late_equal', 'late_stack', 'enet_concat', 'l2_concat', 'svm_rbf', 'xgboost', 'best_simple', 'mrna_only_lr', 'INT']


def lr(a, b): return float(np.log(max(a, FLOOR) / max(b, FLOOR)))     # a score of 0 is set to 0.01


# ------------------------------------------------------------------ analysis 1
def load_curves(root=ART / 'curves_v222'):
    rows = []
    for t in C.CURVE_TASKS:
        for f in C.SIZES:
            p = root / 'simple' / t / f'f{int(round(f * 100)):03d}' / 'folds.csv'
            if p.exists(): rows.append(pd.read_csv(p))
    return pd.concat(rows) if rows else pd.DataFrame()


def curves_table(D, num='mrna_only_lr', den='late_equal'):
    """Per (task, size): y = mean over the scored folds of log(num / den). A (task, size) cell is scored only if all 10 folds are present."""
    out = []
    for (t, f), g in D.groupby(['task', 'size']):
        pv = g.pivot_table(index='fold', columns='method', values='f1_macro')
        if len(pv) < 10 or num not in pv or den not in pv: continue
        out.append({'task': t, 'size': f, 'cancer': C.cancer(t), 'cls': C.CLASS[t], 'y': float(np.mean([lr(a, b) for a, b in zip(pv[num], pv[den])])), 'f1_num': float(pv[num].mean()), 'f1_den': float(pv[den].mean())})
    return pd.DataFrame(out)


def c1_c2(T):
    res = {}
    for f in C.SIZES:
        s = T[np.isclose(T['size'], f)]; res[f] = ({'n_tasks': len(s), 'n_cancers': s.cancer.nunique(), **C.tost(s.y.values, s.cancer.values)} if s.cancer.nunique() >= 2 else {'n_tasks': len(s)})
    slopes, cl = [], []
    for t, g in T.groupby('task'):
        if len(g) >= 3: slopes.append(np.polyfit(np.log2(g['size'].values), g.y.values, 1)[0]); cl.append(C.cancer(t))
    sl = C.slope_test(np.array(slopes), np.array(cl)) if len(slopes) >= 3 else {}
    return res, sl, slopes


def outcome(c1, sl):
    """Section 2.5, checked in table order."""
    ok = lambda f: c1[f].get('p', 1) < 0.05
    rat = lambda f: c1[f].get('ratio', float('nan'))
    all_pass = all(ok(f) for f in C.SIZES)
    if all_pass: return 'TIE AT EVERY SIZE'
    neg = sl.get('p', 1) < 0.05 and sl.get('mean_slope', 0) < 0; pos = sl.get('p', 1) < 0.05 and sl.get('mean_slope', 0) > 0
    if (not ok(1.0)) and neg: return 'INTEGRATION HELPS ONLY AT LARGE N'
    if any((not ok(f)) and rat(f) < 0.95 for f in (0.10, 0.25)) and ok(1.0) and pos: return 'INTEGRATION HELPS ONLY AT SMALL N'
    if any(rat(f) > 1 / 0.95 for f in (0.10, 0.25)) and neg: return 'MRNA BETTER AT SMALL N'
    return 'NOT SETTLED'


def score_curves(dry=False):
    D = load_curves(); n_cells = D.groupby(['task', 'size', 'fold']).ngroups if len(D) else 0
    if dry: print('curves: tasks present', D.task.nunique() if len(D) else 0, 'cells', n_cells); return
    # L1c: at 100 percent, LE, L2C, SVM and MRNA equal the stored fold 0 macro-F1 within 1e-6; ENET within 0.01 (reported); XGB (cpu here, cuda stored) reported only
    l1c = []
    for t in ([] if os.environ.get('V222_SKIP_L1C') else C.CURVE_TASKS):     # the fake-data test sets V222_SKIP_L1C; real scoring never does
        a = D[(D.task == t) & np.isclose(D['size'], 1.0) & (D.fold == 0)].set_index('method').f1_macro; s_ = pd.read_csv(ART / f'bench_v193/simple/{t}/folds.csv'); s_ = s_[s_.fold == 0].set_index('method').f1_macro
        m_ = pd.read_csv(ART / f'bench_v204/mrna_only_lr/{t}/folds.csv'); m_ = m_[m_.fold == 0].f1_macro.iloc[0]
        for r, tol, st in (('late_equal', 1e-6, s_.get('late_equal')), ('l2_concat', 1e-6, s_.get('l2_concat')), ('svm_rbf', 1e-6, s_.get('svm_rbf')), ('mrna_only_lr', 1e-6, m_), ('enet_concat', 0.01, s_.get('enet_concat')), ('xgboost', None, s_.get('xgboost'))):
            if r in a.index and st == st and st is not None: l1c.append({'task': t, 'row': r, 'new': float(a[r]), 'stored': float(st), 'diff': float(abs(a[r] - st)), 'tol': tol, 'ok': (True if tol is None else bool(abs(a[r] - st) <= tol))})
    L1C = pd.DataFrame(l1c); FIG.mkdir(parents=True, exist_ok=True); SC.mkdir(parents=True, exist_ok=True); L1C.to_csv(SC / 'curves_L1c.csv', index=False)
    bad = L1C[(~L1C.ok) & (L1C.row != 'enet_concat')] if len(L1C) else L1C
    if len(bad): print('K1: L1c failed for', bad.to_dict('records')); sys.exit(5)
    elig = {t: json.loads((ART / 'curves_v222/simple' / t / 'eligibility.json').read_text()) for t in C.CURVE_TASKS}
    n10 = sum(1 for t in C.CURVE_TASKS if not elig[t].get('0.1', True)); K2 = n10 / len(C.CURVE_TASKS) > 0.25; out = {'k2_share_not_scored_10pct': n10 / len(C.CURVE_TASKS), 'k2_triggered': K2, 'l1c_enet_misses_above_0.01': (L1C[(L1C.row == 'enet_concat') & (~L1C.ok)].task.tolist() if len(L1C) else [])}
    T = curves_table(D); c1, sl, slopes = c1_c2(T); out['c1'] = {str(f): v for f, v in c1.items()}; out['c2'] = sl; out['outcome'] = outcome(c1, sl)
    if K2: out['note'] = 'K2: more than 25 percent of the 10 percent cells are not scored; the 10 percent size is descriptive'
    TI = curves_table(D, den='INT'); c3, sl3, _ = c1_c2(TI); out['c3_int'] = {str(f): v for f, v in c3.items()}; out['c3_slope'] = sl3
    out['c5_by_class'] = {}
    for cl, g in T.groupby('cls'):
        out['c5_by_class'][cl] = {str(f): {'n': int((np.isclose(g['size'], f)).sum()), 'ratio': float(np.exp(g[np.isclose(g['size'], f)].y.mean()))} for f in C.SIZES if (np.isclose(g['size'], f)).any()}
    # all rows against best_simple, per size (descriptive)
    rowtab = []
    for (t, f), g in D.groupby(['task', 'size']):
        pv = g.pivot_table(index='fold', columns='method', values='f1_macro')
        if len(pv) < 10: continue
        for m in pv.columns: rowtab.append({'task': t, 'size': f, 'method': m, 'f1': float(pv[m].mean()), 'ratio_to_best_simple': float(pv[m].mean() / max(pv['best_simple'].mean(), FLOOR))})
    R = pd.DataFrame(rowtab); FIG.mkdir(parents=True, exist_ok=True); T.to_csv(FIG / 'curves_panelA_task_log_ratio.csv', index=False); R.to_csv(FIG / 'curves_panelB_rows_vs_best_simple.csv', index=False)
    pd.DataFrame([{'size': f, **{k: v for k, v in c1[f].items()}} for f in C.SIZES]).to_csv(FIG / 'curves_panelA_tost_by_size.csv', index=False)
    # C4 deep rows
    dp = []
    for t in C.CURVE_DEEP_TASKS:
        for m in ('mmdynamics', 'tabpfnwide', 'cmgl'):
            for f in C.SIZES:
                p = ART / 'curves_v222/deep' / t / m / f'f{int(round(f * 100)):03d}' / 'folds.csv'
                if p.exists():
                    g = pd.read_csv(p); b = D[(D.task == t) & np.isclose(D['size'], f) & (D.method == 'best_simple')]
                    if len(g) >= 10 and len(b) >= 10: dp.append({'task': t, 'method': m, 'size': f, 'deep_f1': g.f1_macro.mean(), 'best_simple_f1': b.f1_macro.mean(), 'ratio': g.f1_macro.mean() / max(b.f1_macro.mean(), FLOOR)})
    DP = pd.DataFrame(dp); out['c4_deep'] = (DP.groupby(['method', 'size']).ratio.agg(['mean', 'min', 'max', 'count']).reset_index().to_dict('records') if len(DP) else [])
    if len(DP): DP.to_csv(FIG / 'curves_panelC_deep_vs_best_simple.csv', index=False)
    out['n_scored_cells'] = int(len(T)); SC.mkdir(parents=True, exist_ok=True); (SC / 'curves.json').write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float)[:3000])


# ------------------------------------------------------------------ analysis 2
def load_missing(kind):
    rows = []
    for t in (C.TASKS63 if kind == 'testtime' else [p.name for p in (ART / 'missing_v222/allpat').glob('*') if p.is_dir()] if (ART / 'missing_v222/allpat').exists() else []):
        p = ART / 'missing_v222' / kind / t / 'folds.csv'
        if p.exists() and (p.parent / 'COMPLETE').exists(): rows.append(pd.read_csv(p))
    return pd.concat(rows) if rows else pd.DataFrame()


def score_missing(dry=False, skip_p2_stop=False):
    D = load_missing('testtime'); done = D.task.nunique() if len(D) else 0
    if dry: print('missing 2a tasks complete', done, 'of 63'); A = load_missing('allpat'); print('2b tasks complete', A.task.nunique() if len(A) else 0); return
    out = {'tasks_2a': int(done)}; full = D[(D['mode'] == 'full')].groupby(['task', 'row']).f1_macro.mean().rename('full').reset_index()
    cond = D[D['mode'] != 'full'].groupby(['task', 'row', 'mode', 'cond']).f1_macro.agg(lambda x: x.mean() if x.notna().all() else np.nan).rename('f1').reset_index()
    # the LE reference for LE rows is LE full; MRNA full is its own
    S = cond.merge(full, on=['task', 'row']); S['share_kept'] = S.f1 / S.full.clip(lower=FLOOR); S['cls'] = S.task.map(C.CLASS); S['circular'] = S.task.isin(C.CIRCULAR)
    # P2 first (K2: if it fails, stop and check the masking code before reading any other 2a number)
    s = S[(S.row == 'late_equal') & (S['mode'] == 'drop') & (S.cond == 'drop_meth')]; e = s[s.cls == 'epigenetic'].share_kept.values; o = s[s.cls.isin(['driver', 'expression'])].share_kept.values
    mw = stats.mannwhitneyu(e, o, alternative='less'); out['P2'] = {'n_epigenetic': len(e), 'n_other': len(o), 'mean_share_epigenetic': float(e.mean()), 'mean_share_driver_expression': float(o.mean()), 'p_one_sided': float(mw.pvalue), 'pass': bool(mw.pvalue < 0.05)}
    SC.mkdir(parents=True, exist_ok=True); (SC / 'missing_P2.json').write_text(json.dumps(out['P2'], indent=1))
    if not out['P2']['pass'] and not skip_p2_stop: print('K2: P2 FAILED, stop and check the masking code; no other 2a number is read', out['P2']); sys.exit(4)
    FIG.mkdir(parents=True, exist_ok=True); S.to_csv(FIG / 'missing_panelA_share_kept_per_task.csv', index=False)
    M = S.groupby(['row', 'mode', 'cond']).share_kept.agg(['mean', 'count']).reset_index(); M.to_csv(FIG / 'missing_panelA_share_kept_mean.csv', index=False); out['share_kept_mean'] = M.to_dict('records')
    MC = S.groupby(['row', 'mode', 'cond', 'cls']).share_kept.mean().reset_index(); MC.to_csv(FIG / 'missing_panelB_share_kept_by_class.csv', index=False)
    MX = S.groupby(['row', 'mode', 'cond', 'circular']).share_kept.mean().reset_index(); MX.to_csv(FIG / 'missing_panelC_share_kept_by_circular.csv', index=False)
    lo = {}
    for r, g in M.groupby('row'):
        main = g[(g['mode'] == ('drop' if r in ('late_equal', 'mrna_only_lr') else 'mask'))]; main = main[main['mean'].notna()]
        if len(main): k = main.loc[main['mean'].idxmin()]; lo[r] = {'cond': k.cond, 'mean_share_kept': float(k['mean'])}
    out['loses_most_when'] = lo
    A = load_missing('allpat'); out['tasks_2b'] = int(A.task.nunique()) if len(A) else 0
    if len(A):
        pv = A.groupby(['task', 'arm', 'row']).f1_macro.mean().unstack('arm'); pv['ratio'] = pv['all'] / pv['cc'].clip(lower=FLOOR); R = pv.reset_index(); R.to_csv(FIG / 'allpat_panelA_ratio_per_task.csv', index=False)
        rng = np.random.default_rng(2026); out['allpat'] = {}
        for r, g in A.groupby('row'):
            tasks = sorted(g.task.unique()); folds = sorted(g.fold.unique()); fa = g[g.arm == 'all'].pivot_table(index='task', columns='fold', values='f1_macro'); fc = g[g.arm == 'cc'].pivot_table(index='task', columns='fold', values='f1_macro')
            point = float(np.mean(fa.mean(1).values / fc.mean(1).clip(lower=FLOOR).values)); bs = []
            for _ in range(10000):
                ix = rng.choice(len(folds), len(folds)); bs.append(np.mean(fa.values[:, ix].mean(1) / np.clip(fc.values[:, ix].mean(1), FLOOR, None)))
            lo_, hi_ = np.percentile(bs, [2.5, 97.5]); out['allpat'][r] = {'mean_ratio': point, 'lo': float(lo_), 'hi': float(hi_), 'helps': bool(point >= 1.01 and lo_ > 1), 'n_tasks': len(tasks), 'tasks_ratio_gt1': int((fa.mean(1) / fc.mean(1) > 1).sum())}
        a_mr = A[(A.arm == 'all') & (A.row == 'mrna_only_lr')].groupby('task').f1_macro.mean(); c_le = A[(A.arm == 'cc') & (A.row == 'late_equal')].groupby('task').f1_macro.mean()
        out['mrna_all_vs_le_cc'] = {'mrna_all_mean_f1': float(a_mr.mean()), 'le_cc_mean_f1': float(c_le.mean())}
    (SC / 'missing.json').write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1, default=float)[:4000])


# ------------------------------------------------------------------ analysis 3
def score_runtime(dry=False):
    fs = sorted((ART / 'runtime_v222').glob('*_f*_*.json')); D = pd.DataFrame([json.loads(f.read_text()) for f in fs])
    if dry: print('runtime records', len(D)); return
    D['node'] = [f.name.split('_')[0] for f in fs]; D['check_diff'] = (D.f1_macro - D.get('stored_f1', np.nan)).abs()
    FIG.mkdir(parents=True, exist_ok=True); D.to_csv(FIG / 'runtime_panelA_records.csv', index=False)
    g = D.groupby(['task', 'row']).agg(n=('n', 'first'), sec_wall=('sec_wall', 'mean'), sec_tuning=('sec_tuning', 'mean'), rss_gb=('max_rss_gb', 'max'), gpu_torch_gb=('gpu_torch_peak_gb', 'max'), gpu_smi_gb=('gpu_smi_peak_gb', 'max'), check_diff=('check_diff', 'max')).reset_index()
    g.to_csv(FIG / 'runtime_panelB_summary.csv', index=False); out = {'records': int(len(D)), 'summary': g.to_dict('records')}; SC.mkdir(parents=True, exist_ok=True); (SC / 'runtime.json').write_text(json.dumps(out, indent=1, default=float)); print(g.to_string())


# ------------------------------------------------------------------ analysis 5
def score_diablo(dry=False):
    D = pd.concat([pd.read_csv(p) for p in (ART / 'diablo_v222/runs').glob('*/folds.csv')]) if list((ART / 'diablo_v222/runs').glob('*/folds.csv')) else pd.DataFrame()
    if dry: print('diablo tasks', D.task.nunique() if len(D) else 0); return
    out = {}; rows = []
    for t, g in D.groupby('task'):
        g = g[g.fold < 10]; sim = pd.read_csv(ART / f'bench_v193/simple/{t}/folds.csv'); sim = sim[sim.fold < 10]
        if len(g) < 10: continue
        mean = sim.groupby('method').f1_macro.mean(); allrows = dict(mean.to_dict())
        mp = ART / f'bench_v204/mrna_only_lr/{t}/folds.csv'
        if mp.exists(): m = pd.read_csv(mp); allrows['mrna_only_lr'] = m[m.fold < 10].f1_macro.mean()
        for dm in ('mmdynamics', 'mogonet', 'cmgl', 'tabpfnwide'):
            dp = ART / f'bench_v193/deep/{dm}/{t}/folds.csv'
            if dp.exists(): d = pd.read_csv(dp); allrows[dm] = d[d.fold < 10].f1_macro.mean() if (d.fold < 10).sum() == 10 else np.nan
        dia = g.f1_macro.mean(); others = {k: v for k, v in allrows.items() if k != 'best_simple' and v == v}
        rows.append({'task': t, 'diablo': dia, 'best_simple': allrows['best_simple'], 'late_equal': allrows['late_equal'], 'ratio_best_simple': dia / max(allrows['best_simple'], FLOOR), 'ratio_le': dia / max(allrows['late_equal'], FLOOR),
                     'best_other': max(others.values()), 'diablo_is_best': bool(dia > max(others.values())), 'n_other_rows': len(others), 'max_fold_sec': float(g.sec.max()), 'failed_folds': int((g.status != 'ok').sum())})
    R = pd.DataFrame(rows); FIG.mkdir(parents=True, exist_ok=True); R.to_csv(FIG / 'diablo_panelA_per_task.csv', index=False)
    out = {'n_tasks': len(R), 'mean_ratio_best_simple': float(R.ratio_best_simple.mean()), 'mean_ratio_le': float(R.ratio_le.mean()), 'best_on': int(R.diablo_is_best.sum()), 'max_fold_sec': float(R.max_fold_sec.max()), 'failed_folds': int(R.failed_folds.sum())}
    out['verdict'] = 'DIABLO ADDS NOTHING' if (out['mean_ratio_best_simple'] < 1.0 and out['best_on'] <= 2) else 'DIABLO DOES NOT MEET THE ADDS-NOTHING RULE'
    if out['max_fold_sec'] > 1800 or out['failed_folds']: out['kill_note'] = 'a fold took more than 30 minutes or failed: the plan kill rule applies (drop DIABLO, one supplement line)'
    SC.mkdir(parents=True, exist_ok=True); (SC / 'diablo.json').write_text(json.dumps(out, indent=1, default=float)); print(json.dumps(out, indent=1))


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--part', required=True, choices=['curves', 'missing', 'runtime', 'diablo']); ap.add_argument('--dry', action='store_true'); ap.add_argument('--skip-p2-stop', action='store_true'); a = ap.parse_args()
    {'curves': score_curves, 'runtime': score_runtime, 'diablo': score_diablo}.get(a.part, lambda dry: score_missing(dry, a.skip_p2_stop))(a.dry)
