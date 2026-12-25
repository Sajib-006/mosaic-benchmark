#!/usr/bin/env python3
"""v222 analysis 4, the one scoring run (docs/PREREG_v222_standard.md sections 5.4 to 5.7). The only script that reads outside labels.
Refuses unless the sha256 of docs/FREEZE_v222_outside.md is written in docs/EXPERIMENT_LEDGER.md and every prediction file of the frozen task list exists.
Usage: python3 score_transfer_v222.py --tasks all [--out artifacts/transfer_v222_scored] | --smoke-tost | --smoke-run DIR     (--tasks has no default)"""
import sys, os, json, hashlib, argparse
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import f1_score
sys.path.insert(0, str(Path(__file__).parent)); import tasks_v222 as TK
ROOT = Path(os.environ.get('V222_ROOT', '/mnt/disk/sajibacharjeedip/projects/MOSAIC')); SEED = 2026
ROWS8 = TK.ROWS + ['svm_rbf', 'late_stack', 'best_simple']
DELTA = -np.log(0.95); DELTA93 = -np.log(0.93)
V220_MR = np.array([.892, .792, .699, .732, .936, .790, .458, .577, .599, .541]); V220_LE = np.array([.916, .728, .671, .756, .946, .826, .466, .507, .638, .434])
V220_COH = ['cptac3_hnsc', 'cptac3_hnsc', 'cptac3_hnsc', 'cptac3_paad', 'cptac3_stad', 'cptac3_ucec', 'cptac3_hnsc', 'cptac3_paad', 'cptac3_stad', 'cptac3_ucec']


def cr2_mean(y, coh, w=None):
    """Weighted mean and CR2 standard error for an intercept-only model, cohort clusters. Unweighted: V = sum_g S_g^2 / (1 - n_g / N) / N^2."""
    y = np.asarray(y, float); coh = np.asarray(coh); w = np.ones_like(y) if w is None else np.asarray(w, float); W = w.sum(); mu = float((w * y).sum() / W); V = 0.0
    for g in np.unique(coh):
        i = coh == g; S = float((w[i] * (y[i] - mu)).sum()); h = w[i].sum() / W; V += S * S / (1 - h) if h < 1 else S * S
    G = len(np.unique(coh)); return mu, float(np.sqrt(V) / W), max(G - 1, 1)


def tost(y, coh, delta=DELTA, w=None):
    mu, se, df = cr2_mean(y, coh, w); p_lo = float(1 - stats.t.cdf((mu + delta) / se, df)); p_hi = float(stats.t.cdf((mu - delta) / se, df)); q = float(stats.t.ppf(0.95, df))
    return {'mu': mu, 'ratio': float(np.exp(mu)), 'se': se, 'df': df, 'p_low': p_lo, 'p_high': p_hi, 'p_tost': max(p_lo, p_hi), 'ci90_ratio': [float(np.exp(mu - q * se)), float(np.exp(mu + q * se))], 'n': int(len(y)), 'cohorts': int(len(np.unique(coh)))}


def verdict(t, n, G):
    if n < 20 or G < 6: return 'DESCRIPTIVE'
    if t['p_tost'] < 0.05: return 'EQUIVALENT'
    if t['p_low'] < 0.05 and t['ci90_ratio'][1] > 1 / 0.95: return 'NOT WORSE'
    if t['ci90_ratio'][1] < 1.0: return 'WORSE'
    return 'NOT SHOWN'


def clamp(x): return np.maximum(x, 0.01)


def macro_f1_boot(yi, pi, labs):
    f = []
    for k in labs:
        t, p = (yi == k), (pi == k); tp = (t & p).sum(1); den = t.sum(1) + p.sum(1); f.append(np.where(den > 0, 2 * tp / np.maximum(den, 1), 0.0))
    return np.mean(f, 0)


def load_pred(art, task, row, which, labdf, labs):
    z = np.load(art / task / f'{row}.npz', allow_pickle=True); classes = [str(c) for c in z['classes']]; P = z[f'proba_{which}']
    df = pd.DataFrame({'patient': [str(p) for p in z['patients']], 'yhat': np.array(classes)[P.argmax(1)]}).merge(labdf, on='patient'); df = df[df.label.isin(labs)]
    return df, float(z['inner'])


def f1p(df, labs): return float(f1_score(df.label, df.yhat, labels=labs, average='macro', zero_division=0))


def tcga_scores(task_spec, ROOTD):
    s = task_spec['tcga_set']; fo = pd.read_csv(ROOTD / f'artifacts/bench_v193/simple/{s}/folds.csv'); fo = fo[fo.fold < 10]; out = {}
    for r in ('late_equal', 'enet_concat', 'xgboost', 'l2_concat', 'svm_rbf', 'late_stack', 'best_simple'): out[r] = float(fo[fo.method == r].f1_macro.mean())
    m = pd.read_csv(ROOTD / f'artifacts/bench_v204/mrna_only_lr/{s}/folds.csv'); out['mrna_only_lr'] = float(m[m.fold < 10].f1_macro.mean()); return out


def smoke_tost():
    lr = np.log(V220_MR / V220_LE); t = tost(lr, V220_COH); print('v220 10 tasks under the v222 test:', {k: (round(v, 4) if isinstance(v, float) else v) for k, v in t.items() if k != 'ci90_ratio'}, [round(x, 3) for x in t['ci90_ratio']])
    assert abs(t['p_tost'] - 0.171) < 0.002, t['p_tost']; print('smoke-tost ok (plan value 0.171)')


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--tasks', nargs='*'); ap.add_argument('--smoke-tost', action='store_true'); ap.add_argument('--out', default='artifacts/transfer_v222_scored'); ap.add_argument('--no-guard', action='store_true'); a = ap.parse_args()
    if a.smoke_tost: smoke_tost(); return
    if not a.tasks: sys.exit('--tasks is required (no default)')
    TL = TK.tasklist(str(ROOT / 'docs/transfer_v222/tasklist_v222.json'))['tasks']
    fz = ROOT / 'docs/FREEZE_v222_outside.md'
    if not a.no_guard:
        if not fz.exists(): sys.exit('refuse: no FREEZE_v222_outside.md')
        if hashlib.sha256(fz.read_bytes()).hexdigest() not in (ROOT / 'docs/EXPERIMENT_LEDGER.md').read_text(): sys.exit('refuse: FREEZE hash not in the ledger')
    sel = [t['task'] for t in TL] if a.tasks == ['all'] else a.tasks; TL = [t for t in TL if t['task'] in sel]
    art = Path(os.environ.get('V222_ART', ROOT / 'artifacts/transfer_v222')); labd = Path(os.environ.get('V222_LAB', ROOT / 'data/transfer_v222/labels'))
    miss = [t['task'] for t in TL for r in ROWS8 if not (art / t['task'] / f'{r}.npz').exists()]
    if miss: sys.exit(f'refuse: missing prediction files for {sorted(set(miss))}')
    out = ROOT / a.out; out.mkdir(parents=True, exist_ok=True); rng = np.random.default_rng(SEED); B = 10000; per = {}
    for sp in TL:
        t = sp['task']; labdf = pd.read_csv(labd / f'{t}.tsv', sep='\t', dtype=str); labs = sp['classes_scored']; labdf = labdf[labdf.label.isin(labs)]; per[t] = {'spec': sp, 'f1': {}, 'f1_qm': {}, 'inner': {}, 'ci': {}}
        cid = {c: i for i, c in enumerate(labs)}; ref, _ = load_pred(art, t, 'late_equal', 'mm', labdf, labs); y = ref.label.map(cid).values; pats = ref.patient.values; idx = rng.integers(0, len(y), size=(B, len(y))); yi = y[idx]; per[t]['n'] = int(len(y)); boot = {}
        for r in ROWS8:
            for wh, key in (('mm', 'f1'), ('qm', 'f1_qm')):
                df, inner = load_pred(art, t, r, wh, labdf, labs); per[t][key][r] = f1p(df, labs)
                if wh == 'mm':
                    assert (df.patient.values == pats).all(); per[t]['inner'][r] = inner; ph = df.yhat.map(lambda v: cid.get(v, -1)).values; boot[r] = macro_f1_boot(yi, ph[idx], list(range(len(labs))))
        per[t]['ci'] = {r: [float(np.percentile(boot[r], 2.5)), float(np.percentile(boot[r], 97.5))] for r in ROWS8}
        per[t]['boot_y'] = np.log(clamp(boot['mrna_only_lr']) / clamp(boot['late_equal'])); per[t]['tcga'] = tcga_scores(sp, ROOT) if (ROOT / f"artifacts/bench_v193/simple/{sp['tcga_set']}/folds.csv").exists() else None
    names = [t['task'] for t in TL]; coh = np.array([t['cohort'] for t in TL]); ncoh = len(set(coh))
    yv = lambda key, a_='mrna_only_lr', b_='late_equal': np.array([np.log(clamp(per[t][key][a_]) / clamp(per[t][key][b_])) for t in names])
    # ---- primary ----
    Y = yv('f1'); P = tost(Y, coh); V = verdict(P, len(names), ncoh); R = {'verdict': V, 'primary': P, 'n_tasks': len(names), 'n_cohorts': ncoh, 'y': dict(zip(names, map(float, Y)))}
    R['S1_margin93'] = tost(Y, coh, DELTA93)
    # S2 driver claim: regret LE minus regret ENET on driver tasks
    drv = [i for i, t in enumerate(TL) if t['class'] == 'driver']
    reg = lambda t, r: max(per[t]['f1'][x] for x in TK.ROWS) - per[t]['f1'][r]; dd = np.array([reg(names[i], 'late_equal') - reg(names[i], 'enet_concat') for i in drv])
    if len(drv) >= 6:
        w = stats.wilcoxon(dd, alternative='greater').pvalue if np.any(dd != 0) else 1.0; mu, se, df = cr2_mean(dd, coh[drv]); pc = float(1 - stats.t.cdf(mu / se, df))
        R['S2_driver'] = {'n': len(drv), 'mean_regret_LE': float(np.mean([reg(names[i], 'late_equal') for i in drv])), 'mean_regret_ENET': float(np.mean([reg(names[i], 'enet_concat') for i in drv])), 'wilcoxon_p': float(w), 'cr2_p': pc, 'replicates': bool(w < 0.05 and pc < 0.05)}
    # S3 pooled with v220
    R['S3_pooled_v220'] = tost(np.r_[np.log(V220_MR / V220_LE), Y], np.r_[np.array(V220_COH), coh])
    # S4 quantile mapping
    R['S4_quantile'] = tost(yv('f1_qm'), coh)
    # S5 leave one cohort out
    R['S5_loco'] = {c: tost(Y[coh != c], coh[coh != c])['p_tost'] for c in sorted(set(coh)) if len(set(coh)) > 2}
    # S6 precision weights
    bv = np.array([per[t]['boot_y'].var(ddof=1) for t in names]); tau2 = max(0.0, float(Y.var(ddof=1) - bv.mean())); R['S6_precision'] = {**tost(Y, coh, w=1 / (bv + tau2)), 'tau2': tau2}
    # S7 against INT (inner-CV pick among LE, ENET, XGB, L2C on TCGA) and the hindsight best other row
    cand = ['late_equal', 'enet_concat', 'xgboost', 'l2_concat']; INT = np.array([per[t]['f1'][max(cand, key=lambda r: per[t]['inner'][r])] for t in names]); BO = np.array([max(per[t]['f1'][r] for r in cand) for t in names]); M = np.array([per[t]['f1']['mrna_only_lr'] for t in names])
    R['S7'] = {'vs_INT': tost(np.log(clamp(M) / clamp(INT)), coh), 'vs_best_other_hindsight': tost(np.log(clamp(M) / clamp(BO)), coh), 'INT_pick': {t: max(cand, key=lambda r: per[t]['inner'][r]) for t in names}}
    # S8 TCGA side
    if all(per[t]['tcga'] for t in names):
        Yt = np.array([np.log(clamp(per[t]['tcga']['mrna_only_lr']) / clamp(per[t]['tcga']['late_equal'])) for t in names]); R['S8'] = {'tost_tcga': tost(Yt, coh), 'share_kept': {r: float(np.mean([per[t]['f1'][r] / per[t]['tcga'][r] for t in names])) for r in ROWS8}}
        R['S8']['mean_tcga'] = {r: float(np.mean([per[t]['tcga'][r] for t in names])) for r in ROWS8}; R['S8']['mean_outside'] = {r: float(np.mean([per[t]['f1'][r] for t in names])) for r in ROWS8}
    # S9 without kidney grade
    k = np.array([t['kind'] != 'grade' for t in TL]); R['S9_no_grade'] = tost(Y[k], coh[k])
    # S10 per-task table
    R['S10'] = {t: {'cohort': per[t]['spec']['cohort'], 'class': per[t]['spec']['class'], 'n': per[t]['n'], 'classes': per[t]['spec']['out_classes'], 'f1': per[t]['f1'], 'ci95': per[t]['ci'], 'tcga': per[t]['tcga'], 'y_ci95': [float(np.percentile(per[t]['boot_y'], 2.5)), float(np.percentile(per[t]['boot_y'], 97.5))], 'spec_gene': per[t]['spec']['gene'], 'kind': per[t]['spec']['kind']} for t in names}
    (out / 'scored_v222.json').write_text(json.dumps(R, indent=1, default=float)); print(json.dumps({k_: R[k_] for k_ in ('verdict', 'primary', 'S1_margin93', 'S2_driver', 'S3_pooled_v220', 'S4_quantile', 'S5_loco', 'S6_precision', 'S9_no_grade') if k_ in R}, indent=1, default=float)); print('wrote', out / 'scored_v222.json')


if __name__ == '__main__': main()
