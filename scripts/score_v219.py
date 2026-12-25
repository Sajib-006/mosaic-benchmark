#!/usr/bin/env python3
"""v219 Part 1 single-task check (docs/PREREG_v219.md 1.7). Descriptive: no p value for the task, no pass or fail, never pooled into the v217 test.
Reads folds 0 to 9 of the five rows for n_hnsc_nsd1f. Prediction: L2C has the lowest regret of ENET, MRNA and L2C. Also prints the Nadeau-Bengio corrected paired t (descriptive)."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).resolve().parent))
import brm_score_v214 as B
ROOT = Path(B.ROOT); OUT = ROOT / 'docs/mech_v219'; TASK = 'n_hnsc_nsd1f'; ROWS = ['LE', 'ENET', 'XGB', 'MRNA', 'L2C']


def fold_scores(row):
    m, kind = B.ROWS[row]
    p = f'{ROOT}/artifacts/bench_v193/simple/{TASK}/folds.csv' if kind == 'simple' else f'{ROOT}/artifacts/bench_v204/mrna_only_lr/{TASK}/folds.csv'
    d = pd.read_csv(p); d = d[d.fold < 10]
    if kind == 'simple': d = d[d.method == m]
    d = d.drop_duplicates('fold').sort_values('fold'); assert len(d) == 10; return d.f1_macro.to_numpy()


def nb_t(a, b, n_test_over_train=0.25):
    d = a - b; n = len(d); v = d.var(ddof=1)
    if v == 0: return float('nan'), float('nan')
    t = d.mean() / np.sqrt((1 / n + n_test_over_train) * v); return float(t), float(2 * stats.t.sf(abs(t), n - 1))


def main():
    F = {r: fold_scores(r) for r in ROWS}; mean = {r: float(F[r].mean()) for r in ROWS}; sem = {r: float(F[r].std(ddof=1) / np.sqrt(10)) for r in ROWS}
    best = max(mean.values()); reg = {r: best - mean[r] for r in ROWS}
    hit = bool(reg['L2C'] < reg['ENET'] and reg['L2C'] < reg['MRNA'])
    sec = {f'L2C_vs_{o}': dict(zip(['nb_t', 'nb_p'], nb_t(F['L2C'], F[o]))) for o in ['ENET', 'MRNA']}
    res = {'task': TASK, 'mean_f1': mean, 'sem': sem, 'regret': reg, 'best_row': max(mean, key=mean.get), 'prediction_hit_L2C_lowest_of_ENET_MRNA_L2C': hit, 'secondary_nadeau_bengio': sec,
           'per_fold': {r: F[r].round(4).tolist() for r in ROWS}}
    OUT.mkdir(parents=True, exist_ok=True); (OUT / 'nsd1_check_v219.json').write_text(json.dumps(res, indent=1))
    pd.DataFrame({'row': ROWS, 'mean_macro_f1': [mean[r] for r in ROWS], 'sem': [sem[r] for r in ROWS], 'regret': [reg[r] for r in ROWS]}).to_csv(OUT / 'nsd1_check_v219.csv', index=False)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
