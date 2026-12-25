#!/usr/bin/env python3
"""v219 A4 scoring (docs/PREREG_v219.md 2.1; pass bar from PREREG_v217 5.5). Reads stored fold scores (folds 0 to 4) of the five rows. Nothing is fitted.
  python3 scripts/score_spike_v219.py --null-check     # reads only the 9 null tasks
  python3 scripts/score_spike_v219.py --score          # ONE scoring run on all 117 tasks; refuses unless the null check passes
Map (FREEZE_v217): driver ENET, epigenetic L2C, expression program MRNA. A cell = cohort x mechanism x strength (mean over 3 replicates). Map win = mapped row best or within 0.005.
Pass: at least 22 of the 27 cells with oracle AUC 0.80 or more, and at least 6 of 9 such cells for each mechanism."""
import argparse, json, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import brm_score_v214 as B
import spike_v219 as S
ROOT = Path(B.ROOT); OUT = ROOT / 'docs/mech_v219'
ROWS = ['LE', 'ENET', 'XGB', 'MRNA', 'L2C']; MAP = {'driver': 'ENET', 'epigenetic': 'L2C', 'program': 'MRNA'}; MECH3 = ['driver', 'epigenetic', 'program']
FOLDS = 5; NSH = 100000; SEED = 2026


def table(names):
    return pd.DataFrame({t: {r: B.score(t, r, folds=FOLDS) for r in ROWS} for t in names}).T


def null_check():
    names = [n for n, c, m, a, r in S.task_list() if m == 'null']; T = table(names)
    rowmean = T.mean(0); ok = bool((rowmean <= 0.55).all() and (T.max(1) <= 0.60).all())
    print('null tasks', len(names)); print('row means:', rowmean.round(4).to_dict()); print('max over rows per task:', T.max(1).round(4).to_dict()); print('NULL CHECK', 'PASS' if ok else 'FAIL: stop and debug')
    return ok, T


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--null-check', action='store_true'); ap.add_argument('--score', action='store_true'); a = ap.parse_args()
    ok, Tn = null_check(); OUT.mkdir(parents=True, exist_ok=True)
    if a.null_check or not ok: sys.exit(0 if ok else 1)
    tl = [x for x in S.task_list() if x[2] != 'null']; names = [x[0] for x in tl]; T = table(names)
    meta = pd.DataFrame([{'task': n, 'cohort': c, 'mech': m, 'auc': au, 'rep': r} for n, c, m, au, r in tl]).set_index('task')
    D = meta.join(T); D['best'] = T.max(1); D['best_row'] = T.idxmax(1)
    D['map_row'] = D.mech.map(MAP); D['map_score'] = [T.loc[t, MAP[m]] for t, m in zip(D.index, D.mech)]; D['map_regret'] = D.best - D.map_score
    D.to_csv(OUT / 'a4_tasks_v219.csv')
    C = D.groupby(['cohort', 'mech', 'auc'])[ROWS].mean().reset_index()
    C['best'] = C[ROWS].max(1); C['best_row'] = C[ROWS].idxmax(1); C['map_row'] = C.mech.map(MAP)
    C['map_score'] = [r[MAP[r.mech]] for _, r in C.iterrows()]; C['win'] = (C.best - C.map_score) <= 0.005 + 1e-12
    C.to_csv(OUT / 'a4_cells_v219.csv', index=False)
    big = C[C.auc >= 0.80]; n_big = int(big.win.sum()); per = {m: int(big[big.mech == m].win.sum()) for m in MECH3}
    passed = bool(n_big >= 22 and all(v >= 6 for v in per.values()))
    low = C[C.auc < 0.80]
    # class-shuffle test on the 108 tasks (shuffle mechanism labels across tasks, counts kept)
    R = D[ROWS].rsub(D.best, axis=0).to_numpy(); col = np.array([ROWS.index(MAP[m]) for m in MECH3]); R3 = R[:, col]
    ri = np.array([MECH3.index(m) for m in D.mech]); obs = float(R3[np.arange(len(ri)), ri].mean()); rng = np.random.default_rng(SEED)
    sh = np.array([R3[np.arange(len(ri)), rng.permutation(ri)].mean() for _ in range(NSH)]); p = (1 + int((sh <= obs + 1e-12).sum())) / (1 + NSH)
    multi = ['LE', 'ENET', 'XGB', 'L2C']; gain = {m: float((C[C.mech == m][multi].max(1) / C[C.mech == m]['MRNA']).mean()) for m in MECH3}
    wins_by_row = {m: C[(C.mech == m) & (C.auc >= 0.80)].best_row.value_counts().to_dict() for m in MECH3}
    res = {'pass': passed, 'cells_big': len(big), 'wins_big': n_big, 'wins_big_by_mech': per, 'wins_070': int(low.win.sum()), 'cells_070': len(low), 'wins_070_by_mech': {m: int(low[low.mech == m].win.sum()) for m in MECH3},
           'shuffle_obs_mean_regret': obs, 'shuffle_mean': float(sh.mean()), 'shuffle_p': p, 'multi_over_mrna_ratio_by_mech': gain, 'best_row_counts_big_cells': wins_by_row,
           'null_row_means': Tn.mean(0).round(4).to_dict(), 'null_max': float(Tn.max().max())}
    (OUT / 'a4_score_v219.json').write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1)); print('A4', 'PASS' if passed else 'FAIL')


if __name__ == '__main__':
    main()
