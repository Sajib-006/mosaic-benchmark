#!/usr/bin/env python3
"""v221 A4b scoring (docs/PREREG_v221_A4b.md sections 2, 6 and 8). Reads stored fold scores (folds 0 to 4) of the five rows. Nothing is fitted.
  python3 scripts/score_spike_v221.py --readability   # stage 1 only (27 tasks at 0.97): prints readable yes or no per mechanism, no row names
  python3 scripts/score_spike_v221.py --score         # ONE scoring run; refuses unless the readability json is committed and the null check
                                                      # (reused v219 nulls) passes
Map (FREEZE_v217): driver ENET, epigenetic L2C, expression program MRNA. A cell = cohort x mechanism x strength (mean over 3 replicates).
Readable cell: best of the five rows (cell mean) at least 0.60. Stage 2 for a mechanism: at least 2 of its 3 cells at 0.97 readable.
Testable mechanism: at least 6 of its 9 cells at oracle AUC 0.80 or more readable. K5: a row's cell mean above the mean oracle macro-F1
ceiling of the cell's 3 tasks + 0.03 flags the whole result as artifact. Pass bar (v217 5.5): 22 of 27 cells and 6 of 9 per mechanism."""
import argparse, json, subprocess, sys
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import brm_score_v214 as B
import spike_v221 as S
ROOT = Path(B.ROOT); OUT = ROOT / 'docs/mech_v221'; READ_JSON = OUT / 'readability_v221.json'
ROWS = ['LE', 'ENET', 'XGB', 'MRNA', 'L2C']; MAP = {'driver': 'ENET', 'epigenetic': 'L2C', 'program': 'MRNA'}; MECH3 = ['driver', 'epigenetic', 'program']
FOLDS = 5; NSH = 100000; SEED = 2026; READ_BAR = 0.60; K5_MARGIN = 0.03; TIE = 0.005


def table(names):
    return pd.DataFrame({t: {r: B.score(t, r, folds=FOLDS) for r in ROWS} for t in names}).T


def require_readability(path=READ_JSON, root=ROOT):
    """--score needs the readability json to exist and to be committed unchanged in git."""
    path = Path(path)
    if not path.exists(): raise SystemExit(f'REFUSED: {path} is missing (run --readability and commit it first)')
    rel = str(path.resolve().relative_to(Path(root).resolve())) if str(path.resolve()).startswith(str(Path(root).resolve())) else None
    if rel is None: raise SystemExit(f'REFUSED: {path} is not inside the repo')
    a = subprocess.run(['git', '-C', str(root), 'ls-files', '--error-unmatch', rel], capture_output=True)
    b = subprocess.run(['git', '-C', str(root), 'diff', '--quiet', 'HEAD', '--', rel], capture_output=True)
    if a.returncode != 0 or b.returncode != 0: raise SystemExit(f'REFUSED: {rel} is not committed unchanged')
    return json.loads(path.read_text())


def readability():
    tl = S.task_list(1); T = table([x[0] for x in tl])
    meta = pd.DataFrame([{'task': n, 'cohort': c, 'mech': m} for n, c, m, a, r in tl]).set_index('task')
    C = meta.join(T).groupby(['cohort', 'mech'])[ROWS].mean(); best = C.max(1)
    cells = {f'{c}_{m}': bool(best[(c, m)] >= READ_BAR) for c, m in C.index}
    mech = {m: {'readable_cells_at_097': int(sum(cells[f'{c}_{m}'] for c in S.COH)), 'go_stage2': bool(sum(cells[f'{c}_{m}'] for c in S.COH) >= 2)} for m in MECH3}
    res = {'rule': 'readable cell = best of five rows (cell mean) >= 0.60; stage 2 if >= 2 of 3 cells at 0.97 readable', 'cells_097': cells, 'mechanisms': mech}
    OUT.mkdir(parents=True, exist_ok=True); READ_JSON.write_text(json.dumps(res, indent=1))
    for m in MECH3: print(f'{m}: readable at 0.97 {"yes" if mech[m]["go_stage2"] else "no"} ({mech[m]["readable_cells_at_097"]} of 3 cells)')
    return res


def null_check():
    names = [x[0] for x in S.null_tasks()]; T = table(names)
    rowmean = T.mean(0); ok = bool((rowmean <= 0.55).all() and (T.max(1) <= 0.60).all())
    print('null tasks (reused from v219)', len(names)); print('row means:', rowmean.round(4).to_dict()); print('max over rows per task:', T.max(1).round(4).to_dict())
    print('NULL CHECK', 'PASS' if ok else 'FAIL: stop and debug'); return ok, T


def score():
    rd = require_readability(); ok, Tn = null_check()
    if not ok: sys.exit(1)
    go = [m for m in MECH3 if rd['mechanisms'][m]['go_stage2']]
    tl = [x for x in S.task_list() if x[3] == 0.97 or x[2] in go]
    spec = json.loads(S.SPEC_PATH.read_text()); names = [x[0] for x in tl]; T = table(names)
    meta = pd.DataFrame([{'task': n, 'cohort': c, 'mech': m, 'auc': au, 'rep': r, 'oracle_f1_ceiling': spec['tasks'][n]['oracle_f1_ceiling']} for n, c, m, au, r in tl]).set_index('task')
    D = meta.join(T); D['best'] = T.max(1); D['best_row'] = T.idxmax(1); D['map_row'] = D.mech.map(MAP)
    D['map_score'] = [T.loc[t, MAP[m]] for t, m in zip(D.index, D.mech)]; D['map_regret'] = D.best - D.map_score
    OUT.mkdir(parents=True, exist_ok=True); D.to_csv(OUT / 'a4b_tasks_v221.csv')
    C = D.groupby(['cohort', 'mech', 'auc'])[ROWS + ['oracle_f1_ceiling']].mean().reset_index()
    C['best'] = C[ROWS].max(1); C['best_row'] = C[ROWS].idxmax(1); C['map_row'] = C.mech.map(MAP)
    C['map_score'] = [r[MAP[r.mech]] for _, r in C.iterrows()]; C['win'] = (C.best - C.map_score) <= TIE + 1e-12; C['readable'] = C.best >= READ_BAR
    C['k5_excess'] = C[ROWS].max(1) - C.oracle_f1_ceiling; C['k5_trip'] = C.k5_excess > K5_MARGIN
    C.to_csv(OUT / 'a4b_cells_v221.csv', index=False)
    big = C[C.auc >= 0.80]; low = C[C.auc < 0.80]
    readable_big = {m: int(big[big.mech == m].readable.sum()) for m in MECH3}
    testable = {m: bool(m in go and readable_big[m] >= 6) for m in MECH3}
    per = {m: int(big[big.mech == m].win.sum()) for m in MECH3}; n_big = int(big.win.sum())
    bar_pass = bool(len(big) == 27 and n_big >= 22 and all(v >= 6 for v in per.values()))
    k5 = bool(C.k5_trip.any()); nt = sum(testable.values())
    if k5: outcome = 'F. ARTIFACT'
    elif nt == 3: outcome = 'A. PASS' if bar_pass else 'B. FAIL'
    elif nt > 0: outcome = 'C. PARTIAL'
    else: outcome = 'D. NOT TESTABLE'
    # reported items
    res = {'outcome': outcome, 'stage2_mechanisms': go, 'testable': testable, 'readable_cells_big_by_mech': readable_big, 'cells_big': int(len(big)), 'wins_big': n_big,
           'wins_big_by_mech': per, 'cells_big_by_mech': {m: int((big.mech == m).sum()) for m in MECH3}, 'bar_pass_if_judged': bar_pass,
           'per_mech_bar_6_of_9': {m: bool(testable[m] and per[m] >= 6) for m in MECH3},
           'wins_070': int(low.win.sum()), 'cells_070': int(len(low)), 'wins_070_by_mech': {m: int(low[low.mech == m].win.sum()) for m in MECH3},
           'k5_tripped': k5, 'k5_max_excess': float(C.k5_excess.max()), 'k5_cells_tripped': C[C.k5_trip][['cohort', 'mech', 'auc']].astype(str).agg('_'.join, axis=1).tolist(),
           'best_row_counts_big_cells': {m: big[big.mech == m].best_row.value_counts().to_dict() for m in MECH3},
           'null_row_means': Tn.mean(0).round(4).to_dict(), 'null_max': float(Tn.max().max())}
    mechs = sorted(set(D.mech), key=MECH3.index)
    if len(mechs) >= 2:
        R = D[ROWS].rsub(D.best, axis=0).to_numpy(); col = np.array([ROWS.index(MAP[m]) for m in mechs]); R3 = R[:, col]
        ri = np.array([mechs.index(m) for m in D.mech]); obs = float(R3[np.arange(len(ri)), ri].mean()); rng = np.random.default_rng(SEED)
        sh = np.array([R3[np.arange(len(ri)), rng.permutation(ri)].mean() for _ in range(NSH)]); p = (1 + int((sh <= obs + 1e-12).sum())) / (1 + NSH)
        res.update(shuffle_tasks=int(len(D)), shuffle_obs_mean_regret=obs, shuffle_mean=float(sh.mean()), shuffle_p=p)
    multi = ['LE', 'ENET', 'XGB', 'L2C']; res['multi_over_mrna_ratio_by_mech'] = {m: float((C[C.mech == m][multi].max(1) / C[C.mech == m]['MRNA']).mean()) for m in mechs}
    c19 = ROOT / 'docs/mech_v219/a4_cells_v219.csv'
    if c19.exists():
        o = pd.read_csv(c19)[['cohort', 'mech', 'auc', 'XGB']].rename(columns={'XGB': 'XGB_v219'})
        X = C[['cohort', 'mech', 'auc', 'XGB']].rename(columns={'XGB': 'XGB_v221'}).merge(o, on=['cohort', 'mech', 'auc']); X['ratio_v219_over_v221'] = X.XGB_v219 / X.XGB_v221
        X.to_csv(OUT / 'a4b_xgb_v219_vs_v221.csv', index=False); res['xgb_v219_over_v221_mean_ratio_by_mech'] = X.groupby('mech').ratio_v219_over_v221.mean().to_dict()
    (OUT / 'a4b_score_v221.json').write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1)); print('A4b', outcome)
    return res


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--readability', action='store_true'); ap.add_argument('--score', action='store_true'); a = ap.parse_args()
    if a.readability: readability()
    elif a.score: score()
    else: ap.print_help()
