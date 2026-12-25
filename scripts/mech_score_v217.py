#!/usr/bin/env python3
"""v217 scoring of the expanded mechanism panel (docs/PREREG_v217_mechanism_panel.md section 3). Reads stored fold scores (folds 0 to 9) of the five rows
and the frozen files docs/mech_v217/task_list_v217.json and docs/mech_v217/class_map_v217.json. Nothing is fitted. --sets has no default.
  python3 scripts/mech_score_v217.py --smoke            # v214 tasks with the v214 map: must give p 0.0271 (loop of rng.permutation, 10,000 shuffles, seed 2026)
  python3 scripts/mech_score_v217.py --score --out docs/RESULT_v217_mechanism_panel.md   # ONE scoring run on the frozen new tasks
Primary: T = mean over new tasks of regret of the mapped row; null = class labels shuffled across new tasks (counts kept), 100,000 shuffles, seed 2026;
p = (1 + #(T_shuffled <= T)) / (1 + 100,000). Pass bar p < 0.01. Testable only if >= 20 new tasks and >= 4 per class were scored."""
import argparse, json, sys
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, str(Path(__file__).resolve().parent))
import brm_score_v214 as B
ROOT = Path(B.ROOT); import os; DOC = Path(os.environ.get('V217_DOC', ROOT / 'docs/mech_v217'))
ROWS = ['LE', 'ENET', 'XGB', 'MRNA', 'L2C']; ORDER = ['ENET', 'L2C', 'LE', 'MRNA', 'XGB']; CLS = ['driver', 'epigenetic', 'expression']; SEED = 2026; NSH = 100000
V214MAP = {'driver': 'ENET', 'epigenetic': 'LE', 'expression': 'MRNA'}


def table(tasks):
    return pd.DataFrame({t: {r: B.score(t, r) for r in ROWS + list(B.EXTRA)} for t in tasks}).T


def regret(S):
    return S[ROWS].max(1).values[:, None] - S[ROWS].values            # n x 5, columns in ROWS order


def mean_reg(Rg, cls, mp):
    idx = np.array([ROWS.index(mp[c]) for c in cls]); return float(Rg[np.arange(len(cls)), idx].mean())


def shuffle_p(Rg, cls, mp, n=NSH, loop_style=False):
    """Class-shuffle test. Distinct shuffles are counted; enumeration is not needed for the sizes used (more than 100,000 distinct)."""
    cls = np.array(cls); rng = np.random.default_rng(SEED); obs = mean_reg(Rg, cls, mp); col = np.array([ROWS.index(mp[c]) for c in CLS]); ci = {c: i for i, c in enumerate(CLS)}
    ridx = np.array([ci[c] for c in cls]); R3 = Rg[:, col]                                         # n x 3 : regret of the row each class maps to
    sh = np.empty(n)
    for b in range(n): sh[b] = R3[np.arange(len(cls)), rng.permutation(ridx)].mean()
    cnt = int((sh <= obs + 1e-12).sum()); return obs, (1 + cnt) / (1 + n), cnt / n, float(sh.mean())


def loo_stat(Rg, ridx, order_cols):
    """map-free: for each task pick the row (ORDER tie order) with the lowest mean regret among the other tasks of its class."""
    R = Rg[:, order_cols]; K = len(CLS); tot = []
    oh = np.eye(K)[ridx]; sums = oh.T @ R; nc = oh.sum(0)
    pick = np.argmin((sums[ridx] - R) / (nc[ridx] - 1)[:, None], axis=1); return float(R[np.arange(len(ridx)), pick].mean())


def loo_p(Rg, cls, n=NSH):
    cls = np.array(cls); ci = {c: i for i, c in enumerate(CLS)}; ridx = np.array([ci[c] for c in cls]); oc = [ROWS.index(r) for r in ORDER]; rng = np.random.default_rng(SEED)
    obs = loo_stat(Rg, ridx, oc); sh = np.array([loo_stat(Rg, rng.permutation(ridx), oc) for _ in range(n)]); return obs, (1 + int((sh <= obs + 1e-12).sum())) / (1 + n), float(sh.mean())


def cancer_level(Rg, cls, cancers, mp, n=20000):
    cls = np.array(cls); cancers = np.array(cancers); ci = {c: i for i, c in enumerate(CLS)}; ridx = np.array([ci[c] for c in cls]); col = np.array([ROWS.index(mp[c]) for c in CLS]); R3 = Rg[:, col]
    U = sorted(set(cancers)); m = [cancers == u for u in U]; f = lambda ri: float(np.mean([R3[np.arange(len(ri)), ri][mm].mean() for mm in m])); obs = f(ridx); rng = np.random.default_rng(SEED)
    sh = np.array([f(rng.permutation(ridx)) for _ in range(n)]); return obs, (1 + int((sh <= obs + 1e-12).sum())) / (1 + n), len(U)


def _ok(t):
    try: B.score(t, 'LE'); B.score(t, 'MRNA'); return True
    except Exception: return False


def md(df, fmt='{:.3f}'):
    cols = list(df.columns); L = ['| ' + ' | '.join([df.index.name or ''] + [str(c) for c in cols]) + ' |', '|' + '---|' * (len(cols) + 1)]
    for i, r in df.iterrows(): L.append('| ' + ' | '.join([str(i)] + [fmt.format(v) if isinstance(v, (float, np.floating)) else str(v) for v in r.values]) + ' |')
    return '\n'.join(L)


def smoke():
    tasks = list(B.PANEL); S = table(tasks); Rg = regret(S); cls = [B.PANEL[t][1] for t in tasks]
    obs, p, praw, mu = shuffle_p(Rg, cls, V214MAP, n=10000)
    print(f'smoke v214 map on v214 15: T {obs:.4f} mean shuffled {mu:.4f} p(v214 style, count/n) {praw:.4f} p(+1 style) {p:.4f}  (v214 result: 0.0174 / 0.0287 / 0.0271)')
    # v214 loop uses rng.permutation(cls) on string labels: same stream as permuting indices
    ok = abs(praw - 0.0271) < 0.0005 and abs(obs - 0.0174) < 0.0005; print('SMOKE', 'PASS' if ok else 'FAIL'); return ok


def dry():
    """Prints task counts and row presence only. No score, regret or p value."""
    tl = json.loads((DOC / 'task_list_v217_a1.json').read_text()); ok = 0; cnt = {}
    for k in tl['kept']:
        t = k['task']; miss = []
        for r in ROWS:
            try: B.score(t, r)
            except Exception as e: miss.append(r)
        for r in B.EXTRA:
            try: B.score(t, r)
            except Exception: miss.append(r)
        print(f"{t:16s} {k['class']:11s} {'all rows present' if not miss else 'MISSING ' + ','.join(miss)}"); ok += not miss; cnt[k['class']] = cnt.get(k['class'], 0) + (not miss)
    print('tasks with all rows:', ok, 'of', len(tl['kept']), cnt)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--smoke', action='store_true'); ap.add_argument('--score', action='store_true'); ap.add_argument('--out'); ap.add_argument('--share'); ap.add_argument('--dry', action='store_true'); a = ap.parse_args()
    if a.dry: return dry()
    if a.smoke: sys.exit(0 if smoke() else 1)
    assert a.score, 'use --smoke or --score'
    tl = json.loads((DOC / 'task_list_v217_a1.json').read_text()); cm = json.loads((DOC / 'class_map_v217.json').read_text()); MAP = cm['map']
    meta = {k['task']: k for k in tl['kept']}; tasks = []; missing = []
    for t in meta:
        try: B.score(t, 'LE'); [B.score(t, r) for r in ROWS]; tasks.append(t)
        except Exception as e: missing.append((t, str(e)[:80]))
    cnt = {c: sum(meta[t]['class'] == c for t in tasks) for c in CLS}
    out = ['# v217 result: expanded mechanism panel', '']
    testable = len(tasks) >= 20 and min(cnt.values()) >= 4
    S = table(tasks); Rg = regret(S); cls = [meta[t]['class'] for t in tasks]; canc = [meta[t]['cancer'] for t in tasks]; circ = np.array([bool(meta[t]['circular']) for t in tasks]); tierA = np.array([meta[t]['tier'] == 'A' for t in tasks])
    if not testable:
        out += ['Verdict: **NOT TESTABLE**', '', f'Scored tasks {len(tasks)}, per class {cnt}. Missing: {missing}. No claim either way.']
        if a.out: Path(a.out).write_text('\n'.join(out))
        print('\n'.join(out)); return
    obs, p, praw, mu = shuffle_p(Rg, cls, MAP); verdict = 'CONFIRMED (PASS)' if p < 0.01 else 'NOT CONFIRMED (FAIL)'
    shuffled_effect = (mu - obs) / mu
    out += [f'Verdict: **{verdict}**. Primary test: mean regret of the mapped row {obs:.4f}, mean over 100,000 class shuffles {mu:.4f} (the mapped rows have {100*shuffled_effect:.0f} percent lower regret than shuffled classes), one-sided p = {p:.5f} (bar 0.01).', '',
            'Map from the 24 earlier tasks (frozen): ' + ', '.join(f'{c} to {MAP[c]}' for c in CLS) + f'. New tasks scored: {len(tasks)} ({cnt}).' + (f' Tasks lost in the build: {missing}.' if missing else ''), '']
    if p >= 0.01 and p < 0.05: out += ['The direction held (p = %.4f) but did not reach the pre-set bar of 0.01.' % p, '']
    # per-task table
    best = S[ROWS].idxmax(1); mapped = pd.Series({t: MAP[meta[t]['class']] for t in tasks}); T = S[ROWS].round(3).copy()
    T.insert(0, 'class', cls); T.insert(1, 'cancer', canc); T.insert(2, 'map row', mapped.values); T['best'] = best.values
    T['map regret'] = [round(float(Rg[i, ROWS.index(mapped.iloc[i])]), 3) for i in range(len(tasks))]; T['circular'] = circ.astype(int); T['tier'] = [meta[t]['tier'] for t in tasks]; T.index.name = 'task'
    out += ['## 1. Per-task table (mean macro-F1 over folds 0 to 9)', '', md(T), '']
    # per class
    ct = []
    for c in CLS:
        m = np.array(cls) == c
        for j, r in enumerate(ROWS): ct.append({'class': c, 'row': r, 'n': int(m.sum()), 'mean regret': Rg[m, j].mean(), 'share best or within 0.005': float((Rg[m, j] <= 0.005).mean()), 'share best': float((Rg[m, j] == 0).mean())})
    out += ['## 2. Per-class summary', '', md(pd.DataFrame(ct).set_index('class')), '']
    res = {'verdict': verdict, 'p': p, 'T': obs, 'T_shuffled_mean': mu, 'n_tasks': len(tasks), 'counts': cnt, 'map': MAP}
    # secondaries
    out += ['## 3. Secondary endpoints (never change the verdict)', '']
    def sub(mask, name):
        if mask.sum() < 6 or any(((np.array(cls)[mask]) == c).sum() < 2 for c in CLS): return f'| {name} | {int(mask.sum())} | not computed (too few tasks per class) | | |'
        o, pp, _, m_ = shuffle_p(Rg[mask], list(np.array(cls)[mask]), MAP, n=20000); return f'| {name} | {int(mask.sum())} | {o:.4f} | {m_:.4f} | {pp:.5f} |'
    out += ['### S6 splits (class-shuffle test, 20,000 shuffles, seed 2026)', '', '| Subset | tasks | mapped regret | mean shuffled | p |', '|---|---|---|---|---|', sub(np.ones(len(tasks), bool), 'all (check, 20,000 shuffles)'), sub(~circ, 'non-circular'), sub(tierA, 'tier A only'), '']
    res['p_noncircular'] = None
    mm = ~circ
    if mm.sum() >= 6 and all(((np.array(cls)[mm]) == c).sum() >= 2 for c in CLS): res['p_noncircular'] = shuffle_p(Rg[mm], list(np.array(cls)[mm]), MAP, n=NSH)[1]
    ob2, p2, nu = cancer_level(Rg, cls, canc, MAP); out += [f'Cancer level ({nu} cancers as units, mean regret per cancer under the map, 20,000 shuffles of class labels across tasks): mean {ob2:.4f}, p = {p2:.5f}.', '']
    lo = []
    for u in sorted(set(canc)):
        k = np.array(canc) != u
        if all(((np.array(cls)[k]) == c).sum() >= 2 for c in CLS): lo.append((u, shuffle_p(Rg[k], list(np.array(cls)[k]), MAP, n=20000)[1]))
    out += ['Leave-one-cancer-out p (20,000 shuffles each): min %.5f, max %.5f (cancer %s).' % (min(x[1] for x in lo), max(x[1] for x in lo), max(lo, key=lambda x: x[1])[0]), '']
    res['loco_p_range'] = [min(x[1] for x in lo), max(x[1] for x in lo)]
    # per class share where map row best or within 0.005
    sh = {c: float(np.mean([Rg[i, ROWS.index(MAP[c])] <= 0.005 for i in range(len(tasks)) if cls[i] == c])) for c in CLS}
    bs = float((S[ROWS].max(1) - S['best_simple']).mean()); le = float(Rg[:, ROWS.index('LE')].mean()); out += ['Share of tasks where the mapped row is best or within 0.005 of best: ' + ', '.join(f'{c} {sh[c]:.2f}' for c in CLS) + f'. Mean regret next to the map: mapped {obs:.4f}, always LE {le:.4f}, best_simple (inner-CV pick) {bs:.4f}, ' + ', '.join(f'always {r} {Rg[:, j].mean():.4f}' for j, r in enumerate(ROWS)) + '.', '']
    # S3 v214 map on v214 + new
    t14 = list(B.PANEL); S14 = table(t14); R14 = regret(S14); cl14 = [B.PANEL[t][1] for t in t14]
    o3, p3, _, m3 = shuffle_p(np.vstack([R14, Rg]), cl14 + cls, V214MAP, n=NSH)
    o3n, p3n, _, m3n = shuffle_p(R14, cl14, V214MAP, n=NSH); out += ['### S3 original v214 map (driver ENET, epigenetic LE, expression MRNA) on v214 15 plus new tasks', '', f'Mean regret {o3:.4f}, mean shuffled {m3:.4f}, p = {p3:.5f} (bar for the word supports: 0.01). On the new tasks alone with the v214 map: see below.', '']
    on, pn, _, mn = shuffle_p(Rg, cls, V214MAP, n=NSH); out += [f'The v214 map on the new tasks alone: mean regret {on:.4f}, mean shuffled {mn:.4f}, p = {pn:.5f}.', '']
    res['S3_p'] = p3; res['v214map_new_p'] = pn
    # S4 pooled with the new map: old 9 + v214 15 + new
    t24 = list(B.OLD) + t14; S24 = table(t24); R24 = regret(S24); cl24 = [{**B.OLD, **B.PANEL}[t][1] for t in t24]
    o4, p4, _, m4 = shuffle_p(np.vstack([R24, Rg]), cl24 + cls, MAP, n=NSH); out += ['### S4 pooled with the new map (old 9 + v214 15 + new; descriptive, the map was learned on the first 24)', '', f'Mean regret {o4:.4f}, mean shuffled {m4:.4f}, p = {p4:.5f}.', '']
    # S5 map-free
    ol, pl, ml = loo_p(Rg, cls); out += ['### S5 map-free leave-one-task-out', '', f'Mean regret of the row picked from the other new tasks of the same class: {ol:.4f}, mean shuffled {ml:.4f}, p = {pl:.5f} (100,000 shuffles).', '']
    res['S5_p'] = pl
    # S1, S2: methylation share vs gain
    if a.share and Path(a.share).exists():
        sh_ = pd.read_csv(a.share).set_index('task')   # columns: task, share_meth
        def sp(names, label, one_sided=True):
            names = [t for t in names if t in sh_.index and _ok(t)]
            if len(names) < 4: return f'{label}: too few tasks with a share value ({len(names)})'
            g = pd.Series({t: B.score(t, 'LE') / B.score(t, 'MRNA') for t in names}); x = sh_.loc[names, 'share_meth']
            rho = spearmanr(x, g)[0]; rng = np.random.default_rng(SEED); perm = np.array([spearmanr(x, rng.permutation(g.values))[0] for _ in range(10000)]); pp = (1 + int((perm >= rho).sum())) / 10001
            return f'{label}: {len(names)} tasks, Spearman rho {rho:.3f}, one-sided permutation p {pp:.4f}'
        nc = [t for t in tasks if not meta[t]['circular']]
        out += ['### S1 methylation share vs gain (LE / MRNA macro-F1 ratio)', '', '- ' + sp(nc, 'new non-circular tasks (bar: rho at least 0.5 and p below 0.05)'), '- ' + sp(tasks, 'all new tasks (flagged: includes circular)'), '']
        pool = [t for t in sh_.index]
        old = [t for t in pool if t in B.OLD]; v14 = [t for t in pool if t in B.PANEL]
        nc_pool = [t for t in pool if (t in meta and not meta[t]['circular']) or (t in B.PANEL and not B.PANEL[t][3]) or t in B.OLD]
        out += ['### S2 pooled share test (descriptive)', '', '- ' + sp(pool, 'old + v214 + new'), '- ' + sp(nc_pool, 'non-circular subset of the pool'), '']
    else: out += ['### S1 and S2 methylation share: not run (no share file)', '']
    out += ['## 4. Notes', '', f'Tasks in the frozen list: {tl["total"]}; scored: {len(tasks)}. Tier B tasks: {[t for t in tasks if meta[t]["tier"]=="B"]}. Circular tasks: {int(circ.sum())}.']
    res['non_circular_p'] = res['p_noncircular']; txt = '\n'.join(out)
    if a.out: Path(a.out).write_text(txt); Path(a.out.replace('.md', '.json')).write_text(json.dumps(res, indent=1, default=str)); T.to_csv(a.out.replace('.md', '_per_task.csv'))
    print(txt)


if __name__ == '__main__':
    main()
