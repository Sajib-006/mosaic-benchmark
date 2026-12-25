#!/usr/bin/env python3
"""v214 scoring of the biology-routed model choice (docs/PLAN_v214_biology_routing.md, sections 2.2, 3.3 and 4). Reads only the rows' folds.csv
(folds 0 to 9) and the frozen route table below. --sets has no default. One scoring run writes the result file given by --out.
--smoke scores the nine old sets with four rows (L2C left out) and prints the table of section 1.1 (post hoc check of the code, not a test)."""
import argparse, json, sys
import numpy as np, pandas as pd
from scipy.stats import binomtest, wilcoxon
ROOT = str(__import__('pathlib').Path(__file__).resolve().parents[1])
ROWS = {'LE': ('late_equal', 'simple'), 'ENET': ('enet_concat', 'simple'), 'XGB': ('xgboost', 'simple'), 'MRNA': ('mrna_only_lr', 'v204'), 'L2C': ('l2_concat', 'simple')}
EXTRA = {'svm_rbf': 'svm_rbf', 'late_stack': 'late_stack', 'best_simple': 'best_simple'}
ROUTE = {'driver': 'ENET', 'epigenetic': 'LE', 'expression': 'MRNA'}
# frozen class of each task (plan 2.3) and pathology flag (BRM-b), circular flag
PANEL = {  # name: (cancer, class, pathology, circular)
    'm_hnsc_ccnd1': ('HNSC', 'driver', 0, 0), 'm_blca_cdkn2a': ('BLCA', 'driver', 0, 0), 'm_prad_pten': ('PRAD', 'driver', 0, 0), 'm_lihc_myc': ('LIHC', 'driver', 0, 0), 'm_lgg_tert': ('LGG', 'driver', 0, 0),
    'm_lgg_idh': ('LGG', 'epigenetic', 0, 0), 'm_pcpg_meth': ('PCPG', 'epigenetic', 0, 1), 'm_thca_meth': ('THCA', 'epigenetic', 0, 1), 'm_lihc_meth': ('LIHC', 'epigenetic', 0, 1), 'm_hnsc_meth': ('HNSC', 'epigenetic', 0, 1),
    'm_blca_pap': ('BLCA', 'expression', 1, 0), 'm_prad_gleason': ('PRAD', 'expression', 1, 0), 'm_kirp_type': ('KIRP', 'expression', 1, 0), 'm_hnsc_grade': ('HNSC', 'expression', 1, 0), 'm_thca_mrna': ('THCA', 'expression', 0, 1)}
OLD = {'prad': ('PRAD', 'driver', 0, 0), 'hnsc': ('HNSC', 'expression', 0, 0), 'ucec': ('UCEC', 'epigenetic', 0, 0), 'stad': ('STAD', 'epigenetic', 0, 0), 'coadread': ('COAD', 'epigenetic', 0, 0),
       'kipan': ('KIPAN', 'expression', 1, 0), 'lgg': ('LGG', 'expression', 1, 0), 'brca': ('BRCA', 'expression', 0, 0), 'brca_tcga': ('BRCA2', 'expression', 0, 0)}
SEED = 2026


def score(task, row, folds=10):
    if row in ROWS: m, kind = ROWS[row]
    else: m, kind = EXTRA[row], 'simple'
    p = f'{ROOT}/artifacts/bench_v193/simple/{task}/folds.csv' if kind == 'simple' else f'{ROOT}/artifacts/bench_v204/mrna_only_lr/{task}/folds.csv'
    d = pd.read_csv(p); d = d[d.fold < folds]
    if kind == 'simple': d = d[d.method == m]
    d = d.drop_duplicates('fold'); assert len(d) == folds, (task, row, len(d)); return float(d.f1_macro.mean())


def sign_p(w, l):
    return float(binomtest(w, w + l, 0.5, alternative='greater').pvalue) if w + l > 0 else 1.0


def analyse(S, panel, rows, brm_b=False):
    """S: DataFrame tasks x rows of mean macro-F1. Returns a dict of numbers for one routing rule."""
    best = S[rows].max(1); R = S[rows].rsub(best, axis=0)   # regret per row
    def routed(task, b=False):
        c = panel[task][1]
        if b and panel[task][2]: return 'LE'
        return ROUTE[c]
    rt = pd.Series({t: routed(t, brm_b) for t in S.index}); brm_s = pd.Series({t: S.loc[t, rt[t]] for t in S.index}); brm_r = best - brm_s
    return best, R, rt, brm_s, brm_r


def rules(S, panel, rows, brm_b=False, label=''):
    best, R, rt, brm_s, brm_r = analyse(S, panel, rows, brm_b); out = {'route': rt}
    fixed = {r: float(R[r].mean()) for r in rows}; out['mean_regret'] = {'BRM': float(brm_r.mean()), **fixed}
    out['B1'] = bool(brm_r.mean() < min(fixed.values()) and brm_r.mean() <= fixed['LE'] - 0.005)
    d = (brm_s - S['LE'])[rt != 'LE']; w, l = int((d > 0.002).sum()), int((d < -0.002).sum()); out['wins'], out['losses'], out['ties'], out['n_nonLE'] = w, l, int(len(d) - w - l), int(len(d))
    out['sign_p'] = sign_p(w, l); out['B2'] = bool(out['sign_p'] < 0.05)
    try: out['wilcoxon_p'] = float(wilcoxon(d[d != 0], alternative='greater').pvalue)
    except Exception: out['wilcoxon_p'] = float('nan')
    bf = min(fixed, key=fixed.get); dd = (brm_s - S[bf])[rt != bf]; out['best_fixed'] = bf; out['wins_vs_best_fixed'] = [int((dd > 0.002).sum()), int((dd < -0.002).sum())]
    viol = ((brm_r > 0.050) | ((brm_s - S['LE']) < -0.030)); out['B4_violations'] = viol[viol].index.tolist(); out['B4'] = bool(viol.sum() == 0)
    out['max_regret'] = float(brm_r.max()); out['min_vs_LE'] = float((brm_s - S['LE']).min()); out['n_regret_le_010'] = int((brm_r <= 0.010).sum())
    cls = pd.Series({t: panel[t][1] for t in S.index}); cm = {c: R[cls == c].mean() for c in ['driver', 'epigenetic', 'expression']}
    near = 0; per = {}
    for c, rr in ROUTE.items():
        if brm_b and c == 'expression': pass
        ok = bool(cm[c][rr] <= cm[c].min() + 0.005); per[c] = ok; near += ok
    out['class_near_best'] = per; out['works'] = bool(out['B1'] and out['B4'] and out['n_regret_le_010'] >= 10 and near >= 2)
    out['K1'] = bool(brm_r.mean() >= fixed['LE']); out['K2'] = bool(len(viol[viol]) >= 2); out['K3'] = bool(cm['driver']['ENET'] > cm['driver']['LE'] and cm['expression']['MRNA'] > cm['expression']['LE'])
    out['kill'] = bool(out['K1'] or out['K2'] or out['K3'])
    out['verdict'] = 'KILL' if out['kill'] else 'PASS' if (out['B1'] and out['B2'] and out['B4']) else 'WORKS FOR ENOUGH CASES' if out['works'] else 'SAFE AND BETTER ON AVERAGE, NOT SIGNIFICANT' if (out['B1'] and out['B4']) else 'NO PASS (no rule set met, no kill)'
    out['brm_regret_by_task'] = brm_r.round(4).to_dict(); return out


def shuffle_test(S, panel, rows, n=10000):
    best = S[rows].max(1); tasks = list(S.index); cls = np.array([panel[t][1] for t in tasks]); rng = np.random.default_rng(SEED)
    reg = np.array([[best[t] - S.loc[t, r] for r in ['ENET', 'LE', 'MRNA']] for t in tasks]); col = {'driver': 0, 'epigenetic': 1, 'expression': 2}
    def mr(c): return float(np.mean([reg[i, col[c[i]]] for i in range(len(c))]))
    obs = mr(cls); sh = np.array([mr(rng.permutation(cls)) for _ in range(n)]); return obs, float((sh <= obs + 1e-12).mean()), float(sh.mean())


def md_table(df, fmt='{:.3f}'):
    cols = list(df.columns); lines = ['| ' + ' | '.join([df.index.name or ''] + [str(c) for c in cols]) + ' |', '|' + '---|' * (len(cols) + 1)]
    for i, r in df.iterrows(): lines.append('| ' + ' | '.join([str(i)] + [fmt.format(v) if isinstance(v, (float, np.floating)) else str(v) for v in r.values]) + ' |')
    return '\n'.join(lines)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--sets', nargs='+', required=True); ap.add_argument('--out'); ap.add_argument('--smoke', action='store_true'); a = ap.parse_args()
    if a.smoke:
        rows = ['LE', 'ENET', 'XGB', 'MRNA']; panel = OLD; S = pd.DataFrame({t: {r: score(t, r) for r in rows} for t in a.sets}).T
        best, R, rt, brm_s, brm_r = analyse(S, panel, rows)
        print(pd.DataFrame({'route': rt, 'regret_route': brm_r.round(3), 'regret_LE': R['LE'].round(3)}).to_string()); print('mean regret BRM %.3f' % brm_r.mean(), R.mean().round(3).to_dict(), 'worst BRM %.3f LE %.3f' % (brm_r.max(), R['LE'].max())); return
    rows = list(ROWS); panel = PANEL; tasks = a.sets
    S = pd.DataFrame({t: {r: score(t, r) for r in rows + list(EXTRA)} for t in tasks}).T; S.index.name = 'task'; main_rules = rules(S, panel, rows)
    out = ['# v214 result: biology-routed model choice (BRM) on the 15-task mechanism panel', '', 'One scoring run of `scripts/brm_score_v214.py` with the rules frozen in `docs/PLAN_v214_biology_routing.md` section 4. No route, task or threshold was changed after scoring.', '']
    def block(title, res, S_, extra=''):
        o = [f'## {title}', '', f'Verdict: **{res["verdict"]}**. {extra}', '', '| Item | Value |', '|---|---|']
        o += [f'| Mean regret (BRM / ' + ' / '.join(rows) + ') | ' + ' / '.join('%.4f' % res['mean_regret'][k] for k in ['BRM'] + rows) + ' |',
              f'| B1 mean regret below every fixed row and at least 0.005 below LE | {res["B1"]} |',
              f'| B2 BRM minus LE on the {res["n_nonLE"]} non-LE tasks: wins / losses / ties | {res["wins"]} / {res["losses"]} / {res["ties"]}, sign test p = {res["sign_p"]:.4f}, Wilcoxon p = {res["wilcoxon_p"]:.4f}, rule met: {res["B2"]} |',
              f'| Wins / losses vs best fixed row ({res["best_fixed"]}) | {res["wins_vs_best_fixed"][0]} / {res["wins_vs_best_fixed"][1]} |',
              f'| B4 safety: max BRM regret {res["max_regret"]:.3f} (limit 0.050), worst BRM minus LE {res["min_vs_LE"]:.3f} (limit -0.030) | {res["B4"]}; violations {res["B4_violations"]} |',
              f'| Tasks with BRM regret at most 0.010 | {res["n_regret_le_010"]} of {len(S_)} |', f'| Routed row within 0.005 of the best class-mean row, by class | {res["class_near_best"]} |',
              f'| Kill K1 / K2 / K3 | {res["K1"]} / {res["K2"]} / {res["K3"]} |']
        return o + ['']
    obs, p, mu = shuffle_test(S, panel, rows)
    main_rules['B3_p'] = p; out += block('1. Main rule (BRM), 15 tasks', main_rules, S, f'B3 class-shuffle test (10,000 shuffles, seed 2026): BRM mean regret {obs:.4f}, mean over shuffles {mu:.4f}, p = {p:.4f}, rule met: {p < 0.05}.')
    rb = rules(S, panel, rows, brm_b=True); out += block('2. Variant BRM-b (pathology labels to LE), secondary, never counts for pass or kill', rb, S)
    # per-task table
    cls = pd.Series({t: panel[t][1] for t in tasks}); T = S.round(3).copy(); T.insert(0, 'class', cls); T.insert(1, 'route', main_rules['route']); T['best'] = S[rows].idxmax(1); T['BRM regret'] = pd.Series(main_rules['brm_regret_by_task']); T['circular'] = [panel[t][3] for t in tasks]
    out += ['## 3. Per-task table (mean macro-F1 over folds 0 to 9)', '', md_table(T, '{:.3f}'), '']
    best, R, rt, brm_s, brm_r = analyse(S, panel, rows)
    ct = []
    for c in ['driver', 'epigenetic', 'expression']:
        m = cls == c
        for r in rows: ct.append({'class': c, 'row': r, 'n': int(m.sum()), 'mean regret': R.loc[m, r].mean(), 'mean gain over LE': (S.loc[m, r] - S.loc[m, 'LE']).mean(), 'share best': float((S.loc[m, rows].idxmax(1) == r).mean())})
    out += ['## 4. Class table (the main value of the run)', '', md_table(pd.DataFrame(ct).set_index('class')), '']
    sp = ['## 5. Splits (main rule)', '', '| Subset | tasks | BRM regret | LE regret | ENET | XGB | MRNA | L2C | verdict | B1 | B2 (wins/losses, p) | B4 |', '|---|---|---|---|---|---|---|---|---|---|---|---|']
    for nm, keep in [('non-circular', [t for t in tasks if not panel[t][3]]), ('without LGG IDH', [t for t in tasks if t != 'm_lgg_idh'])]:
        r2 = rules(S.loc[keep], panel, rows); mr_ = r2['mean_regret']
        sp.append(f'| {nm} | {len(keep)} | {mr_["BRM"]:.4f} | {mr_["LE"]:.4f} | {mr_["ENET"]:.4f} | {mr_["XGB"]:.4f} | {mr_["MRNA"]:.4f} | {mr_["L2C"]:.4f} | {r2["verdict"]} | {r2["B1"]} | {r2["wins"]}/{r2["losses"]} p={r2["sign_p"]:.3f} | {r2["B4"]} |')
    can = pd.Series({t: panel[t][0] for t in tasks}); dd = (brm_s - S['LE']).groupby(can).mean(); w, l = int((dd > 0.002).sum()), int((dd < -0.002).sum())
    sp += ['', f'Cancer level (mean of BRM minus LE per cancer, {len(dd)} units): ' + ', '.join(f'{k} {v:+.3f}' for k, v in dd.items()) + f'. Wins {w}, losses {l}, sign test p = {sign_p(w, l):.3f}.', '']
    ex = [t for t in tasks if panel[t][1] == 'expression']; pa = [t for t in ex if panel[t][2]]; cl = [t for t in ex if not panel[t][2]]
    sp += ['Inside the expression class (mean regret):', '', '| Group | tasks | MRNA | LE | ENET | XGB | L2C |', '|---|---|---|---|---|---|---|']
    for nm, g in [('pathology (histology, grade, Gleason)', pa), ('mRNA cluster', cl)]: sp.append(f'| {nm} | {len(g)} | ' + ' | '.join(f'{R.loc[g, r].mean():.4f}' for r in ['MRNA', 'LE', 'ENET', 'XGB', 'L2C']) + ' |')
    out += sp + ['']
    bs = (best - S['best_simple']).mean(); out += ['## 6. Reported rows', '', f'BRM mean regret {brm_r.mean():.4f}; best_simple (inner-CV pick among the simple rows) mean regret against the five-row best {bs:.4f}; oracle 0 by definition. ' + ('best_simple is lower than BRM: inner-CV choice is enough on these tasks and the biology rule is only an explanation.' if bs < brm_r.mean() else 'BRM is not worse than best_simple.'), '']
    if a.out: open(a.out, 'w').write('\n'.join(out)); json.dump({'main': {k: v for k, v in main_rules.items() if k != 'route'}, 'brm_b': {k: v for k, v in rb.items() if k != 'route'}}, open(a.out.replace('.md', '.json'), 'w'), indent=1, default=str)
    print('\n'.join(out))


if __name__ == '__main__':
    main()
