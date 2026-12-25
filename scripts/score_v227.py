#!/usr/bin/env python3
"""v227 one scoring run (docs/PREREG_v227.md sections 7 to 10 and 12). Reads prediction files only. Nothing is fit here and nothing is fit again after this runs (M1).
Refuses to run unless docs/FREEZE_v227.md exists, its sha256 equals docs/FREEZE_v227.hash, that hash is written in docs/EXPERIMENT_LEDGER.md, and every prediction file of the modes in the freeze exists (M5 is
handled by rerunning a failed fit with the same settings before this script, so a missing file stops the run). The modes are those named on the line `SCORE_MODES: a,b,c` of the freeze (default all).
Writes docs/v227/result_scores_v227.json and the CSV of each figure panel in figures/v227. Usage: python3 score_v227.py
Secondary endpoints computed here: S1 (margin 0.93), S2 (LE3 for LE), S3 (MRNA / INT), S10 (TabPFN-Wide), S11 (kinds apart), S13 (CPTAC), S14 (per-cell table). The rest (S4 to S9, S12, S15) are descriptive
and are written as a separate reading after this run; they never change a verdict."""
import sys, json, hashlib, re
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats
sys.path.insert(0, str(Path(__file__).parent))
import v227_lib as L, fit_v227 as F, scorelib_v227 as S

DOC, ROOT = F.DOC, F.ROOT; FIG = ROOT / 'figures/v227'; D, DS = S.DELTA, S.DELTA / 4
DEFAULT_MODES = ('main_real', 'main_planted_pooled', 'main_planted_single', 'tabpfn', 'cptac_real', 'cptac_planted', 'm4p', 'p3s')
SIZES = (250, 500, 1000, 2000, 4000); US = (0.25, 0.5, 0.75, 1.0); LAYERS = ('meth', 'mirna', 'rppa'); CLAYERS = ('prot', 'phos')


def modes_of(txt):
    m = re.search(r'^SCORE_MODES:\s*(.+)$', txt, re.M); return tuple(x.strip() for x in m.group(1).split(',')) if m else DEFAULT_MODES


def guard():
    f, h = DOC / 'FREEZE_v227.md', DOC / 'FREEZE_v227.hash'
    if not f.exists() or not h.exists(): sys.exit('refused: no Freeze 2')
    val = h.read_text().split()[0]
    if hashlib.sha256(f.read_bytes()).hexdigest() != val: sys.exit('refused: freeze hash differs from the stored value')
    if val not in (DOC / 'EXPERIMENT_LEDGER.md').read_text(): sys.exit('refused: the Freeze 2 hash is not in the ledger (M1)')
    modes = modes_of(f.read_text()); miss = S.missing_files(modes)
    if miss: sys.exit(f'refused: {len(miss)} prediction files missing, first {miss[0]}')
    return modes


# ---------------------------------------------------------------- H2
def tost_flat(beta, se, df, margin=DS):
    if df < 1 or se == 0: return float('nan')
    return float(max(stats.t.sf((beta + margin) / se, df), stats.t.cdf((beta - margin) / se, df)))


def h2_pair(W, col, margin=D):
    """W: one row per (label, cancer) cell and size, with the log ratio in `col`. Level at each size, slope per doubling over the sizes present in every cell, tests and the size rule."""
    out = {'levels': {}}; sizes = sorted(W['size'].unique())
    for n in sizes:
        g = W[W['size'] == n]; t = L.tost(g[col].values, g['cell'].values, margin); out['levels'][int(n)] = dict(ratio=t['ratio'], lo90=t.get('lo90'), hi90=t.get('hi90'), p_tie=t['p'], n_cells=int(len(g)), n_clusters=int(g['cell'].nunique()))
    piv = W.pivot_table(index=['job', 'cell'], columns='size', values=col).dropna().reset_index(); log2n = np.log2(np.array(sizes, float))
    sl = np.array([L.cell_slope(log2n, r[sizes].values.astype(float)) for _, r in piv.iterrows()]); beta, se, df = L.slope_cr2(sl, piv['cell'].values); q = stats.t.ppf(0.95, df) if df >= 1 else float('nan')
    out['slope'] = dict(beta=float(beta), se=float(se), df=int(df), lo90=float(beta - q * se), hi90=float(beta + q * se), pct_per_doubling=float(100 * (np.exp(beta) - 1)), p_flat=tost_flat(beta, se, df), n_cells=int(len(piv)))
    last = out['levels'][int(sizes[-1])]; out['flat'] = bool(out['slope']['p_flat'] <= 0.05); out['falls'] = bool(out['slope']['hi90'] < 0); out['tie_at_max'] = bool(last['p_tie'] <= 0.05); out['ahead_at_max'] = bool(last['hi90'] is not None and last['hi90'] < 1.0)
    # size rule: the size where the line of the mean log ratio reaches minus delta, 90 percent interval from 2,000 resamples of cancer types
    m = np.array([W[W['size'] == n][col].mean() for n in sizes]); b, a = np.polyfit(log2n, m, 1)
    def n_star(a, b): return float(2 ** ((-margin - a) / b)) if b < 0 else float('inf')
    clusters = np.array(sorted(W['cell'].unique())); rng = np.random.RandomState(2027); ns = []
    sums = {c: np.array([W[(W['size'] == n) & (W['cell'] == c)][col].sum() for n in sizes]) for c in clusters}; cnt = {c: np.array([(W[(W['size'] == n) & (W['cell'] == c)]).shape[0] for n in sizes], float) for c in clusters}
    for _ in range(2000):
        pick = clusters[rng.randint(0, len(clusters), len(clusters))]; mm = sum(sums[c] for c in pick) / np.maximum(sum(cnt[c] for c in pick), 1); bb, aa = np.polyfit(log2n, mm, 1); ns.append(n_star(aa, bb))
    ns = np.array(ns); out['size_rule'] = dict(n_star=n_star(a, b), lo90=float(np.percentile(ns, 5)), hi90=float(np.percentile(ns, 95)), extrapolated=bool(n_star(a, b) > sizes[-1]), above_16000=bool(n_star(a, b) > 16000))
    return out


def verdict(h, any_layer_u_star):
    """Section 9, checked in this order."""
    if h['falls'] and h['ahead_at_max']: return 'SIZE RULE'
    if h['flat'] and h['ahead_at_max']: return 'FUSION AHEAD FLAT'
    if h['flat'] and h['tie_at_max'] and any_layer_u_star: return 'FLAT TIE'
    if h['flat'] and h['tie_at_max']: return 'FLAT TIE UNREAD'
    if h['falls'] and h['tie_at_max']: return 'CATCH-UP'
    return 'NOT SETTLED'


# ---------------------------------------------------------------- H1
def planted_units(mode, rows, groups_arr, meta, jobs_filter=None):
    A = S.avg_draws(S.score_mode(mode, rows, groups_arr, jobs_filter)); return S.add_gains(S.wide(A)).merge(meta, on='job', how='left')


def m_table(W, layers, us, sizes, gcol):
    t = []
    for l in layers:
        for n in sizes:
            for u in us:
                g = W[(W.layer == l) & (W['size'] == n) & (W.u == u)]
                if len(g) < 2: continue
                c = S.ci90(g[gcol].values, g['cell'].values); t.append(dict(layer=l, size=int(n), u=u, col=gcol, m=c['mu'], lo90=c['lo'], hi90=c['hi'], n_units=c['n'], n_clusters=int(g['cell'].nunique())))
    return pd.DataFrame(t)


def u_star(W, layer, n, gcol, us=US, B=2000):
    g = W[(W.layer == layer) & (W['size'] == n) & (W.u.isin(us))];
    if g.u.nunique() < len(us): return dict(u_star=None, flag='missing u')
    ms = [g[g.u == u][gcol].mean() for u in us]; u, flag = S.crossing(us, ms, D); rng = np.random.RandomState(2027); cl = np.array(sorted(g['cell'].unique())); bs = []
    for _ in range(B):
        pick = cl[rng.randint(0, len(cl), len(cl))]; mm = []
        for uu in us:
            gu = g[g.u == uu]; v = np.concatenate([gu[gu['cell'] == c][gcol].values for c in pick if (gu['cell'] == c).any()]); mm.append(v.mean() if len(v) else np.nan)
        bs.append(S.crossing(us, mm, D)[0] if not np.isnan(mm).any() else None)
    ok = [x for x in bs if x is not None]; share_nr = 1 - len(ok) / B
    return dict(u_star=u, flag=flag, lo90=float(np.percentile(ok, 5)) if ok else None, hi90=float(np.percentile(ok, 95)) if ok else None, share_resamples_not_reached=float(share_nr))


def gates_arm(W, key_cols, sizes, u0_labels=True):
    out = {'G1': {}, 'G2': {}}
    for n in sizes:
        g = W[W['size'] == n]; u0 = g[g.u == 0.0]; u5 = g[g.u == 0.5]
        if len(u0): out['G1'][int(n)] = dict(oracle=S.gate_g1(u0, 'gO', 0.10, False), pair_A=S.gate_g1(u0, 'gA', 0.20, True), pair_B=S.gate_g1(u0, 'gB', 0.20, True))
        if len(u5): out['G2'][int(n)] = S.gate_g2(u5)
    return out


def h1a(W, layers, gcol='gB'):
    """Per layer, pooled arm: slope of the gain at u = 0.5 on log2(n), CR2 by cancer type, Holm over the layers (one-sided)."""
    res, ps = {}, []
    for l in layers:
        g = W[(W.layer == l) & (W.u == 0.5)]; sizes = sorted(g['size'].unique()); piv = g.pivot_table(index=['job', 'cell'], columns='size', values=gcol).dropna().reset_index(); l2 = np.log2(np.array(sizes, float))
        sl = np.array([L.cell_slope(l2, r[sizes].values.astype(float)) for _, r in piv.iterrows()]); b, se, df = L.slope_cr2(sl, piv['cell'].values); p = S.p_upper(b, se, df); ps.append(p)
        res[l] = dict(beta=float(b), se=float(se), df=int(df), p_upper=p, n_units=int(len(piv)))
    for l, r in zip(layers, S.holm(ps)): res[l]['holm_reject'] = bool(r)
    return res


def h1b(Wsingle, layers, sizes=(100, 240), gcol='gB'):
    res = {}
    for l in layers:
        for n in sizes:
            g = Wsingle[(Wsingle.layer == l) & (Wsingle['size'] == n) & (Wsingle.u == 0.5)]
            if len(g) < 2: continue
            c = S.ci90(g[gcol].values, g['cell'].values); res[f'{l}@{n}'] = dict(m=c['mu'], lo90=c['lo'], hi90=c['hi'], n_units=c['n'], holds=bool(c['hi'] < D), reverse=bool(c['lo'] > D))
    res['every_layer_holds'] = bool(all(v['holds'] for k, v in res.items() if isinstance(v, dict)) and len(res) == len(layers) * len(sizes)); return res


# ---------------------------------------------------------------- driver
def main():
    modes = guard(); FIG.mkdir(parents=True, exist_ok=True); cancer = np.load(F.PD / 'cancer.npy'); cohort = np.load(F.PD / 'cptac_cohort.npy'); out = {'modes': modes}
    meta = pd.DataFrame(F._planted_meta('tcga'))[['name', 'arm', 'layer', 'u', 'kind', 'draw']].rename(columns={'name': 'job', 'kind': 'pkind'})
    cmeta = pd.DataFrame(F._planted_meta('cptac'))[['name', 'arm', 'layer', 'u', 'kind', 'draw']].rename(columns={'name': 'job', 'kind': 'pkind'})
    # --- H2, pooled TCGA real labels
    if 'main_real' in modes:
        A = S.avg_draws(S.score_mode('main_real', ['MRNA', 'LE', 'INT_M', 'INT', 'LE3', 'ENET', 'L2C', 'XGB', 'late_stack', 'ENET_M', 'L2C_M', 'XGB_M'], cancer)); W = S.add_gains(S.wide(A)); out['H2'] = {}
        # H1 inputs come first so that the verdict can read u* at 4,000
        W.to_csv(FIG / 'panel_d_real_per_cell.csv', index=False)
    # --- planted arms
    Wp = Ws = None
    if 'main_planted_pooled' in modes:
        Wp = planted_units('main_planted_pooled', ['MRNA', 'LE', 'INT_M', 'INT', 'ORACLE_M', 'ORACLE_F'], cancer, meta); Wp.to_csv(FIG / 'panel_b_planted_pooled_per_unit.csv', index=False)
        Wmain = Wp[Wp.arm == 'pooled']; out['pooled'] = dict(gates=gates_arm(Wmain, None, SIZES), H1a=h1a(Wmain[Wmain.pkind.isin(['dense', 'sparse'])], LAYERS))
        m = pd.concat([m_table(Wmain[Wmain.pkind.isin(['dense', 'sparse'])], LAYERS, US, SIZES, c) for c in ('gB', 'gA', 'gO')]); m.to_csv(FIG / 'panel_b_gain_by_u.csv', index=False)
        ustar = {}
        for l in LAYERS:
            for n in SIZES:
                for c in ('gB', 'gA', 'gO'): ustar[f'{l}@{n}@{c}'] = u_star(Wmain[Wmain.pkind.isin(['dense', 'sparse'])], l, n, c)
        out['pooled']['u_star'] = ustar
        pd.DataFrame([dict(key=k, **v) for k, v in ustar.items()]).to_csv(FIG / 'panel_c_frontier.csv', index=False)
        ex = Wp[Wp.arm == 'pooled_extra']; out['pooled']['S11_kinds'] = {f'{k}': m_table(Wp[(Wp.arm.isin(['pooled', 'pooled_extra'])) & (Wp.pkind == k)], LAYERS, (0.5, 1.0), SIZES, 'gB').to_dict('records') for k in ('dense', 'sparse', 'dense_per_cancer')}
    if 'main_planted_single' in modes:
        Ws = planted_units('main_planted_single', ['MRNA', 'LE', 'INT_M', 'INT', 'ORACLE_M', 'ORACLE_F'], cancer, meta); Ws.to_csv(FIG / 'panel_c_planted_single_per_unit.csv', index=False)
        out['single'] = dict(gates=gates_arm(Ws, None, (100, 240)), H1b_pair_B=h1b(Ws, LAYERS), H1b_pair_A=h1b(Ws, LAYERS, gcol='gA'), m_by_u=pd.concat([m_table(Ws, LAYERS, (0.5, 1.0), (100, 240), c) for c in ('gB', 'gA', 'gO')]).to_dict('records'))
    # --- verdict words
    if 'main_real' in modes:
        pooled_ok = False; layer_u = {}
        if Wp is not None:
            g1 = out['pooled']['gates']['G1'].get(4000); g2 = out['pooled']['gates']['G2'].get(4000)
            gate1 = bool(g1 and all(v['pass_'] for v in g1.values()))
            for l in LAYERS: layer_u[l] = bool(gate1 and g2 and g2['layers'].get(l, {}).get('pass_') and out['pooled']['u_star'][f'{l}@4000@gB']['u_star'] is not None)
            pooled_ok = any(layer_u.values())
        for pair, col in (('A', 'yA'), ('B', 'yB')):
            h = h2_pair(W.dropna(subset=[col]), col); h['verdict'] = verdict(h, pooled_ok); h['layers_with_u_star_at_4000'] = layer_u; out['H2'][pair] = h
        for nm, col in (('S2_LE3', 'yA3'), ('S3_MRNA_over_INT', 'yS3')):
            if col in W: out['H2'][nm] = h2_pair(W.dropna(subset=[col]), col)
        out['H2']['S1_margin_0.93'] = {pair: {int(n): L.tost(W[W['size'] == n][col].dropna().values, W[(W['size'] == n) & W[col].notna()]['cell'].values, float(np.log(1 / 0.93)))['p'] for n in SIZES} for pair, col in (('A', 'yA'), ('B', 'yB'))}
        rows = []
        for pair, col in (('A', 'yA'), ('B', 'yB')):
            for n in SIZES:
                for _, r in W[W['size'] == n].iterrows(): rows.append(dict(pair=pair, job=r['job'], cell=r['cell'], size=n, y=r[col]))
        pd.DataFrame(rows).to_csv(FIG / 'panel_e_slopes_per_cell.csv', index=False)
    # --- TabPFN-Wide (S10)
    if 'tabpfn' in modes:
        T = planted_units('tabpfn', ['TABPFN_M', 'TABPFN'], cancer, meta); T['g'] = np.log(T['TABPFN'] / T['TABPFN_M']); out['S10_tabpfn'] = T.groupby(['layer', 'u'])['g'].mean().reset_index().to_dict('records')
    # --- CPTAC (S13)
    if 'cptac_planted' in modes:
        Wc = planted_units('cptac_planted', ['MRNA', 'LE', 'INT_M', 'INT', 'ORACLE_M', 'ORACLE_F'], cohort, cmeta); Wc.to_csv(FIG / 'panel_f_cptac_planted.csv', index=False)
        out['cptac_planted'] = dict(gates=gates_arm(Wc, None, (100, 300, 800)), m_by_u=pd.concat([m_table(Wc, CLAYERS, (0.5, 1.0), (100, 300, 800), c) for c in ('gB', 'gO')]).to_dict('records'))
    if 'cptac_real' in modes:
        Rc = S.add_gains(S.wide(S.avg_draws(S.score_mode('cptac_real', ['MRNA', 'LE', 'INT_M', 'INT'], cohort)))); Rc.to_csv(FIG / 'panel_f_cptac_real.csv', index=False); nc, ncoh = int(Rc[Rc['size'] == 800].shape[0]), int(Rc['cell'].nunique())
        out['cptac_real'] = {pair: h2_pair(Rc.dropna(subset=[col]), col) for pair, col in (('A', 'yA'), ('B', 'yB'))}; out['cptac_real']['cells_at_800'] = nc; out['cptac_real']['cohorts'] = ncoh; out['cptac_real']['verdict_word_allowed'] = bool(nc >= 15 and ncoh >= 6)
    # --- M4 shuffled labels
    Rw = ['MRNA', 'ENET_M', 'L2C_M', 'XGB_M', 'LE', 'late_stack', 'ENET', 'L2C', 'XGB', 'INT_M', 'INT']
    if 'p3s' in modes: out['M4_single'] = S.k4_single(S.score_mode('p3s', Rw, cancer))
    if 'm4p' in modes: out['M4_pooled'] = S.k4_pooled(S.score_mode('m4p', Rw, cancer))
    out['M4_outside'] = bool(any(v['outside'] for k in ('M4_single', 'M4_pooled') for v in out.get(k, {}).values()))
    (DOC / 'v227/result_scores_v227.json').write_text(json.dumps(out, indent=1, default=str)); print(json.dumps({k: (v.get('verdict') if isinstance(v, dict) and 'verdict' in v else '') for k, v in out.get('H2', {}).items() if k in ('A', 'B')}), 'M4 outside:', out['M4_outside'])


if __name__ == '__main__': main()
