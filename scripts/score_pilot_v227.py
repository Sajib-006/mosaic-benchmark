#!/usr/bin/env python3
"""v227 pilot scoring (docs/PREREG_v227.md section 11): K1 (power from the noise of the shuffled-layer fits), K2 (gates G1 and G2), K3 (empty frontier), K4 (shuffled labels), K5 (compute).
One run. Reads prediction files only. It never scores a fused row with real layers on a real label (those rows are not fitted in the pilot).
Refuses to run unless the pilot freeze exists, its hash matches, the hash is in the ledger, and every expected prediction file exists.
Writes docs/v227/pilot_scores_v227.json and CSVs in figures/v227_pilot. Usage: python3 score_pilot_v227.py"""
import sys, json, hashlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import v227_lib as L, fit_v227 as F, scorelib_v227 as S
import power_k1_v227 as PK

DOC, ROOT = F.DOC, F.ROOT; FIG = ROOT / 'figures/v227_pilot'; PMODES = ('p1', 'p2s', 'p2p', 'p3s', 'p3p'); D = S.DELTA


def guard():
    f, h = DOC / 'FREEZE_v227_pilot.md', DOC / 'FREEZE_v227_pilot.hash'
    if not f.exists() or not h.exists(): sys.exit('refused: no pilot freeze')
    val = h.read_text().split()[0]
    if hashlib.sha256(f.read_bytes()).hexdigest() != val: sys.exit('refused: freeze hash differs from the stored value')
    if val not in (DOC / 'EXPERIMENT_LEDGER.md').read_text(): sys.exit('refused: the freeze hash is not in the ledger')
    miss = S.missing_files(PMODES)
    if miss: sys.exit(f'refused: {len(miss)} prediction files missing, first {miss[0]}')


def meta_table():
    m = pd.DataFrame(F._planted_meta('tcga'))[['name', 'arm', 'layer', 'u', 'kind', 'draw', 'cancer']].rename(columns={'name': 'job', 'kind': 'pkind'}); return m


def p1(cancer):
    S1 = S.score_mode('p1', ['MRNA', 'LE', 'INT_M', 'INT'], cancer); A = S.avg_draws(S1); W = S.add_gains(S.wide(A)); W['label'] = W.job.str.replace('real__', '')
    cnt = PK.cells_per_cancer(ROOT); g_full = PK.clusters(cnt); res = {}
    # draw noise per cell: SD of the single-draw log ratios at sizes with 2 draws
    pd1 = S1.pivot_table(index=['job', 'size', 'cell', 'draw'], columns='row', values='s').reset_index(); pd1['yA'] = np.log(pd1.MRNA / pd1.LE); pd1['yB'] = np.log(pd1.INT_M / pd1.INT)
    for pair, col in (('A', 'yA'), ('B', 'yB')):
        w4 = W[W['size'] == 4000]; sdc, sdk = S.variance_components(w4[col].values, w4['cell'].values)
        sl = []
        for (job, cell), g in W.groupby(['job', 'cell']):
            g = g.sort_values('size')
            if len(g) == 3: sl.append(dict(job=job, cell=cell, slope=L.cell_slope(np.log2(g['size'].values), g[col].values)))
        sl = pd.DataFrame(sl); ssd, ssk = S.variance_components(sl.slope.values, sl.cell.values)
        dd = pd1[pd1['size'].isin([250, 1000])].groupby(['job', 'size', 'cell'])[col].agg(['std']).dropna(); draw_sd = float(np.sqrt((dd['std'] ** 2).mean()))
        res[pair] = dict(cell_sd_4000=sdc, cancer_sd_4000=sdk, slope_cell_sd=ssd, slope_cancer_sd=ssk, draw_sd_single_draw=draw_sd, mean_y_by_size={int(n): float(W[W['size'] == n][col].mean()) for n in (250, 1000, 4000)},
                         n_cells=int(len(w4)), n_cancers=int(w4['cell'].nunique()), power_tie_at_4000=PK.power_tie(sdc, sdk, g_full), power_flat=PK.power_flat(ssd, ssk, g_full))
    res['K1'] = bool(min(res['A']['power_tie_at_4000'], res['A']['power_flat']) < 0.80)
    res['pair_B_gets_verdict_word'] = bool(min(res['B']['power_tie_at_4000'], res['B']['power_flat']) >= 0.80)
    res['note'] = 'K1 reads pair A only. Top-up (twice the draws at 250, 500 and 1,000) is decided in Freeze 2 if K1 fires. Real cell structure: %d cells in %d cancer types.' % (len(g_full), len(cnt))
    return W, res


def p2(cancer, meta):
    rows = ['MRNA', 'LE', 'INT_M', 'INT', 'ORACLE_M', 'ORACLE_F']; out = {}; tabs = []
    for mode in ('p2s', 'p2p'):
        A = S.avg_draws(S.score_mode(mode, rows, cancer)); W = S.add_gains(S.wide(A)).merge(meta, on='job', how='left'); W['arm_mode'] = mode; tabs.append(W)
    W = pd.concat(tabs, ignore_index=True); gates = {'G1': {}, 'G2': {}}; k2 = False
    for (mode, n), g in W.groupby(['arm_mode', 'size']):
        u0 = g[g.u == 0.0]; u5 = g[(g.u == 0.5)]
        g1 = dict(oracle=S.gate_g1(u0, 'gO', 0.10, False), pair_A=S.gate_g1(u0, 'gA', 0.20, True), pair_B=S.gate_g1(u0, 'gB', 0.20, True)); g2 = S.gate_g2(u5)
        gates['G1'][f'{mode}@{n}'] = g1; gates['G2'][f'{mode}@{n}'] = g2
        k2 |= (not all(v['pass_'] for v in g1.values())) or g2['n_fail'] >= 2
    out['gates'] = gates; out['K2'] = bool(k2)
    pp = W[(W.arm_mode == 'p2p') & (W['size'] == 4000) & (W.u == 1.0)]; k3 = {}
    for pair in ('A', 'B'): k3[pair] = {l: S.ci90(g['g' + pair].values, g['cell'].values) for l, g in pp.groupby('layer')}
    anyB = any(v['lo'] > D for v in k3['B'].values()); anyA = any(v['lo'] > D for v in k3['A'].values()); out['K3_gain_at_4000_u1'] = k3; out['K3'] = bool(not anyA and not anyB)
    # H1b power from the unit SD (6 labels per cancer and layer, 7 cancers, true gain 0.005)
    import power_v227_plan as PP
    h1b = {}
    for n in (100, 240):
        for l, g in W[(W.arm_mode == 'p2s') & (W['size'] == n) & (W.u == 0.5)].groupby('layer'):
            sd, tau = S.variance_components(g['gB'].values, g['cell'].values); h1b[f'{l}@{n}'] = dict(unit_sd=sd, cancer_sd=tau, power=float(PP.upper_below(0.005, sd, tau, np.repeat(np.arange(7), 6), D)))
    out['H1b_power'] = h1b; out['H1b_descriptive'] = bool(min(v['power'] for v in h1b.values()) < 0.80)
    tab = W[W.u.notna()].groupby(['arm_mode', 'size', 'layer', 'u', 'pkind'])[['gA', 'gB', 'gO']].mean().reset_index()
    return W, out, tab


def p3(cancer):
    Rw = ['MRNA', 'ENET_M', 'L2C_M', 'XGB_M', 'LE', 'late_stack', 'ENET', 'L2C', 'XGB', 'INT_M', 'INT']
    s1 = S.score_mode('p3s', Rw, cancer); s2 = S.score_mode('p3p', Rw, cancer); a, b = S.k4_single(s1), S.k4_pooled(s2)
    return dict(single=a, pooled=b, K4=bool(any(v['outside'] for v in a.values()) or any(v['outside'] for v in b.values())))


if __name__ == '__main__':
    guard(); FIG.mkdir(parents=True, exist_ok=True); cancer = np.load(F.PD / 'cancer.npy'); meta = meta_table()
    W1, r1 = p1(cancer); W2, r2, tab = p2(cancer, meta); r3 = p3(cancer); cpu, gpu = S.sum_seconds(PMODES)
    r5 = dict(cpu_node_hours=cpu, gpu_hours_sum_of_fits=gpu, K5=bool(cpu > 110 or gpu > 80), caps=dict(cpu=110, gpu=80))
    W1.to_csv(FIG / 'p1_per_cell.csv', index=False); W2.to_csv(FIG / 'p2_per_unit.csv', index=False); tab.to_csv(FIG / 'p2_gain_by_u.csv', index=False)
    fired = {k: bool(v) for k, v in dict(K1=r1['K1'], K2=r2['K2'], K3=r2['K3'], K4=r3['K4'], K5=r5['K5']).items()}
    out = dict(P1=r1, P2=r2, P3=r3, K5=r5, fired=fired, verdict='KILL' if any(fired.values()) else 'GO', note='K0 and K6 were checked in step 0 and the A1 rerun.')
    (DOC / 'v227/pilot_scores_v227.json').write_text(json.dumps(out, indent=1, default=str)); print(json.dumps(dict(fired=fired, verdict=out['verdict']), indent=1))
