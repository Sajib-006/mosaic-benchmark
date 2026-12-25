#!/usr/bin/env python3
"""v228 scoring, one run (docs/PREREG_v228.md sections 7 to 10). Reads prediction files only. Refuses to run unless FREEZE_v228 exists, its hash matches, the hash is in the ledger,
and every expected prediction file exists. Writes docs/v228/scores_v228.json and CSVs in figures/v228 (one CSV per panel). Usage: python3 score_v228.py"""
import sys, json, hashlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import v227_lib as L, fit_v228 as F, scorelib_v228 as S

DOC, ROOT = F.DOC, F.ROOT; FIG = ROOT / 'figures/v228'; D = S.DELTA; MODES = ('real', 'planted', 'k4'); LAYERS = ('meth', 'mirna', 'rppa')


def guard():
    f, h = DOC / 'FREEZE_v228.md', DOC / 'FREEZE_v228.hash'
    if not f.exists() or not h.exists(): sys.exit('refused: no freeze')
    val = h.read_text().split()[0]
    if hashlib.sha256(f.read_bytes()).hexdigest() != val: sys.exit('refused: freeze hash differs from the stored value')
    if val not in (DOC / 'EXPERIMENT_LEDGER.md').read_text(): sys.exit('refused: the freeze hash is not in the ledger')
    miss = S.missing_files(MODES)
    if miss: sys.exit(f'refused: {len(miss)} prediction files missing, first {miss[0]}')


def real_part(cancer):
    A = S.avg_draws(S.score_mode('real', ['MRNA', 'LE', 'INT_M', 'INT', 'LE3'], cancer)); W = S.add_gains(S.wide(A)); W['label'] = W.job.str.replace('real__', ''); res = {}
    for n in (250, 1000, 4000):
        w = W[W['size'] == n]; res[str(n)] = dict(n_cells=int(len(w)), n_cancers=int(w['cell'].nunique()), pair_B=S.tost_row(w, 'yB'), pair_A=S.tost_row(w, 'yA'),
                                                   mean_score=dict(MRNA=float(w.MRNA.mean()), LE=float(w.LE.mean()), INT_M=float(w.INT_M.mean()), INT=float(w.INT.mean())))
    sl = []
    for (job, cell), g in W.groupby(['job', 'cell']):
        g = g.sort_values('size')
        if len(g) == 3: sl.append(dict(job=job, cell=cell, slope_B=L.cell_slope(np.log2(g['size'].values), g['yB'].values), slope_A=L.cell_slope(np.log2(g['size'].values), g['yA'].values)))
    sl = pd.DataFrame(sl)
    for k in ('B', 'A'):
        mu, se, df = L.cr2_mean(sl['slope_' + k].values, sl['cell'].values); res['slope_' + k] = dict(mean=float(mu), se=float(se), df=int(df), n=int(len(sl)))
    return W, res


def planted_part(cancer):
    meta = pd.DataFrame(F.planted_meta())[['name', 'arm', 'layer', 'u', 'kind', 'draw']].rename(columns={'name': 'job', 'kind': 'pkind'})
    A = S.avg_draws(S.score_mode('planted', ['MRNA', 'LE', 'INT_M', 'INT', 'ORACLE_M', 'ORACLE_F'], cancer)); W = S.add_gains(S.wide(A)).merge(meta, on='job', how='left')
    W = S.baseline_correct(W, 'gB'); W = S.baseline_correct(W, 'gO'); W = S.baseline_correct(W, 'gA'); out = {}
    u0 = W[W.u == 0.0]; out['G1'] = dict(oracle=S.gate_g1(u0, 'gO', 1.0, True), pair_B=S.gate_g1(u0, 'gB', 1.0, True), pair_A_descriptive=S.gate_g1(u0, 'gA', 1.0, True))
    out['G2'] = S.gate_g2(W[W.u == 0.5]); out['G1_pass'] = bool(out['G1']['oracle']['pass_'] and out['G1']['pair_B']['pass_'])
    k3 = {l: S.ci90(g['gB_c'].dropna().values, g.loc[g['gB_c'].notna(), 'cell'].values) for l, g in W[W.u == 1.0].groupby('layer')}; out['K3_corrected_gain_u1'] = k3; out['K3'] = bool(not any(v['lo'] > D for v in k3.values()))
    out['u_star'] = {}
    for l in LAYERS:
        ok = bool(out['G2']['layers'].get(l, {}).get('pass_', False)); us = S.u_star(W, l); bs = S.boot_u_star(W, l); orc = S.u_star(W, l, 'gO_c'); pa = S.u_star(W, l, 'gA_c')
        out['u_star'][l] = dict(measurable=ok, given=bool(ok and out['G1_pass']), pair_B=us, boot90=bs, oracle=orc, pair_A_descriptive=pa, dense=S.u_star(W, l, kinds=['dense']), sparse=S.u_star(W, l, kinds=['sparse']))
    cur = W[W.u.notna()].groupby(['layer', 'u'])[['gB', 'gB_c', 'gA', 'gO', 'gO_c']].mean().reset_index(); return W, out, cur


def k4_part(cancer):
    Rw = ['MRNA', 'ENET_M', 'L2C_M', 'XGB_M', 'LE', 'late_stack', 'ENET', 'L2C', 'XGB', 'INT_M', 'INT']; k = S.k4_pooled(S.score_mode('k4', Rw, cancer)); return dict(pooled=k, K4=bool(any(v['outside'] for v in k.values())))


if __name__ == '__main__':
    guard(); FIG.mkdir(parents=True, exist_ok=True); cancer = np.load(F.PD7 / 'cancer.npy')
    Wr, r1 = real_part(cancer); Wp, r2, cur = planted_part(cancer); r4 = k4_part(cancer); k6 = json.loads((DOC / 'v228/k6_tcga_v228.json').read_text())['summary']; cpu, gpu = S.sum_seconds(MODES)
    r5 = dict(cpu_node_hours_new_and_reused=cpu, gpu_hours=gpu, K5=bool(cpu > 100 or gpu > 110), caps=dict(cpu=100, gpu=110))
    Wr.to_csv(FIG / 'real_per_cell.csv', index=False); Wp.to_csv(FIG / 'planted_per_unit.csv', index=False); cur.to_csv(FIG / 'planted_gain_by_u.csv', index=False)
    pd.DataFrame([dict(size=n, **{k: v for k, v in r1[n]['pair_B'].items() if k != 'word'}, word=r1[n]['pair_B']['word']) for n in ('250', '1000', '4000')]).to_csv(FIG / 'real_tost_pair_B.csv', index=False)
    pd.DataFrame([dict(layer=l, **{k: v for k, v in r2['u_star'][l]['pair_B'].items() if k not in ('us', 'ms')}, lo=r2['u_star'][l]['boot90']['lo'], hi=r2['u_star'][l]['boot90']['hi'], measurable=r2['u_star'][l]['measurable'], given=r2['u_star'][l]['given']) for l in LAYERS]).to_csv(FIG / 'u_star.csv', index=False)
    gates = dict(G1=r2['G1_pass'], G2_layers={l: r2['G2']['layers'][l]['pass_'] for l in r2['G2']['layers']}, K3_fires=r2['K3'], K4_fires=r4['K4'], K5_fires=r5['K5'], K6_fires=bool(k6['K6_fires']))
    stop = bool(gates['K4_fires'] or gates['K5_fires'] or gates['K6_fires']); g2_fail = sum(not v for v in gates['G2_layers'].values())
    gates_ok = bool(not stop and gates['G1'] and g2_fail < 2 and not gates['K3_fires']); tie = r1['4000']['pair_B']['word']
    if stop: verdict = 'NO CLAIM (K4, K5 or K6 fired)'
    elif not gates['G1']: verdict = 'NO CLAIM (G1 failed)'
    elif g2_fail >= 2: verdict = 'NO CLAIM (G2 failed for two or more layers)'
    elif gates['K3_fires']: verdict = f'EMPTY FRONTIER (K3 fired). Real labels at 4,000: {tie}'
    else: verdict = f'READABLE FRONTIER. Real labels at 4,000: {tie}'
    out = dict(real=r1, planted=r2, k4=r4, K6=k6, K5=r5, gates=gates, gates_ok=gates_ok, pair_B_tie_word_4000=tie, verdict=verdict)
    (DOC / 'v228/scores_v228.json').write_text(json.dumps(out, indent=1, default=str)); print(json.dumps(dict(gates=gates, tie=tie, verdict=verdict), indent=1))
