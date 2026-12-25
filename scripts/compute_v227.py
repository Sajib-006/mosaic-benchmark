#!/usr/bin/env python3
"""v227 step 0 item 10: redo the totals of plan section 17 from the measured timing probe (docs/v227/timing/*.json).
Unit: seconds of one 16-core job (one outer fold, one label, all rows). CPU rows = M and F groups without XGB.
Step 0 timed the XGB rows on CPU only. After the A30 probe (scripts/probe_gpu_v227.py, docs/v227/timing_gpu/*.json) the XGB column holds the measured A30 seconds of one fold
(one worker on the card, no sharing), and the CPU timing of the XGB rows is kept as `xgb_cpu_upper`. TabPFN-Wide (S10) is added from its own timing. Sizes the GPU probe did not reach keep the CPU value and are listed in `gpu_missing`.
Usage: compute_v227.py ROOT"""
import sys, json
from pathlib import Path
R = Path(sys.argv[1]); T = {}
for f in sorted((R / 'docs/v227/timing').glob('*.json')):
    d = json.loads(f.read_text()); r = d['rows']; T[(d['arm'], d['size'])] = dict(cpu=r['total_M'] + r['total_F'], cpuM=r['total_M'], xgb=r['total_M_xgb'] + r['total_F_xgb'], rss=d['peak_rss_gb'])
gpu_missing, tab = [], None
for (arm, n), v in list(T.items()):
    g = R / f'docs/v227/timing_gpu/{arm}_{n}.json'; v['xgb_cpu_upper'] = v['xgb']
    if g.exists(): d = json.loads(g.read_text()); v['xgb'] = d['rows']['total_M_xgb'] + d['rows']['total_F_xgb']; v['gpu_mem_mib'] = d.get('nvidia_smi_peak_mib')
    else: gpu_missing.append(f'{arm}_{n}')
gt = R / 'docs/v227/timing_gpu/tabpfn_240.json'
if gt.exists(): d = json.loads(gt.read_text()); tab = dict(seconds=d['rows']['TABPFN_M'] + d['rows']['TABPFN'], torch_peak_alloc_gb=d.get('torch_peak_alloc_gb'), nvidia_smi_peak_mib=d.get('nvidia_smi_peak_mib'))
t = lambda arm, n, k='cpu': T[(arm, n)][k]; h = 3600.0
blocks = {}
def add(name, units, k='cpu'): blocks.setdefault(name, {'cpu': 0.0, 'xgb': 0.0}); [blocks[name].__setitem__(kk, blocks[name][kk] + sum(c * t(a, n, kk) for c, a, n in units)) for kk in ('cpu', 'xgb')]
S5 = (250, 500, 1000, 2000, 4000)
# pilot
add('P1 (8 labels, 5 folds, sizes 250x2, 1000x2, 4000x1)', [(8 * 5 * 2, 'tcga', 250), (8 * 5 * 2, 'tcga', 1000), (8 * 5, 'tcga', 4000)])
add('P2 single-cancer planted gate (56 labels, 5 folds, 100 and 240)', [(56 * 5, 'single', 100), (56 * 5, 'single', 240)])
add('P2 pooled planted gate (14 labels, 2 folds, 250 and 4000)', [(14 * 2, 'tcga', 250), (14 * 2, 'tcga', 4000)])
add('P3 shuffled labels (35 single at 240 x 5 folds, 3 pooled at 1000 x 2 folds)', [(35 * 5, 'single', 240), (3 * 2, 'tcga', 1000)])
pilot = {k: sum(b[k] for b in blocks.values()) for k in ('cpu', 'xgb')}
# main, less the pilot fits that are kept (P1 mRNA-only rows, all P2 planted fits)
main = {}
def addm(name, units, minus=()):
    main[name] = {kk: sum(c * t(a, n, kk) for c, a, n in units) - sum(c * (t(a, n, 'cpuM') if kk == 'cpu' else 0) for c, a, n in minus if True) for kk in ('cpu', 'xgb')}
real = [(17 * 5 * d, 'tcga', n) for n, d in zip(S5, (3, 3, 2, 1, 1))]
addm('real labels pooled TCGA (17 labels, 5 folds, draws 3,3,2,1,1), less P1 mRNA-only rows', real, minus=[(8 * 5 * 2, 'tcga', 250), (8 * 5 * 2, 'tcga', 1000), (8 * 5, 'tcga', 4000)])
addm('planted pooled TCGA (26 labels, 3 folds, 5 sizes), less P2 pooled', [(26 * 3, 'tcga', n) for n in S5] + [(-14 * 2, 'tcga', 250), (-14 * 2, 'tcga', 4000)])
addm('planted extra kind (6 labels, 3 folds, 5 sizes)', [(6 * 3, 'tcga', n) for n in S5])
addm('planted single-cancer (182 labels, 5 folds, 100 and 240), less P2 single', [(182 * 5, 'single', 100), (182 * 5, 'single', 240), (-56 * 5, 'single', 100), (-56 * 5, 'single', 240)])
addm('pooled CPTAC (6 real events draws 2,1,1 + 18 planted 1 draw, 5 folds, 100, 300, 800)', [(6 * 5 * 2 + 18 * 5, 'cptac', 100), (24 * 5, 'cptac', 300), (24 * 5, 'cptac', 800)])
addm('M4 shuffled labels, oracle rows, bootstrap, scoring (about one P3)', [(35 * 5, 'single', 240), (2 * 2, 'tcga', 250), (2 * 2, 'tcga', 4000), (5, 'cptac', 300)])
mt = {k: sum(b[k] for b in main.values()) for k in ('cpu', 'xgb')}
out = {'seconds_per_fold_fit': {f'{a}_{n}': v for (a, n), v in T.items()}, 'pilot_blocks_h': {k: {kk: round(vv / h, 1) for kk, vv in v.items()} for k, v in blocks.items()}, 'pilot_total_h': {k: round(v / h, 1) for k, v in pilot.items()},
       'main_blocks_h': {k: {kk: round(vv / h, 1) for kk, vv in v.items()} for k, v in main.items()}, 'main_total_h': {k: round(v / h, 1) for k, v in mt.items()},
       'full_total_h': {k: round((pilot[k] + mt[k]) / h, 1) for k in ('cpu', 'xgb')}, 'topup_k1_h': {}, 'peak_rss_gb_pooled_tcga': max(v['rss'] for (a, n), v in T.items() if a == 'tcga')}
top = [(17 * 5 * d, 'tcga', n) for n, d in zip((250, 500, 1000), (3, 3, 2))]; out['topup_k1_h'] = {k: round(sum(c * t(a, n, k) for c, a, n in top) / h, 1) for k in ('cpu', 'xgb')}
if tab: out['tabpfn_S10'] = dict(tab, labels=91, folds=3, gpu_hours=round(91 * 3 * tab['seconds'] / h, 1))
out['gpu_missing'] = gpu_missing; out['gpu_full_with_tabpfn_h'] = round(out['full_total_h']['xgb'] + (out['tabpfn_S10']['gpu_hours'] if tab else 0), 1); out['gpu_topup_total_h'] = round(out['gpu_full_with_tabpfn_h'] + out['topup_k1_h']['xgb'], 1)
out['plan_caps'] = {'cpu_node_hours': 460, 'gpu_hours': 340, 'pilot_cpu_cap': 110, 'pilot_gpu_cap': 80}
out['K5_cpu_fires'] = bool(out['full_total_h']['cpu'] > 460 or pilot['cpu'] / h > 110); out['K5_gpu_fires'] = bool(out['gpu_full_with_tabpfn_h'] > 340 or pilot['xgb'] / h > 80)
(R / 'docs/v227/compute_v227.json').write_text(json.dumps(out, indent=1)); print(json.dumps({k: out[k] for k in ('pilot_total_h', 'main_total_h', 'full_total_h', 'topup_k1_h', 'K5_cpu_fires', 'K5_gpu_fires', 'gpu_full_with_tabpfn_h', 'gpu_topup_total_h', 'gpu_missing', 'peak_rss_gb_pooled_tcga')}, indent=1))
for k, v in out['pilot_blocks_h'].items(): print('pilot ', v, k)
for k, v in out['main_blocks_h'].items(): print('main  ', v, k)
