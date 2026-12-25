#!/usr/bin/env python3
"""v217 Amendment 1 fill (prereg 9.4). Pure logic. Start from the 18 kept tasks of task_list_v217.json (unchanged), walk E12..E16 then X13..X17 once.
Usage: fill_v217_a1.py docs/mech_v217   -> task_list_v217_a1.json"""
import json, sys
from pathlib import Path
D = Path(sys.argv[1]); base = json.loads((D / 'task_list_v217.json').read_text()); new = {r['task']: r for r in json.loads((D / 'label_check_v217_a1.json').read_text())}; ov = json.loads((D / 'overlap_v217_a1.json').read_text())
ORDER = ['r_blca_hyper', 'r_blca_hypo', 'r_hnsc_nsd1', 'r_stad_mlh1', 'r_ucec_mlh1', 'r_blca_mrna17', 'r_pcpg_hist', 'r_ucec_mrna', 'r_ucec_grade', 'r_stad_grade']
V = {}
for o in ov:
    for a, b in ((o['a'], o['b']), (o['b'], o['a'])): V.setdefault(a, {})[b] = (o['V'], o['V_nocorr'])
kept = list(base['kept']); log = []; pc, pcl = {}, {}
for k in kept: pc[k['cancer']] = pc.get(k['cancer'], 0) + 1; pcl[(k['cancer'], k['class'])] = pcl.get((k['cancer'], k['class']), 0) + 1
cnt = lambda c: sum(1 for k in kept if k['class'] == c)
for t in ORDER:
    r = new[t]; why = None; names = [k['task'] for k in kept]
    if cnt(r['class']) >= 10: why = 'class already has 10'
    elif not r['size_ok']: why = f"size: n {r['n_final']}, classes {r['k_final']}"
    elif r['tier'] == 'none': why = f"coverage {r['coverage']} below 0.65"
    elif pc.get(r['cancer'], 0) >= 3: why = 'cap: 3 tasks in this cancer'
    elif pcl.get((r['cancer'], r['class']), 0) >= 2: why = 'cap: 2 tasks of this class in this cancer'
    else:
        vm, vw = 0.0, None
        for b, (v1, v0) in V.get(t, {}).items():
            if v1 is None or (b.startswith('r_') and b not in names): continue
            if v1 > vm: vm, vw = v1, b
        r['max_V'], r['max_V_with'] = vm, vw
        if vm >= 0.5: why = f'overlap: V {vm} with {vw}'
    if why is None:
        kept.append(r); pc[r['cancer']] = pc.get(r['cancer'], 0) + 1; pcl[(r['cancer'], r['class'])] = pcl.get((r['cancer'], r['class']), 0) + 1
        log.append(f"KEEP {r['class']:11s} {t:15s} tier {r['tier']} n {r['n_final']} k {r['k_final']} cov {r['coverage']} maxV {r.get('max_V')} ({r.get('max_V_with')})")
    else: log.append(f"DROP {r['class']:11s} {t:15s} tier {r['tier']} {why}")
c = {x: cnt(x) for x in ['driver', 'epigenetic', 'expression']}; ok = len(kept) >= 20 and min(c.values()) >= 4
for k in kept: k.setdefault('circular', False)
res = {'kept': kept, 'counts': c, 'total': len(kept), 'testable': ok, 'log': log, 'cancers': sorted({k['cancer'] for k in kept}), 'tierB': [k['task'] for k in kept if k['tier'] == 'B']}
(D / 'task_list_v217_a1.json').write_text(json.dumps(res, indent=1)); print('\n'.join(log)); print(c, 'total', len(kept), 'testable', ok, 'tierB', res['tierB'])
