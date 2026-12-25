#!/usr/bin/env python3
"""v217: apply the fill rule (docs/PREREG_v217_mechanism_panel.md section 1.5) to the label-only check output. Pure logic, no data read.
Inputs: docs/mech_v217/label_check_v217.json, docs/mech_v217/overlap_v217.json. Output: docs/mech_v217/task_list_v217.json (and a printed log).
Walk order: classes driver, epigenetic, expression. Inside a class: tier A before tier B, main rows before reserves, then document order.
Keep a task if: size (n >= 150, >= 2 classes after the drop of classes under 25 patients), tier A (coverage >= 0.90) or tier B (0.65 to 0.90, only while the class has fewer than 10 kept),
at most 3 tasks per cancer and 2 per class per cancer, Cramer V below 0.5 with every earlier-set label (at least 50 shared patients) and with every task already kept in the same cancer.
A class stops at 10. No candidate is added."""
import json, sys
from pathlib import Path
D = Path(sys.argv[1] if len(sys.argv) > 1 else '.')
rows = json.loads((D / 'label_check_v217.json').read_text()); ov = json.loads((D / 'overlap_v217.json').read_text())
CIRC = lambda n: n.endswith('_meth') or n.endswith('_mrna') or n in ('r_stad_cimp', 'r_thca_braf')
V = {}
for o in ov:
    for a, b in ((o['a'], o['b']), (o['b'], o['a'])): V.setdefault(a, {})[b] = (o['V'], o['V_nocorr'], o['n_shared'])
doc = {r['task']: i for i, r in enumerate(rows)}; kept, log = [], []
percancer, percls = {}, {}
for cls in ['driver', 'epigenetic', 'expression']:
    cand = sorted([r for r in rows if r['class'] == cls], key=lambda r: ({'A': 0, 'B': 1, 'none': 2}[r['tier']], 0 if r['kind'] == 'main' else 1, doc[r['task']]))
    nk = 0
    for r in cand:
        t = r['task']; why = None
        if nk >= 10: why = 'class already has 10'
        elif not r['size_ok']: why = f"size: n {r['n_final']}, classes {r['k_final']}"
        elif r['tier'] == 'none': why = f"coverage {r['coverage']} below 0.65"
        elif percancer.get(r['cancer'], 0) >= 3: why = 'cap: 3 tasks in this cancer'
        elif percls.get((r['cancer'], cls), 0) >= 2: why = 'cap: 2 tasks of this class in this cancer'
        else:
            vmax, vwith, vnc = 0.0, None, 0.0
            for b, (v1, v0, n) in V.get(t, {}).items():
                if v1 is None: continue
                if b.startswith('r_') and b not in [k['task'] for k in kept]: continue   # a candidate not kept does not count
                if v1 > vmax: vmax, vwith, vnc = v1, b, v0
            r['max_V'] = vmax; r['max_V_with'] = vwith; r['max_V_nocorr_for_that_pair'] = vnc
            if vmax >= 0.5: why = f'overlap: V {vmax} with {vwith}'
            # decision flips if the uncorrected V were used instead? recorded for honesty
            r['V_decision_depends_on_correction'] = bool(any((v1 is not None and ((v1 >= 0.5) != (v0 >= 0.5))) for b, (v1, v0, n) in V.get(t, {}).items() if not (b.startswith('r_') and b not in [k['task'] for k in kept])))
        if why is None:
            nk += 1; percancer[r['cancer']] = percancer.get(r['cancer'], 0) + 1; percls[(r['cancer'], cls)] = percls.get((r['cancer'], cls), 0) + 1
            r['circular'] = CIRC(t); kept.append(r); log.append(f"KEEP  {cls:11s} {t:16s} tier {r['tier']} n {r['n_final']} k {r['k_final']} cov {r['coverage']} maxV {r.get('max_V')} ({r.get('max_V_with')})")
        else: log.append(f"DROP  {cls:11s} {t:16s} tier {r['tier']} {why}")
cnt = {c: sum(1 for k in kept if k['class'] == c) for c in ['driver', 'epigenetic', 'expression']}
testable = len(kept) >= 20 and min(cnt.values()) >= 4
res = {'kept': kept, 'counts': cnt, 'total': len(kept), 'testable': testable, 'cancers': sorted({k['cancer'] for k in kept}), 'tierB': [k['task'] for k in kept if k['tier'] == 'B'],
       'log': log, 'V_correction_sensitive': [k['task'] for k in kept if k.get('V_decision_depends_on_correction')]}
(D / 'task_list_v217.json').write_text(json.dumps(res, indent=1)); print('\n'.join(log)); print(cnt, 'total', len(kept), 'testable', testable, 'tier B kept', res['tierB'])
