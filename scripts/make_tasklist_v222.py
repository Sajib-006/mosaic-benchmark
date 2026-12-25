#!/usr/bin/env python3
"""v222 analysis 4, step 3c (E52): the task list by the count rules of PREREG 5.2 and the K0 rule of 5.9. Reads label counts only (counts_tcga_v222.json, counts_v222.json).
Inside each cohort: candidates in plan order, a candidate enters if it passes the TCGA rule (complete case n >= 150, classes >= 25) and the outside rule (classes >= 15, n >= 60,
at least 2 classes), at most 6 per cohort. Classes scored = classes that pass on both sides. Writes docs/transfer_v222/tasklist_v222.json and tasklist_v222.md.
Usage: python3 make_tasklist_v222.py DOCDIR OUTSIDE_COUNTS_JSON"""
import sys, json, collections
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent)); import tasks_v222 as TK
DOC = Path(sys.argv[1]); TC = json.loads((DOC / 'counts_tcga_v222.json').read_text()); OC = json.loads(Path(sys.argv[2]).read_text()); MAXC = 6
tasks, log = [], []
for k, cand in TK.CAND.items():
    if not TC[k]['cohort_ok']: log.append((k, 'cohort dropped: TCGA complete case %d < 150' % TC[k]['complete_case'])); continue
    took = 0
    for kd, g in cand:
        ts, ot = TK.tcga_set(k, kd, g), TK.out_task(k, kd, g); t, o = TC[k]['tasks'][ts], OC.get(ot)
        if o is None: log.append((ot, 'no outside labels')); continue
        tc = {c: n for c, n in t['classes'].items() if n >= 25}; oc = {c: n for c, n in o['classes'].items() if n >= 15}
        both = sorted(set(tc) & set(oc)); n_out = sum(oc[c] for c in both)
        why = None
        if not t['tcga_ok']: why = 'TCGA rule failed (n %d, k %d, dropped %s)' % (t['n'], t['k'], t['dropped_classes_lt25'])
        elif len(both) < 2: why = 'outside rule failed: classes kept %s, outside counts %s' % (both, o['classes'])
        elif n_out < 60: why = 'outside n %d < 60 (%s)' % (n_out, oc)
        elif took >= MAXC: why = 'cohort already has %d tasks' % MAXC
        if why: log.append((ot, why)); continue
        took += 1
        tasks.append({'task': ot, 'tcga_set': ts, 'cohort': k, 'kind': kd, 'gene': g, 'class': 'expression' if kd == 'grade' else 'driver', 'classes_scored': both,
                      'n_tcga': t['n'], 'tcga_classes': t['classes'], 'n_out': n_out, 'out_classes': {c: oc[c] for c in both}})
coh = sorted({t['cohort'] for t in tasks}); testable = len(tasks) >= 20 and len(coh) >= 6
out = {'tasks': tasks, 'n_tasks': len(tasks), 'n_cohorts': len(coh), 'cohorts': coh, 'testable_K0': testable, 'rejected': log}
(DOC / 'tasklist_v222.json').write_text(json.dumps(out, indent=1))
md = ['# Task list v222 analysis 4 (counts only)', '', f'{len(tasks)} tasks in {len(coh)} cohorts. Testable under K0 (at least 20 tasks and 6 cohorts): {testable}.', '',
      '| task | cohort | label | TCGA n | outside n | classes scored (outside counts) |', '|---|---|---|---|---|---|']
for t in tasks: md.append(f"| {t['task']} | {t['cohort']} | {t['kind']} {t['gene'] or ''} | {t['n_tcga']} | {t['n_out']} | {t['out_classes']} |")
md += ['', 'Per cohort: ' + ', '.join(f"{c} {sum(1 for t in tasks if t['cohort'] == c)}" for c in coh), '', '## Candidates that did not enter and why', ''] + [f'- {a}: {b}' for a, b in log]
(DOC / 'tasklist_v222.md').write_text('\n'.join(md) + '\n'); print('\n'.join(md))
