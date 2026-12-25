#!/usr/bin/env python3
"""v217: class-to-row map from the 24 earlier tasks (docs/PREREG_v217_mechanism_panel.md section 3.2).
Reads stored fold scores only (folds 0 to 9) of the 9 old cancer sets and the 15 v214 tasks. No new task is touched.
Rule: M(c) = row with the lowest mean regret over the earlier tasks of class c; rows within 0.001 of the lowest are tied; ties go in the order ENET, L2C, LE, MRNA, XGB.
Regret is over the five rows (LE, ENET, XGB, MRNA, L2C) of each task. Writes docs/mech_v217/class_map_v217.json."""
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, '/mnt/disk/sajibacharjeedip/projects/MOSAIC/scripts')
import brm_score_v214 as B
ROWS = ['LE', 'ENET', 'XGB', 'MRNA', 'L2C']; ORDER = ['ENET', 'L2C', 'LE', 'MRNA', 'XGB']
cls_of = {t: v[1] for t, v in {**B.OLD, **B.PANEL}.items()}
S = pd.DataFrame({t: {r: B.score(t, r) for r in ROWS} for t in cls_of}).T
best = S.max(1); R = S.rsub(best, axis=0)
out = {'n_tasks': len(S), 'tasks': {t: {'class': cls_of[t], 'scores': S.loc[t].round(4).to_dict(), 'regret': R.loc[t].round(4).to_dict()} for t in S.index}, 'class_mean_regret': {}, 'map': {}}
for c in ['driver', 'epigenetic', 'expression']:
    m = pd.Series(cls_of) == c; mr = R.loc[m[m].index].mean(); out['class_mean_regret'][c] = {'n': int(m.sum()), **{r: round(float(mr[r]), 4) for r in ROWS}}
    lo = float(mr.min()); out['map'][c] = next(r for r in ORDER if mr[r] <= lo + 0.001 + 1e-12)
# sensitivity (reported, never used): v214 tasks alone
v = [t for t in S.index if t in B.PANEL]; out['v214_alone'] = {c: {r: round(float(R.loc[[t for t in v if cls_of[t] == c]].mean()[r]), 4) for r in ROWS} for c in ['driver', 'epigenetic', 'expression']}
print(json.dumps({k: out[k] for k in ['n_tasks', 'class_mean_regret', 'map', 'v214_alone']}, indent=1))
p = '/mnt/disk/sajibacharjeedip/projects/MOSAIC/docs/mech_v217/class_map_v217.json'; open(p, 'w').write(json.dumps(out, indent=1))
