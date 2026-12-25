#!/usr/bin/env python3
"""Post hoc, descriptive (added 2026-12-25 after review): the v222 outside equivalence test read with AUROC
in place of macro-F1. Same 30 frozen tasks, same stored moment-matched predictions, same cohort-cluster
TOST and 5% margin as scripts/score_transfer_v222.py. Not part of any frozen plan."""
import sys, os, json
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score
sys.path.insert(0, str(Path(__file__).parent))
import score_transfer_v222 as S, tasks_v222 as TK
ROOT = S.ROOT; art = ROOT / 'artifacts/transfer_v222'; labd = ROOT / 'data/transfer_v222/labels'
TL = TK.tasklist(str(ROOT / 'docs/transfer_v222/tasklist_v222.json'))['tasks']

def auroc(t, row, labs, labdf):
    z = np.load(art / t / f'{row}.npz', allow_pickle=True); cl = [str(c) for c in z['classes']]; P = z['proba_mm']
    df = pd.DataFrame({'patient': [str(p) for p in z['patients']]}).join(pd.DataFrame(P, columns=cl)).merge(labdf, on='patient')
    df = df[df.label.isin(labs)]; Q = df[labs].values; Q = Q / np.clip(Q.sum(1, keepdims=True), 1e-12, None)
    if len(labs) == 2: return float(roc_auc_score((df.label == labs[1]).astype(int), Q[:, 1])), df.patient.tolist()
    return float(roc_auc_score(df.label, Q, labels=labs, multi_class='ovr', average='macro')), df.patient.tolist()

names, coh, per = [], [], {}
for sp in TL:
    t = sp['task']; labs = sp['classes_scored']; labdf = pd.read_csv(labd / f'{t}.tsv', sep='\t', dtype=str); labdf = labdf[labdf.label.isin(labs)]
    m, pm = auroc(t, 'mrna_only_lr', labs, labdf); l, pl = auroc(t, 'late_equal', labs, labdf); assert pm == pl
    names.append(t); coh.append(sp['cohort']); per[t] = {'mrna_only_lr': m, 'late_equal': l, 'n': len(pm)}
coh = np.array(coh); Y = np.log(np.array([per[t]['mrna_only_lr'] / per[t]['late_equal'] for t in names]))
P = S.tost(Y, coh); R = {'note': 'post hoc, descriptive; AUROC reading of the v222 primary test', 'primary_auroc': P,
     'verdict_rule_of_plan': S.verdict(P, len(names), len(set(coh))), 'n_up': int((Y > 0).sum()), 'n_down': int((Y < 0).sum()),
     'mean_auroc_mrna': float(np.mean([per[t]['mrna_only_lr'] for t in names])), 'mean_auroc_le': float(np.mean([per[t]['late_equal'] for t in names])), 'per_task': per}
out = ROOT / 'docs/transfer_v222/posthoc_auroc_v222.json'; out.write_text(json.dumps(R, indent=1)); print(json.dumps({k: v for k, v in R.items() if k != 'per_task'}, indent=1))
