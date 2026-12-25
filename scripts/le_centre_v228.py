#!/usr/bin/env python3
"""v228 step 1 (docs/PREREG_v228.md section 2): descriptive check, no fit and no rule. Recomputes the late-ensemble row (LE) of the v227 P1 run from the stored head probabilities,
with each head's logit centred inside each cancer type. P1 fits the fused rows on SHUFFLED layers, so the three layer heads carry no label signal. If the ratio MRNA / LE goes
flat after centring, the v227 loss of LE with size came from head offsets that follow the label rate of each cancer type (noise heads only see the cancer-type block).
Variants per cell (cancer type): V0 stored rows. V1 each head's logit minus its mean in the cancer, mean over heads, call positive above 0.
V2 as V1, but the call threshold is set so the share of positive calls in the cancer equals the share of the stored row.
V3 as V1, but the call threshold is set so the share of positive calls in the cancer equals the true positive share of the cancer (descriptive only: it reads the test base rate). Only the ranking inside the cancer counts.
MRNA is the single mRNA head (head_mrna) in V1 and V2, so both sides are treated the same. Usage: le_centre_v228.py ROOT"""
import sys, json, pickle
from pathlib import Path
import numpy as np, pandas as pd
R = Path(sys.argv[1]); sys.path.insert(0, str(R / 'scripts'))
from sklearn.metrics import f1_score
PD = R / 'data/processed/v227'; ART = R / 'artifacts/v227/p1'; OUT = R / 'docs/v228'; OUT.mkdir(exist_ok=True)
cancer = np.load(PD / 'cancer.npy'); T = json.loads((R / 'docs/v227/tasklist_v227.json').read_text()); labs = T['pilot_labels']
SIZES = {250: 2, 1000: 2, 4000: 1}; HEADS = ('mrna', 'meth', 'mirna', 'rppa')
def f1(y, p): s = float(f1_score(y, p, average='macro', zero_division=0)); return s if s > 0 else 0.01
def lg(P): p = np.clip(P[:, 1], 1e-6, 1 - 1e-6); return np.log(p / (1 - p))
def load(job, n, d, g):
    out = []
    for f in range(5): out.append(pickle.load(open(ART / job / f'{g}_n{n}_d{d}_f{f}.pkl', 'rb')))
    return out
recs = []
for lab in labs:
    job = f'real__{lab}'
    for n, nd in SIZES.items():
        for d in range(nd):
            M, F = load(job, n, d, 'M'), load(job, n, d, 'Fs'); te = np.concatenate([z['te'] for z in M]); y = np.concatenate([z['y_te'] for z in M]); tg = cancer[te]
            P = {'MRNA': np.vstack([z['rows']['MRNA'][0] for z in M]), 'LE': np.vstack([z['rows']['LE'][0] for z in F])}
            Z = {h: lg(np.vstack([z['rows']['head_' + h][0] for z in F])) for h in HEADS}
            for c in np.unique(tg):
                m = tg == c; yc = y[m]
                if min((yc == 0).sum(), (yc == 1).sum()) < 20: continue
                call0 = {r: P[r][m].argmax(1) for r in P}; q0 = {r: call0[r].mean() for r in P}
                Zc = {h: Z[h][m] - Z[h][m].mean() for h in HEADS}; sc = {'MRNA': Zc['mrna'], 'LE': np.mean([Zc[h] for h in HEADS], 0)}
                rec = dict(job=job, label=lab, size=n, draw=d, cell=str(c), p=float(yc.mean()), n=int(m.sum()))
                for r in P:
                    rec[f'V0_{r}'] = f1(yc, call0[r]); rec[f'V1_{r}'] = f1(yc, (sc[r] > 0).astype(int)); k = int(round(q0[r] * m.sum()))
                    thr = np.sort(sc[r])[::-1][min(max(k, 1), m.sum()) - 1]; rec[f'V2_{r}'] = f1(yc, (sc[r] >= thr).astype(int)); rec[f'q0_{r}'] = float(q0[r])
                    k3 = int(round(yc.mean() * m.sum())); thr3 = np.sort(sc[r])[::-1][min(max(k3, 1), m.sum()) - 1]; rec[f'V3_{r}'] = f1(yc, (sc[r] >= thr3).astype(int))
                recs.append(rec)
D = pd.DataFrame(recs); D.to_csv(OUT / 'le_centre_v228_cells.csv', index=False)
A = D.groupby(['label', 'size', 'cell'], as_index=False).mean(numeric_only=True)   # mean over draws
res = {}
for n in SIZES:
    a = A[A['size'] == n]; res[str(n)] = {}
    for v in ('V0', 'V1', 'V2', 'V3'):
        lr = np.log(a[f'{v}_MRNA'] / a[f'{v}_LE']); res[str(n)][v] = dict(ratio=float(np.exp(lr.mean())), mean_MRNA=float(a[f'{v}_MRNA'].mean()), mean_LE=float(a[f'{v}_LE'].mean()), n_cells=int(len(a)))
    res[str(n)]['mean_call_rate'] = dict(MRNA=float(a['q0_MRNA'].mean()), LE=float(a['q0_LE'].mean()), positive_share=float(a['p'].mean()))
for v in ('V0', 'V1', 'V2', 'V3'): res[f'growth_{v}'] = float(res['4000'][v]['ratio'] / res['250'][v]['ratio'])
(OUT / 'le_centre_v228.json').write_text(json.dumps(res, indent=1)); print(json.dumps(res, indent=1))
