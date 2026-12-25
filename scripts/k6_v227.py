#!/usr/bin/env python3
"""v227 step 0 item 8 (K6): is every planted z_R layer-only? Out-of-fold R2 of z_R from the 5,000 mRNA genes with XGB (5 folds). No real label is read.
K6 fires if the mean R2 is above 0.10 or any value is above 0.20. Usage: k6_v227.py ROOT tcga|cptac"""
import sys, json, time
from pathlib import Path
import numpy as np
from xgboost import XGBRegressor
from sklearn.model_selection import KFold
sys.path.insert(0, str(Path(__file__).parent)); import v227_lib as L
R = Path(sys.argv[1]); ARM = sys.argv[2]; PD = R / 'data/processed/v227'; t0 = time.time()
meta = json.loads((R / f'docs/v227/planted_{ARM}_v227.json').read_text())['labels']; pl = np.load(PD / f'planted_{ARM}.npz'); Xm = np.load(PD / f'Xm5000_{ARM}.npy')
groups = np.load(PD / ('cancer.npy' if ARM == 'tcga' else 'cptac_cohort.npy'))


PRE = {m['name']: (pl[m['name'] + '__rows'], pl[m['name'] + '__zR'].astype(float)) for m in meta if m['u'] > 0}


def one(m):
    rows, z = PRE[m['name']]; X = Xm[rows]; oof = np.zeros(len(z))
    sp = L.outer_folds(groups[rows]) if m['arm'] != 'single' else list(KFold(5, shuffle=True, random_state=L.PSEED).split(X))
    for a, b in sp:
        mdl = XGBRegressor(n_estimators=200, max_depth=4, learning_rate=0.1, subsample=0.8, colsample_bytree=0.5, max_bin=64, tree_method='hist', n_jobs=1, random_state=L.PSEED); oof[b] = mdl.fit(X[a], z[a]).predict(X[b])
    return dict(name=m['name'], arm=m['arm'], layer=m['layer'], kind=m['kind'], u=m['u'], r2=float(1 - ((z - oof) ** 2).sum() / ((z - z.mean()) ** 2).sum()))


from joblib import Parallel, delayed
res = Parallel(n_jobs=16, backend='threading', verbose=5)(delayed(one)(m) for m in meta if m['u'] > 0)
r2s = np.array([r['r2'] for r in res]); summ = dict(n=len(res), mean_r2=float(r2s.mean()), max_r2=float(r2s.max()), min_r2=float(r2s.min()), K6_fires=bool(r2s.mean() > 0.10 or r2s.max() > 0.20))
by = {}
for r in res: by.setdefault(f"{r['arm']}_{r['layer']}_{r['kind']}", []).append(r['r2'])
summ['by_group'] = {k: dict(n=len(v), mean=float(np.mean(v)), max=float(np.max(v))) for k, v in by.items()}
(R / f'docs/v227/k6_{ARM}_v227.json').write_text(json.dumps(dict(summary=summ, labels=res), indent=1)); print(summ, f'{time.time() - t0:.0f}s')
