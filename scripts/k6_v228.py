#!/usr/bin/env python3
"""v228 K6 (same test as scripts/k6_v227.py): is every planted z_R layer-only? Out-of-fold R2 of z_R from the 5,000 mRNA genes with XGB (5 outer folds). No real label is read.
K6 fires if the mean R2 is above 0.10 or any value is above 0.20. Usage: k6_v228.py ROOT"""
import sys, json, time
from pathlib import Path
import numpy as np
from xgboost import XGBRegressor
sys.path.insert(0, str(Path(__file__).parent)); import v227_lib as L
R = Path(sys.argv[1]); t0 = time.time(); meta = json.loads((R / 'docs/v228/planted_v228.json').read_text())['labels']; pl = np.load(R / 'data/processed/v228/planted_tcga.npz')
Xm = np.load(R / 'data/processed/v227/Xm5000_tcga.npy'); groups = np.load(R / 'data/processed/v227/cancer.npy'); sp = L.outer_folds(groups)


PRE = {m['name']: pl[m['name'] + '__zR'].astype(float) for m in meta if m['u'] > 0}


def one(m):
    z = PRE[m['name']]; oof = np.zeros(len(z))
    for a, b in sp:
        mdl = XGBRegressor(n_estimators=200, max_depth=4, learning_rate=0.1, subsample=0.8, colsample_bytree=0.5, max_bin=64, tree_method='hist', n_jobs=1, random_state=L.PSEED); oof[b] = mdl.fit(Xm[a], z[a]).predict(Xm[b])
    return dict(name=m['name'], layer=m['layer'], kind=m['kind'], u=m['u'], r2=float(1 - ((z - oof) ** 2).sum() / ((z - z.mean()) ** 2).sum()))


if __name__ == '__main__':
    from joblib import Parallel, delayed
    res = Parallel(n_jobs=16, backend='threading', verbose=5)(delayed(one)(m) for m in meta if m['u'] > 0); r2s = np.array([r['r2'] for r in res])
    summ = dict(n=len(res), mean_r2=float(r2s.mean()), max_r2=float(r2s.max()), min_r2=float(r2s.min()), K6_fires=bool(r2s.mean() > 0.10 or r2s.max() > 0.20)); by = {}
    for r in res: by.setdefault(f"{r['layer']}_{r['kind']}", []).append(r['r2'])
    summ['by_group'] = {k: dict(n=len(v), mean=float(np.mean(v)), max=float(np.max(v))) for k, v in by.items()}
    (R / 'docs/v228/k6_tcga_v228.json').write_text(json.dumps(dict(summary=summ, labels=res), indent=1)); print(summ, f'{time.time() - t0:.0f}s')
