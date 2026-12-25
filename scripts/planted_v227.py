#!/usr/bin/env python3
"""v227 step 0 item 7 (docs/PREREG_v227.md section 6.2): layer-only matrices R and all planted labels of the table. Labels only. No feature value changes.
Amendment A1 (docs/PREREG_v227.md): in the single-cancer arm the ridge that makes R is refit inside each cancer (5 folds, seed 2027, dual form, penalty grid 1 to 1e7); the pooled arm and CPTAC keep the pooled ridge.
Usage: planted_v227.py ROOT tcga|cptac. Writes data/processed/v227/planted_<arm>.npz (y, zM, zR per label), docs/v227/planted_<arm>_v227.json (specs, hashes, R2 of the ridge, checks)."""
import sys, json, hashlib, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import v227_lib as L
R = Path(sys.argv[1]); ARM = sys.argv[2]; PD = R / 'data/processed/v227'; t0 = time.time(); K = 5000


def top_var_cols(X, k, chunk=40000):
    v = np.zeros(X.shape[1]);
    for c0 in range(0, X.shape[1], chunk): v[c0:c0 + chunk] = np.nan_to_num(np.nanvar(np.asarray(X[:, c0:c0 + chunk], np.float64), 0), nan=-1)
    return np.sort(np.argsort(-v, kind='stable')[:k])


if ARM == 'tcga':
    groups = np.load(PD / 'cancer.npy'); layers = ['meth', 'mirna', 'rppa']; mats = {k: np.load(PD / f'{k}.npy', mmap_mode='r') for k in ['mrna'] + layers}
    cols = {'mrna': top_var_cols(mats['mrna'], K)}
    for l in layers: cols[l] = top_var_cols(mats[l], K) if mats[l].shape[1] > K else np.arange(mats[l].shape[1])
    big = {'cancer': 3, 'sizes': (100, 240), 'layerlist': layers}
else:
    groups = np.load(PD / 'cptac_cohort.npy'); layers = ['prot', 'phos']; mats = {k: np.load(PD / f'cptac_{k}.npy', mmap_mode='r') for k in ['mrna'] + layers}
    cols = {}
    for k in ['mrna'] + layers:
        fr = np.isfinite(np.asarray(mats[k][:, :])).mean(0) if mats[k].shape[1] < 400000 else None
        ok = np.where(fr >= {'mrna': 0.0, 'prot': 0.70, 'phos': 0.50}[k])[0]; v = np.nan_to_num(np.nanvar(np.asarray(mats[k][:, ok], np.float64), 0), nan=-1); cols[k] = ok[np.sort(np.argsort(-v, kind='stable')[:K])]
Xm = L.scale_within(np.asarray(mats['mrna'][:, cols['mrna']]), groups); print('mrna scaled', Xm.shape, f'{time.time() - t0:.0f}s', flush=True)
Rm, r2s = {}, {}
for l in layers:
    Y = L.scale_within(np.asarray(mats[l][:, cols[l]]), groups); Rm[l], r2, lam = L.ridge_residual(Xm, Y); r2s[l] = dict(penalty=lam, mean_oof_r2=float(r2.mean()), median_oof_r2=float(np.median(r2)), max_oof_r2=float(r2.max()), features=int(Y.shape[1]))
    print('R', l, r2s[l], f'{time.time() - t0:.0f}s', flush=True)
Ys = None
if ARM == 'tcga':
    # A1: the single-cancer arm gets its own ridge inside each cancer. Y and Xm are already scaled inside each cancer, so the rows of one cancer are a plain subset.
    Ys = {l: L.scale_within(np.asarray(mats[l][:, cols[l]]), groups) for l in layers}; Rs, r2c = {}, {}
    big_cancers = [c for c in sorted(set(groups)) if (groups == c).sum() >= 300]
    for c in big_cancers:
        rc = np.where(groups == c)[0]
        for l in layers:
            Rs[(c, l)], r2, lam = L.ridge_residual(Xm[rc], Ys[l][rc], lams=tuple(10.0 ** k for k in range(0, 8)), dual=True)
            r2c[f'{c}__{l}'] = dict(penalty=lam, mean_oof_r2=float(r2.mean()), median_oof_r2=float(np.median(r2)), max_oof_r2=float(r2.max()), n=int(len(rc)))
        print('single ridge', c, {l: round(r2c[f'{c}__{l}']['mean_oof_r2'], 3) for l in layers}, {l: r2c[f'{c}__{l}']['penalty'] for l in layers}, f'{time.time() - t0:.0f}s', flush=True)
    r2s['single_cancer_ridge'] = r2c; del Ys
np.save(PD / f'Xm5000_{ARM}.npy', Xm); [np.save(PD / f'R_{ARM}_{l}.npy', Rm[l]) for l in layers]
specs = []
if ARM == 'tcga':
    for l in layers:
        for u in (0.25, 0.5, 0.75, 1.0):
            for kind in ('dense', 'sparse'): specs.append(dict(arm='pooled', layer=l, u=u, kind=kind, draw=0, cancer=None))
    specs += [dict(arm='pooled', layer='meth', u=0.0, kind='dense', draw=0, cancer=None), dict(arm='pooled', layer='rppa', u=0.0, kind='dense', draw=1, cancer=None)]
    for l in layers:
        for u in (0.5, 1.0): specs.append(dict(arm='pooled_extra', layer=l, u=u, kind='dense_per_cancer', draw=0, cancer=None))
    pj = json.loads((R / 'docs/v227/patients_v227.json').read_text())['patients']; cnt = {}
    for c in pj.values(): cnt[c] = cnt.get(c, 0) + 1
    big_c = [c for c in sorted(cnt, key=lambda c: -cnt[c]) if cnt[c] >= 300]
    for c in big_c:
        for l in layers:
            for kind in ('dense', 'sparse'):
                for d in range(3): specs.append(dict(arm='single', layer=l, u=0.5, kind=kind, draw=d, cancer=c))
        for l in layers:
            for kind in ('dense', 'sparse'): specs.append(dict(arm='single', layer=l, u=1.0, kind=kind, draw=0, cancer=c))
        specs += [dict(arm='single', layer='meth', u=0.0, kind='dense', draw=0, cancer=c), dict(arm='single', layer='rppa', u=0.0, kind='dense', draw=1, cancer=c)]
else:
    for l in layers:
        for kind in ('dense', 'sparse'):
            for d in range(3): specs.append(dict(arm='cptac', layer=l, u=0.5, kind=kind, draw=d, cancer=None))
    for l in layers:
        for kind in ('dense', 'sparse'): specs.append(dict(arm='cptac', layer=l, u=1.0, kind=kind, draw=0, cancer=None))
    specs += [dict(arm='cptac', layer='prot', u=0.0, kind='dense', draw=0, cancer=None), dict(arm='cptac', layer='phos', u=0.0, kind='dense', draw=1, cancer=None)]
base = 0 if ARM == 'tcga' else 10000
pcs = {}
def pcs_for(key, rows, layer):
    if key not in pcs:
        Rrows = Rm[layer][rows] if key[0] is None else Rs[(key[0], layer)]
        pcs[key] = (L.top_pcs(Xm[rows], 10), L.top_pcs(Rrows, 10), Rrows)
    return pcs[key]
store, meta, nlab = {}, [], 0
for i, sp in enumerate(specs):
    rows = np.arange(len(groups)) if sp['cancer'] is None else np.where(groups == sp['cancer'])[0]
    PM, PR, Rrows = pcs_for((sp['cancer'], sp['layer']), rows, sp['layer']); name = f"{sp['arm']}__{sp['cancer'] or 'all'}__{sp['layer']}_u{int(sp['u'] * 100):03d}_{sp['kind']}_d{sp['draw']}"
    seed = L.PSEED + base + i; y, zM, zR = L.draw_planted(PM, PR, Rrows, groups[rows], sp['u'], 'dense' if sp['kind'].startswith('dense') else 'sparse', seed, per_group_dir=(sp['kind'] == 'dense_per_cancer'))
    sh = {c: float(y[groups[rows] == c].mean()) for c in np.unique(groups[rows])}; corr = {c: float(np.corrcoef(zM[groups[rows] == c], zR[groups[rows] == c])[0, 1]) for c in np.unique(groups[rows])}
    store[name + '__y'] = y.astype(np.int8); store[name + '__rows'] = rows.astype(np.int32); store[name + '__zM'] = zM.astype(np.float32); store[name + '__zR'] = zR.astype(np.float32)
    meta.append(dict(sp, name=name, seed=seed, n=int(len(rows)), y_sha256=hashlib.sha256(y.astype(np.int8).tobytes()).hexdigest(), share_min=min(sh.values()), share_max=max(sh.values()), max_abs_corr_zM_zR=max(abs(v) for v in corr.values())))
    if (i + 1) % 20 == 0: print('labels', i + 1, 'of', len(specs), f'{time.time() - t0:.0f}s', flush=True)
np.savez(PD / f'planted_{ARM}.npz', **store)
chk = dict(n_labels=len(meta), share_min=min(m['share_min'] for m in meta), share_max=max(m['share_max'] for m in meta), max_abs_corr_zM_zR=max(m['max_abs_corr_zM_zR'] for m in meta))
out = dict(arm=ARM, ridge=r2s, checks=chk, labels=meta, npz_sha256=hashlib.sha256((PD / f'planted_{ARM}.npz').read_bytes()).hexdigest())
(R / f'docs/v227/planted_{ARM}_v227.json').write_text(json.dumps(out, indent=1)); print('checks', chk, 'done', f'{time.time() - t0:.0f}s', flush=True)
