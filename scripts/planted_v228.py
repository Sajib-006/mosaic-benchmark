#!/usr/bin/env python3
"""v228 planted labels (docs/PREREG_v228.md section 6). Labels only. No feature value changes. Same recipe as scripts/planted_v227.py (pooled arm): the stored scaled mRNA matrix Xm5000_tcga and
the stored layer-only matrices R_tcga_<layer> of v227 are reused (the ridge is NOT refit). Fresh seeds: PSEED + 8000 + running index.
Labels: u in {0.125, 0.25, 0.375, 0.5, 1} x 3 layers x 2 kinds (dense, sparse), draw 0 (30 labels), and u = 0 x 3 layers x 2 kinds x draws 0 and 1 (12 labels). 42 labels.
Usage: planted_v228.py ROOT. Writes data/processed/v228/planted_tcga.npz and docs/v228/planted_v228.json."""
import sys, json, hashlib, time
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import v227_lib as L
R = Path(sys.argv[1]); P7 = R / 'data/processed/v227'; PD = R / 'data/processed/v228'; PD.mkdir(parents=True, exist_ok=True); (R / 'docs/v228').mkdir(exist_ok=True); t0 = time.time()
LAYERS = ['meth', 'mirna', 'rppa']; KINDS = ('dense', 'sparse'); US = (0.125, 0.25, 0.375, 0.5, 1.0); BASE = 8000


def specs():
    out = [dict(arm='pooled', layer=l, u=u, kind=k, draw=0) for l in LAYERS for u in US for k in KINDS]
    out += [dict(arm='pooled', layer=l, u=0.0, kind=k, draw=d) for l in LAYERS for k in KINDS for d in (0, 1)]
    return out


def label_name(sp): return f"pooled__all__{sp['layer']}_u{int(round(sp['u'] * 1000)):04d}_{sp['kind']}_d{sp['draw']}"


if __name__ == '__main__':
    groups = np.load(P7 / 'cancer.npy'); Xm = np.load(P7 / 'Xm5000_tcga.npy'); PM = L.top_pcs(Xm, 10); store, meta = {}, []; pcs = {}
    for i, sp in enumerate(specs()):
        l = sp['layer']
        if l not in pcs: Rl = np.load(P7 / f'R_tcga_{l}.npy'); pcs[l] = (L.top_pcs(Rl, 10), Rl)
        PR, Rl = pcs[l]; name = label_name(sp); seed = L.PSEED + BASE + i
        y, zM, zR = L.draw_planted(PM, PR, Rl, groups, sp['u'], sp['kind'], seed)
        sh = {c: float(y[groups == c].mean()) for c in np.unique(groups)}; corr = {c: float(np.corrcoef(zM[groups == c], zR[groups == c])[0, 1]) for c in np.unique(groups)}
        store[name + '__y'] = y.astype(np.int8); store[name + '__rows'] = np.arange(len(groups), dtype=np.int32); store[name + '__zM'] = zM.astype(np.float32); store[name + '__zR'] = zR.astype(np.float32)
        meta.append(dict(sp, cancer=None, name=name, seed=seed, n=int(len(groups)), y_sha256=hashlib.sha256(y.astype(np.int8).tobytes()).hexdigest(), share_min=min(sh.values()), share_max=max(sh.values()),
                         max_abs_corr_zM_zR=max(abs(v) for v in corr.values())))
        print('label', i + 1, name, f'{time.time() - t0:.0f}s', flush=True)
    np.savez(PD / 'planted_tcga.npz', **store)
    chk = dict(n_labels=len(meta), share_min=min(m['share_min'] for m in meta), share_max=max(m['share_max'] for m in meta), max_abs_corr_zM_zR=max(m['max_abs_corr_zM_zR'] for m in meta))
    out = dict(arm='tcga', checks=chk, labels=meta, npz_sha256=hashlib.sha256((PD / 'planted_tcga.npz').read_bytes()).hexdigest())
    (R / 'docs/v228/planted_v228.json').write_text(json.dumps(out, indent=1)); print('checks', chk, f'done {time.time() - t0:.0f}s')
