#!/usr/bin/env python3
"""v228 fits (docs/PREREG_v228.md sections 5 to 8). Built on scripts/fit_v227.py and scripts/v227_lib.py (unchanged code, imported). Writes predictions and inner scores, one file per
job, size, draw, fold and row group. Prints no metric. Only scripts/score_v228.py computes a score.
Modes (all need Freeze 1 of v228):
  real     17 real labels (task list of v227), pooled TCGA, real layers, sizes 250, 1000 and 4000 (draw 0), 5 folds, groups M and F. The M rows of the 8 pilot labels are the v227 P1 fits
           (artifacts/v227/p1, real layers, draw 0, same orders, same code): they are read, never refit.
  planted  42 fresh planted labels (docs/v228/planted_v228.json), pooled TCGA, size 4000, 5 folds, groups M, F, O.
  k4       shuffled labels: 3 permutations of the first pilot label (v227 permutation file, keys P3p__k), sizes 1000 and 4000, folds 0 and 1, groups M and F.
Usage: python3 fit_v228.py --mode MODE --job-index I --n-jobs N [--xgb --device cuda]   (unit k of the flat list goes to worker k mod N)
       python3 fit_v228.py --mode MODE --list | --count
--smoke-out DIR writes to DIR and skips the freeze guard. Allowed for planted and k4 only (a code check, never a study fit).
Refuses to run without docs/FREEZE_v228.md, a matching .hash file, and the hashes of fit_v228.py, fit_v227.py and v227_lib.py inside the freeze text."""
import sys, os, json, time, pickle, argparse
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
import v227_lib as L, fit_v227 as F7

ROOT, DOC = F7.ROOT, F7.DOC; PD7 = ROOT / 'data/processed/v227'; PD8 = ROOT / 'data/processed/v228'; PRED = ROOT / 'artifacts/v228'; PRED7 = ROOT / 'artifacts/v227'
MODES = ('real', 'planted', 'k4'); SMOKE_OK = ('planted', 'k4'); SIZES = {250: 1, 1000: 1, 4000: 1}
sha = F7.sha


def guard(mode):
    f, h = DOC / 'FREEZE_v228.md', DOC / 'FREEZE_v228.hash'
    if not f.exists() or not h.exists(): sys.exit('refused: no FREEZE_v228')
    if sha(f) != h.read_text().split()[0]: sys.exit('refused: freeze hash differs from the stored value')
    txt = f.read_text(); here = Path(__file__).parent
    for c in ('fit_v228.py', 'fit_v227.py', 'v227_lib.py'):
        if sha(here / c) not in txt: sys.exit(f'refused: scripts/{c} does not match the hash in the freeze')


def planted_meta(): return json.loads((DOC / 'v228/planted_v228.json').read_text())['labels']


def jobs(mode):
    T = json.loads((DOC / 'v227/tasklist_v227.json').read_text()); out = []
    if mode == 'real':
        for t in T['tasks']:
            lab = t['label']
            out.append(dict(job=f'real__{lab}', arm='tcga', kind='real', label=lab, fold_dir=PD7, fold_file=f'real_{lab}', sizes=SIZES, folds=list(range(5)), groups=['M', 'F'], shuffle=None,
                            pilot=dict(mode='p1', groups=['M'], sizes=F7.P1_SIZES) if lab in T['pilot_labels'] else None))
    elif mode == 'planted':
        for m in planted_meta():
            out.append(dict(job=m['name'], arm='tcga', kind='planted_pooled', meta=m, fold_dir=PD8, fold_file='planted_' + m['name'], sizes={4000: 1}, folds=list(range(5)), groups=['M', 'F', 'O'], shuffle=None, pilot=None))
    elif mode == 'k4':
        lab = T['pilot_labels'][0]
        for k in range(3): out.append(dict(job=f'perm__{lab}__{k}', arm='tcga', kind='perm_pooled', label=lab, k=k, fold_dir=PD7, fold_file=f'real_{lab}', sizes={1000: 1, 4000: 1}, folds=[0, 1], groups=['M', 'F'], shuffle=None, pilot=None))
    else: sys.exit(f'unknown mode {mode}')
    return out


def units(mode):
    return [(j, n, d, f) for j in jobs(mode) for n, nd in j['sizes'].items() for d in range(nd) for f in j['folds']]


def pred_path(mode, j, n, d, f, g, xgb):
    """Where a unit's file lives. A fit that v227 P1 already made is read from artifacts/v227/p1 (never refit)."""
    pil = j.get('pilot'); base = PRED / mode
    if pil and g in pil['groups'] and n in pil['sizes'] and d < pil['sizes'][n]: base = PRED7 / pil['mode']
    return base / j['job'] / f"{g}{'x' if xgb else ''}_n{n}_d{d}_f{f}.pkl"


class Ctx:
    """Same as fit_v227.Ctx for the three kinds used here. Fold files come from fold_dir. Planted labels come from data/processed/v228."""
    def __init__(self, j, tables):
        T = tables.setdefault('tcga', F7.Table('tcga')); self.T = T; k = j['kind']; N = len(T.groups); self.rows = None; self.zM = self.zR = None; self.blocks_shuf = None
        if k == 'real': self.y, _ = F7.load_real_y(DOC / f"v227/labels/{j['label']}.tsv", T.pidx, N)
        elif k == 'planted_pooled':
            pl = np.load(PD8 / 'planted_tcga.npz'); nm = j['meta']['name']; self.y = pl[nm + '__y'].astype(int); self.zM = pl[nm + '__zM'].astype(float); self.zR = pl[nm + '__zR'].astype(float)
        elif k == 'perm_pooled':
            _, rows = F7.load_real_y(DOC / f"v227/labels/{j['label']}.tsv", T.pidx, N); self.y = np.zeros(N, int); self.y[rows] = np.load(PD7 / 'permutations_v227.npz')[f"P3p__{j['k']}"].astype(int)
        else: raise ValueError(k)
        self.fold = np.load(j['fold_dir'] / 'folds' / f"{j['fold_file']}.npz"); self.Nloc = N; self.blocks = dict(T.mats); self.C = T.C; self.groups = T.groups

    def loc(self, idx): return np.asarray(idx)


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--mode', required=True); ap.add_argument('--job-index', type=int, default=0); ap.add_argument('--n-jobs', type=int, default=1)
    ap.add_argument('--xgb', action='store_true'); ap.add_argument('--device', default='cpu'); ap.add_argument('--list', action='store_true'); ap.add_argument('--count', action='store_true')
    ap.add_argument('--smoke-out', default=None); ap.add_argument('--niter', type=int, default=L.NITER); ap.add_argument('--only', default=None); ap.add_argument('--max-units', type=int, default=10 ** 9)
    ap.add_argument('--inner-jobs', type=int, default=int(os.environ.get('SLURM_CPUS_PER_TASK', 1))); a = ap.parse_args()
    U = units(a.mode)
    if a.list: print('\n'.join(F7.unit_id(*u) for u in U)); return
    if a.count: print(len(U), 'units,', sum(len(F7.groups_to_run(u[0], a.xgb)) for u in U), 'files'); return
    global PRED
    if a.smoke_out:
        if a.mode not in SMOKE_OK: sys.exit('refused: smoke runs are allowed for planted and k4 only')
        PRED = Path(a.smoke_out)
    else: guard(a.mode)
    tables, cur, ctx, done = {}, None, None, 0
    for k, (j, n, d, f) in enumerate(U):
        if k % a.n_jobs != a.job_index or (a.only and j['job'] != a.only) or done >= a.max_units: continue
        todo = [g for g in F7.groups_to_run(j, a.xgb) if not pred_path(a.mode, j, n, d, f, g, a.xgb).exists()]
        if not todo: continue
        if cur != j['job']: ctx = None; ctx = Ctx(j, tables); cur = j['job']
        for g in todo:
            p = pred_path(a.mode, j, n, d, f, g, a.xgb)
            if p.exists(): continue
            rec, _ = F7.run_unit(ctx, j, n, d, f, g, a.xgb, a.device, a.inner_jobs, a.niter); p.parent.mkdir(parents=True, exist_ok=True)
            tmp = p.with_suffix('.tmp'); pickle.dump(rec, open(tmp, 'wb')); tmp.rename(p); print(F7.unit_id(j, n, d, f), g, f"{rec['sec']:.0f}s", flush=True)
        done += 1


if __name__ == '__main__': main()
