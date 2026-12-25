#!/usr/bin/env python3
"""v227 fits (docs/PREREG_v227.md sections 5, 6, 11, 12). Writes predictions and inner scores, one file per job, size, draw, fold and row group. Prints no metric (L6).
Only scripts/score_pilot_v227.py and scripts/score_v227.py compute a score.

Modes (pilot, Freeze 1):
  p1   P1 noise: the 8 pilot real labels, pooled TCGA, sizes 250 (2 draws), 1000 (2 draws), 4000 (1 draw), 5 folds. Groups M (mRNA rows, real layers) and Fs (fused rows on SHUFFLED layers, NC1).
  p2s  P2 single-cancer planted gate: 56 labels (u 0 and 0.5, both kinds, draw 0), sizes 100 and 240, 5 folds. Groups M, F, O (oracle rows).
  p2p  P2 pooled TCGA planted gate: 14 labels (u 0, 0.5, 1), sizes 250 and 4000, folds 0 and 1. Groups M, F, O.
  p3s  P3 shuffled labels, single-cancer arm: 5 permutations per cancer of the u = 0 methylation label, size 240, 5 folds. Groups M, F.
  p3p  P3 shuffled labels, pooled arm: 3 permutations of the first real label, size 1000, folds 0 and 1. Groups M, F.
Modes (main study, need Freeze 2; fits already made in the pilot are reused, never refit):
  main_real, main_planted_pooled, main_planted_single, cptac_real, cptac_planted, tabpfn (S10, group T), m4p (shuffled labels at 250 and 4000, one permutation, folds 0 and 1).
Groups: M = MRNA, ENET_M, L2C_M, XGB_M.  F = LE, late_stack, ENET, L2C, XGB (+ the four heads).  O = ORACLE_M, ORACLE_F.  T = TABPFN_M, TABPFN (GPU).
--xgb runs only the XGB rows (and group T) and is meant for the A30 (--device cuda). Without --xgb the XGB rows are skipped.
Usage: python3 fit_v227.py --mode MODE --job-index I --n-jobs N [--xgb --device cuda]     (unit k of the flat list goes to worker k mod N)
       python3 fit_v227.py --mode MODE --list | --count
--smoke-out DIR writes to DIR and skips the freeze guard. It is allowed for the planted and shuffled-label modes only (a code check, never a pilot fit).
Refuses to run without docs/FREEZE_v227_pilot.md (pilot modes) or docs/FREEZE_v227.md (main modes), a matching .hash file, and the hashes of this file and of v227_lib.py inside the freeze text."""
import sys, os, json, time, pickle, argparse, hashlib
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import v227_lib as L

ROOT = Path('/mnt/disk/sajibacharjeedip/projects/MOSAIC')
if not ROOT.exists(): ROOT = Path('/projects/apruden_lab/sajib_mosaic')
DOC = ROOT / 'docs'; PD = ROOT / 'data/processed/v227'; PRED = ROOT / 'artifacts/v227'
PILOT_MODES = ('p1', 'p2s', 'p2p', 'p3s', 'p3p'); MAIN_MODES = ('main_real', 'main_planted_pooled', 'main_planted_single', 'cptac_real', 'cptac_planted', 'tabpfn', 'm4p')
REAL_SIZES = {250: 3, 500: 3, 1000: 2, 2000: 1, 4000: 1}; P1_SIZES = {250: 2, 1000: 2, 4000: 1}; CPTAC_SIZES = {100: 2, 300: 1, 800: 1}
SMOKE_OK = ('p2s', 'p2p', 'p3s')


# ---------------------------------------------------------------- freeze guard
def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def guard(mode):
    name = 'FREEZE_v227_pilot' if mode in PILOT_MODES else 'FREEZE_v227'
    f, h = DOC / f'{name}.md', DOC / f'{name}.hash'
    if not f.exists() or not h.exists(): sys.exit(f'refused: no {name}')
    if sha(f) != h.read_text().split()[0]: sys.exit('refused: freeze hash differs from the stored value')
    txt = f.read_text(); here = Path(__file__).parent
    for c in ('fit_v227.py', 'v227_lib.py'):
        if sha(here / c) not in txt: sys.exit(f'refused: scripts/{c} does not match the hash in the freeze')


# ---------------------------------------------------------------- job lists (fixed enumeration, no model output is read)
def _tasklist(): return json.loads((DOC / 'v227/tasklist_v227.json').read_text())
def _planted_meta(arm): return json.loads((DOC / f'v227/planted_{arm}_v227.json').read_text())['labels']


def jobs(mode):
    T = _tasklist(); out = []
    if mode == 'p1' or mode == 'main_real':
        sizes = P1_SIZES if mode == 'p1' else REAL_SIZES; labs = T['pilot_labels'] if mode == 'p1' else [t['label'] for t in T['tasks']]
        for lab in labs:
            out.append(dict(job=f'real__{lab}', arm='tcga', kind='real', label=lab, fold_file=f'real_{lab}', sizes=sizes, folds=list(range(5)), groups=['M', 'Fs'] if mode == 'p1' else ['M', 'F'],
                            shuffle=lab if mode == 'p1' else None, pilot=dict(mode='p1', groups=['M'], sizes=P1_SIZES) if mode == 'main_real' and lab in T['pilot_labels'] else None))
    elif mode in ('p2s', 'main_planted_single', 'tabpfn'):
        for m in _planted_meta('tcga'):
            if m['arm'] != 'single': continue
            if mode == 'p2s' and not (m['u'] == 0.0 or (m['u'] == 0.5 and m['draw'] == 0)): continue
            if mode == 'tabpfn' and not (m['u'] in (0.0, 0.5, 1.0) and m['draw'] == 0): continue
            sz = {100: 1, 240: 1} if mode != 'tabpfn' else {240: 1}
            out.append(dict(job=m['name'], arm='tcga', kind='planted_single', meta=m, fold_file='planted_' + m['name'], sizes=sz, folds=list(range(5)) if mode != 'tabpfn' else [0, 1, 2],
                            groups=['M', 'F', 'O'] if mode != 'tabpfn' else ['T'], shuffle=None,
                            pilot=dict(mode='p2s', groups=['M', 'F', 'O'], sizes=sz) if mode == 'main_planted_single' and (m['u'] == 0.0 or (m['u'] == 0.5 and m['draw'] == 0)) else None))
    elif mode in ('p2p', 'main_planted_pooled'):
        for m in _planted_meta('tcga'):
            if m['arm'] == 'single': continue
            pil = m['arm'] == 'pooled' and m['u'] in (0.0, 0.5, 1.0)
            if mode == 'p2p' and not pil: continue
            sz = {250: 1, 4000: 1} if mode == 'p2p' else {250: 1, 500: 1, 1000: 1, 2000: 1, 4000: 1}
            out.append(dict(job=m['name'], arm='tcga', kind='planted_pooled', meta=m, fold_file='planted_' + m['name'], sizes=sz, folds=[0, 1] if mode == 'p2p' else [0, 1, 2], groups=['M', 'F', 'O'], shuffle=None,
                            pilot=dict(mode='p2p', groups=['M', 'F', 'O'], sizes={250: 1, 4000: 1}, folds=[0, 1]) if mode == 'main_planted_pooled' and pil else None))
    elif mode == 'p3s':
        for m in _planted_meta('tcga'):
            if m['arm'] == 'single' and m['u'] == 0.0 and m['layer'] == 'meth' and m['draw'] == 0:
                for k in range(5): out.append(dict(job=f"perm__{m['name']}__{k}", arm='tcga', kind='perm_single', meta=m, k=k, fold_file='planted_' + m['name'], sizes={240: 1}, folds=list(range(5)), groups=['M', 'F'], shuffle=None))
    elif mode in ('p3p', 'm4p'):
        lab = T['pilot_labels'][0]; sz = {1000: 1} if mode == 'p3p' else {250: 1, 4000: 1}
        for k in range(3 if mode == 'p3p' else 1): out.append(dict(job=f'perm__{lab}__{k}', arm='tcga', kind='perm_pooled', label=lab, k=k, fold_file=f'real_{lab}', sizes=sz, folds=[0, 1], groups=['M', 'F'], shuffle=None))
    elif mode in ('cptac_planted', 'cptac_real'):
        if mode == 'cptac_planted':
            for m in _planted_meta('cptac'): out.append(dict(job=m['name'], arm='cptac', kind='planted_cptac', meta=m, fold_file='cptac_planted_' + m['name'], sizes=CPTAC_SIZES, folds=list(range(5)), groups=['M', 'F', 'O'], shuffle=None))
        else:
            rec = json.loads((DOC / 'v227/cptac_recount_v227.json').read_text())['detail']
            for nm in sorted(k for k, v in rec.items() if v.get('passes')): out.append(dict(job=f'cptac_real__{nm}', arm='cptac', kind='cptac_real', event=nm, fold_file='cptac_real_' + nm, sizes=CPTAC_SIZES, folds=list(range(5)), groups=['M', 'F'], shuffle=None))
    else: sys.exit(f'unknown mode {mode}')
    return out


def units(mode):
    U = []
    for j in jobs(mode):
        for n, nd in j['sizes'].items():
            for d in range(nd):
                for f in j['folds']: U.append((j, n, d, f))
    return U


def unit_id(j, n, d, f): return f"{j['job']}__n{n}_d{d}_f{f}"


def pred_path(mode, j, n, d, f, g, xgb):
    """Where a unit's file lives. A fit that the pilot already made is read from the pilot folder (never refit)."""
    pil = j.get('pilot'); m = mode
    if pil and g in pil['groups'] and n in pil['sizes'] and d < pil['sizes'][n] and f in pil.get('folds', range(5)): m = pil['mode']
    return PRED / m / j['job'] / f"{g}{'x' if xgb else ''}_n{n}_d{d}_f{f}.pkl"


def groups_to_run(j, xgb):
    return [g for g in j['groups'] if g in ('M', 'F', 'Fs') or (g == 'T' and xgb) or (g == 'O' and not xgb)]


# ---------------------------------------------------------------- data
class PermBlock:
    """A block whose rows are permuted lazily (shuffled layers, NC1). Reads the file in column chunks, so a 9 GB table is never held twice."""
    def __init__(self, base, perm): self.base, self.perm = base, np.asarray(perm); self.shape = base.shape
    def __getitem__(self, key):
        rows, cols = key; assert rows == slice(None), 'PermBlock supports X[:, cols] only'
        return np.asarray(self.base[:, cols])[self.perm]


class Table:
    def __init__(self, arm):
        self.arm = arm
        if arm == 'tcga': self.order = L.TCGA_BLOCKS; self.pre = ''; self.groups = np.load(PD / 'cancer.npy')
        else: self.order = L.CPTAC_BLOCKS; self.pre = 'cptac_'; self.groups = np.load(PD / 'cptac_cohort.npy')
        self.mats = {k: np.load(PD / f'{self.pre}{k}.npy', mmap_mode='r') for k in self.order}; self.C = L.onehot(self.groups)
        self.patients = np.load(PD / ('patients.npy' if arm == 'tcga' else 'cptac_patients.npy')); self.pidx = {p: i for i, p in enumerate(self.patients)}


def load_real_y(tsv, pidx, N):
    """Real label file (patient, cancer, label) to a full-table y with zeros outside the call set, and the global rows of the call set."""
    d = pd.read_csv(tsv, sep='\t'); rows = np.array([pidx[p] for p in d.patient]); y = np.zeros(N, int); y[rows] = d.label.values.astype(int); return y, rows


def cptac_event_y(root, event, pidx, N):
    ctask = json.loads((root / 'docs/v225/tasklist_v225.json').read_text())['tasks']; ds = []
    for t in ctask:
        if t['label_kind'] != 'driver' or f"{t['gene']}_{t['kind']}" != event: continue
        ds.append(pd.read_csv(root / f"docs/v225/labels/{t['task']}.tsv", sep='\t', dtype=str))
    d = pd.concat(ds); d = d[d.patient.isin(pidx)]; rows = np.array([pidx[p] for p in d.patient]); y = np.zeros(N, int); y[rows] = d.label.eq('pos').astype(int).values; return y, rows


class Ctx:
    """Everything one job needs: blocks (local table), cancer one-hot, labels, oracle directions, fold file, and the map from global row ids to local rows."""
    def __init__(self, j, tables):
        T = tables[j['arm']] if j['arm'] in tables else tables.setdefault(j['arm'], Table(j['arm'])); self.T = T; k = j['kind']; N = len(T.groups); self.rows = None; self.zM = self.zR = None
        if k == 'real': self.y, _ = load_real_y(DOC / f"v227/labels/{j['label']}.tsv", T.pidx, N)
        elif k in ('planted_pooled', 'planted_single', 'planted_cptac'):
            pl = np.load(PD / ('planted_tcga.npz' if j['arm'] == 'tcga' else 'planted_cptac.npz')); nm = j['meta']['name']; self.y = pl[nm + '__y'].astype(int); self.zM = pl[nm + '__zM'].astype(float); self.zR = pl[nm + '__zR'].astype(float)
            if k == 'planted_single': self.rows = pl[nm + '__rows']
        elif k == 'perm_single':
            pl = np.load(PD / 'planted_tcga.npz'); nm = j['meta']['name']; self.rows = pl[nm + '__rows']; self.y = np.load(PD / 'permutations_v227.npz')[f"P3s__{nm}__{j['k']}"].astype(int)
            assert len(self.y) == len(self.rows)
        elif k == 'perm_pooled':
            _, rows = load_real_y(DOC / f"v227/labels/{j['label']}.tsv", T.pidx, N); self.y = np.zeros(N, int); self.y[rows] = np.load(PD / 'permutations_v227.npz')[f"P3p__{j['k']}"].astype(int)
        elif k == 'cptac_real': self.y, _ = cptac_event_y(ROOT, j['event'], T.pidx, N)
        self.fold = np.load(PD / 'folds' / f"{j['fold_file']}.npz"); self.Nloc = len(self.rows) if self.rows is not None else N
        if self.rows is not None:
            self.blocks = {b: np.asarray(T.mats[b][self.rows]) for b in T.order}; self.C = None; self.groups = T.groups[self.rows]
        else:
            self.blocks = dict(T.mats); self.C = T.C; self.groups = T.groups
        self.blocks_shuf = None
        if j.get('shuffle'):
            perm = np.load(PD / 'permutations_v227.npz')[f"P1__{j['shuffle']}"]; self.blocks_shuf = {b: (v if b == 'mrna' else PermBlock(v, perm)) for b, v in self.blocks.items()}

    def loc(self, idx):
        idx = np.asarray(idx)
        if self.rows is None: return idx
        p = np.searchsorted(self.rows, idx); assert (self.rows[p] == idx).all(); return p


# ---------------------------------------------------------------- the two extra row families
def oracle_rows(zM, zR, C, y, tr, te):
    """Balanced logistic regression on the true mRNA direction (ORACLE_M) and on the true mRNA and layer-only directions (ORACLE_F). The cancer-type block is added in pooled arms."""
    from sklearn.linear_model import LogisticRegression
    out = {}
    for name, cols in (('ORACLE_M', [zM]), ('ORACLE_F', [zM, zR])):
        X = np.column_stack(cols + ([C] if C is not None else [])); m = LogisticRegression(class_weight='balanced', max_iter=2000).fit(X[tr], y[tr]); out[name] = (m.predict_proba(X[te]), float('nan'))
    return out


def tabpfn_rows(blocks, C, y, tr, te, order, device):
    """TabPFN-Wide as in v222 analysis 1 (scripts/run_deep_baselines_v193.tabpfnwide_fit): wide-v2-5k on the prefiltered blocks side by side, no tuning. TABPFN_M uses the mRNA block alone."""
    from tabpfnwide.classifier import TabPFNWideClassifier
    pf = L.prefilter(blocks, tr, order); out = {}
    for name, cols in (('TABPFN_M', ['mrna']), ('TABPFN', list(order))):
        X = np.hstack([pf[o] for o in cols] + ([C] if C is not None else [])); clf = TabPFNWideClassifier(model_name='wide-v2-5k', device=device); clf.fit(X[tr], y[tr])
        p = clf.predict_proba(X[te]); out[name] = (p, float('nan'))
    return out


def run_unit(ctx, j, n, d, f, g, xgb, device, njobs, niter):
    fo = ctx.fold; te_g = fo[f'te_f{f}']; order_g = fo[f'order_f{f}_d{d}']; tr_g = np.sort(order_g[:n]); assert n <= len(order_g) and not (set(tr_g) & set(te_g))
    tr, te = ctx.loc(tr_g), ctx.loc(te_g); y = ctx.y; t0 = time.time()
    if g == 'O': rows = oracle_rows(ctx.zM, ctx.zR, ctx.C, y, tr, te)
    elif g == 'T': rows = tabpfn_rows(ctx.blocks, ctx.C, y, tr, te, ctx.T.order, device)
    else:
        blocks = ctx.blocks_shuf if g == 'Fs' else ctx.blocks
        rows = L.fit_fold(blocks, ctx.C, y, tr, te, f, 'M' if g == 'M' else 'F', ctx.T.order, device=device, n_jobs=njobs, niter=niter, xgb_only=xgb)
    return dict(job=j['job'], size=n, draw=d, fold=f, group=g, xgb=xgb, device=device, te=te_g, y_te=y[te], rows=rows, sec=time.time() - t0, niter=niter), tr_g


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--mode', required=True); ap.add_argument('--job-index', type=int, default=0); ap.add_argument('--n-jobs', type=int, default=1)
    ap.add_argument('--xgb', action='store_true'); ap.add_argument('--device', default='cpu'); ap.add_argument('--list', action='store_true'); ap.add_argument('--count', action='store_true')
    ap.add_argument('--smoke-out', default=None); ap.add_argument('--niter', type=int, default=L.NITER); ap.add_argument('--only', default=None); ap.add_argument('--max-units', type=int, default=10 ** 9)
    ap.add_argument('--inner-jobs', type=int, default=int(os.environ.get('SLURM_CPUS_PER_TASK', 1))); a = ap.parse_args()
    U = units(a.mode)
    if a.list: print('\n'.join(unit_id(*u) for u in U)); return
    if a.count: print(len(U), 'units,', sum(len(groups_to_run(u[0], a.xgb)) for u in U), 'files'); return
    global PRED
    if a.smoke_out:
        if a.mode not in SMOKE_OK: sys.exit('refused: smoke runs are allowed for planted and shuffled-label modes only')
        PRED = Path(a.smoke_out)
    else: guard(a.mode)
    tables, cur, ctx, done = {}, None, None, 0
    for k, (j, n, d, f) in enumerate(U):
        if k % a.n_jobs != a.job_index or (a.only and j['job'] != a.only) or done >= a.max_units: continue
        todo = [g for g in groups_to_run(j, a.xgb) if not pred_path(a.mode, j, n, d, f, g, a.xgb).exists()]
        if not todo: continue
        if cur != j['job']: ctx = None; ctx = Ctx(j, tables); cur = j['job']
        for g in todo:
            p = pred_path(a.mode, j, n, d, f, g, a.xgb)
            if p.exists(): continue
            rec, tr_g = run_unit(ctx, j, n, d, f, g, a.xgb, a.device, a.inner_jobs, a.niter); p.parent.mkdir(parents=True, exist_ok=True)
            tmp = p.with_suffix('.tmp'); pickle.dump(rec, open(tmp, 'wb')); tmp.rename(p)
            print(unit_id(j, n, d, f), g, f"{rec['sec']:.0f}s", flush=True)
        done += 1


if __name__ == '__main__': main()
