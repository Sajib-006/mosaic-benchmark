#!/usr/bin/env python3
"""v221 A4b spike-in simulation, a clean rerun of v219 A4 (docs/PREREG_v221_A4b.md). In-job planting: no synthetic set is written to disk.

The plant is a rank-shift reassignment (prereg section 4). For each planted column the set of values never changes. Only which patient
holds which value changes: patients are ordered by their own normal score plus a class-1 shift, and the column's sorted values are handed
back in that order. NaN cells, the floor mass, the ceiling mass and (methylation) exact 0.0 and 1.0 cells are frozen.

build(name) returns (blocks, y, ids) for a name sb_<cohort>_<mech>_<auc3>_<rep>. It loads the parent set, replaces the label with the random
classes of the plant file, plants the signal into the arrays in memory and checks the result against the plant file (y hash, oracle AUC).
`python spike_v221.py --calibrate` draws classes and genes, bisects the strengths, runs the leak gates G1 to G5, the positive control (v219
plant), the negative control (null classes) and the null identity check, and writes artifacts/spike_v221/plant_spec.json and gates_v221.json.
Null tasks are not rerun: they map to the v219 s_*_null_* tasks (prereg change 11).
"""
import json, hashlib, os, sys, argparse, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy.special import ndtri

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bench_data_v193 as BD
import spike_v219 as S19
import gates_v221 as G

ROOT = BD.ROOT
SETS_DIR = BD.B / 'sets'
SPEC_PATH = ROOT / 'artifacts/spike_v221/plant_spec.json'
GATES_PATH = ROOT / 'artifacts/spike_v221/gates_v221.json'
V219_SPEC = ROOT / 'docs/mech_v219/plant_spec_v219.json'
V219_RESULTS = ROOT / 'artifacts/bench_v193/simple'
CPG_PATH = ROOT / 'data/raw/pad_v210/cpg_gene_map.tsv.gz'
FREEZE_A4 = ROOT / 'docs/FREEZE_v221_A4.md'
VERSION = 'v221'

COH, PARENT, MECH, AUCS, REPS, FRAC1 = S19.COH, S19.PARENT, S19.MECH, S19.AUCS, S19.REPS, S19.FRAC1
N_EPI, N_PROG, N_NEIGH, CAP_BP, EPI_BETA, ECHO_SHARE, TOL = S19.N_EPI, S19.N_PROG, S19.N_NEIGH, S19.CAP_BP, S19.EPI_BETA, S19.ECHO_SHARE, S19.TOL
DRV_FLOOR_MAX = 0.02      # change 7
GENE_FLOOR_MAX = 0.50     # change 8 (program and echo genes)
MIN_VIS_PROBES = 3        # change 6
MIN_EPI_POOL, MIN_DRV_POOL = 300, 50   # K1
tok, seed_of, gkey, sha_arr, auc, solve = S19.tok, S19.seed_of, S19.gkey, S19.sha_arr, S19.auc, S19.solve


# ---------------------------------------------------------------- names
def task_list(stage=None):
    """The 108 planted tasks: (name, cohort, mech, auc, rep). Stage 1 = oracle AUC 0.97 (27 tasks), stage 2 = the other 81."""
    out = []
    for c in COH:
        for m in MECH[:3]:
            for a in AUCS:
                for r in range(REPS):
                    st = 1 if a == 0.97 else 2
                    if stage is None or stage == st: out.append((f'sb_{c}_{m}_{tok(a)}_{r}', c, m, a, r))
    return out


def null_tasks():
    """The 9 null tasks are reused from v219 (bit-identical data), so they keep their v219 names."""
    return [(f's_{c}_null_000_{r}', c, 'null', None, r) for c in COH for r in range(REPS)]


def parse(name):
    p = name.split('_')
    assert p[0] == 'sb' and len(p) == 5 and p[1] in COH and p[2] in MECH[:3], name
    return p[1], p[2], int(p[3]) / 100, int(p[4])


def ysha(y):
    return hashlib.sha256('\n'.join(y).encode()).hexdigest()


# ---------------------------------------------------------------- the plant (prereg section 4)
def frozen_mask(x, omic):
    """Amendment A1 item 2: NaN cells; every exact zero (whatever the column min is); every cell equal to the column min or max (even if it
    occurs once); for methylation also cells exactly 1.0. (The first draft froze min and max mass only when it occurred 2 or more times,
    which left the zeros of 2,912 PRAD columns with a negative min movable.)"""
    x = np.asarray(x); nan = np.isnan(x); fr = nan | (x == 0); v = x[~nan]
    if v.size: fr |= (x == v.min()) | (x == v.max())
    if omic == 'meth': fr |= (x == 1.0)
    return fr


class ColPlan:
    """Fixed parts of one column's rank shift: movable cells A, their sorted values, normal scores z (ranks with ties broken by patient index)."""
    __slots__ = ('A', 'sv', 'z', 'c1')

    def __init__(self, x, omic, in1):
        x = np.asarray(x, np.float32); fr = frozen_mask(x, omic); A = np.flatnonzero(~fr); vals = x[A]
        o = np.lexsort((A, vals)); rank = np.empty(len(A)); rank[o] = np.arange(1, len(A) + 1)
        self.A = A; self.sv = vals[o]; self.z = ndtri((rank - 0.5) / max(len(A), 1)); self.c1 = in1[A].astype(float)

    def apply(self, x, s, sign):
        out = np.array(x, np.float32, copy=True)
        if s == 0 or len(self.A) < 2: return out
        t = self.z + (s * sign) * self.c1
        order = np.lexsort((self.A, self.z, t))      # by t, ties by z, then by patient index
        out[self.A[order]] = self.sv                 # smallest value to the first patient in that order
        return out


def rank_shift(x, rows1, s, sign, omic='mrna'):
    """One column, class-1 rows rows1, shift s (normal-score units), sign +1 or -1. float32 in, float32 out."""
    x = np.asarray(x, np.float32); in1 = np.zeros(len(x), bool); in1[np.asarray(rows1, int)] = True
    return ColPlan(x, omic, in1).apply(x, s, sign)


def shift_block(X, idx, plans, svec, signs):
    out = np.empty((X.shape[0], len(idx)), np.float32)
    for k, j in enumerate(idx): out[:, k] = plans[k].apply(X[:, j], svec[k], signs[k])
    return out


# ---------------------------------------------------------------- parent helpers
def prefilter_keep(X, tr):
    """Index form of bench_data_v193.prefilter for one omic (same operations, same order): median fill from the rows tr, keep the
    PREFILTER most variable columns over tr."""
    med = np.nanmedian(X[tr], axis=0); med = np.where(np.isnan(med), 0, med); Xf = np.where(np.isnan(X), med, X)
    v = Xf[tr].var(0); return np.argsort(-v)[:BD.PREFILTER] if X.shape[1] > BD.PREFILTER else np.arange(X.shape[1])


def floor_share(X):
    """Per column: share of patients in the floor mass, frozen under A1 (cells equal to the column min, or exactly 0)."""
    with np.errstate(all='ignore'):
        lo = np.nanmin(X, 0)
    return ((X == lo[None, :]) | (X == 0)).sum(0) / X.shape[0]


class Parent(S19.Parent):
    """v219 Parent plus visibility (change 5), floor share (changes 7, 8) and the promoter map read from this module's CPG_PATH."""
    def __init__(self, z):
        super().__init__(z); self._vis = {}; self._floor = None

    def visible(self, omic):
        if omic not in self._vis:
            X = self.mrna if omic == 'mrna' else self.meth; m = np.zeros(X.shape[1], bool)
            m[prefilter_keep(X, np.arange(X.shape[0]))] = True; self._vis[omic] = m
        return self._vis[omic]

    def floor(self):
        if self._floor is None: self._floor = floor_share(self.mrna)
        return self._floor

    def promoter(self):
        if self._prom is None:
            cm = pd.read_csv(CPG_PATH, sep='\t', dtype=str)
            cm = cm[cm.promoter.astype(str) == 'True']; cm = cm.rename(columns={'entrez': 'e0', 'symbol': 'entrez'})
            pidx = pd.Series(np.arange(len(self.pcols)), index=self.pcols)
            cm = cm[cm.cg.isin(pidx.index) & cm.entrez.isin(self.col_of)]
            cm = cm.assign(j=pidx.reindex(cm.cg).to_numpy()).drop_duplicates(['entrez', 'j'])
            self._prom = {e: np.sort(g.j.to_numpy()) for e, g in cm.groupby('entrez')}
        return self._prom


def copy_parent(P, meth=True):
    Q = Parent.__new__(Parent); Q.__dict__.update(P.__dict__); Q.mrna = P.mrna.copy(); Q.meth = P.meth.copy() if meth else P.meth
    return Q


# ---------------------------------------------------------------- pools (prereg 9.1 item 4)
def driver_pool(P):
    """v219 pool (middle 50 percent of median and SD, positioned, 5th nearest neighbour within 2 Mb) plus: gene visible, gene floor share
    at most 0.02, and all 5 neighbours visible (change 5 applies to every planted column)."""
    chrom, mid, sym = P.pos(); vis = P.visible('mrna'); fs = P.floor()
    ok = np.isfinite(P.med) & np.isfinite(P.sd)
    lo_m, hi_m = np.percentile(P.med[ok], [25, 75]); lo_s, hi_s = np.percentile(P.sd[ok], [25, 75])
    cand = np.where(ok & (P.med >= lo_m) & (P.med <= hi_m) & (P.sd >= lo_s) & (P.sd <= hi_s) & (chrom > 0) & vis & (fs <= DRV_FLOOR_MAX))[0]
    keep = []
    for gi in cand:
        nb, d = S19.nearest(gi, chrom, mid, sym)
        if len(nb) == N_NEIGH and d[-1] <= CAP_BP and vis[nb].all(): keep.append(gi)
    return np.array(keep, int)


def program_pool(P):
    return np.where(np.isfinite(P.sd) & (P.sd > 1e-6) & P.visible('mrna') & (P.floor() <= GENE_FLOOR_MAX))[0]


def epi_pool(P):
    """Genes with an mRNA column that is visible with floor share at most 0.50, at least 3 visible promoter probes, and median (over
    patients) of the mean visible-promoter beta below 0.2. Returns (sorted genes, {gene: visible probe idx}, count with 3 visible probes)."""
    prom = P.promoter(); vm = P.visible('meth'); vr = P.visible('mrna'); fs = P.floor(); pool, vprom, n3 = [], {}, 0
    for e, j in prom.items():
        jv = j[vm[j]]
        if len(jv) < MIN_VIS_PROBES: continue
        n3 += 1; ci = P.col_of[e]
        if not vr[ci] or fs[ci] > GENE_FLOOR_MAX: continue
        if float(np.nanmedian(np.nanmean(P.meth[:, jv], 1))) < EPI_BETA: pool.append(e); vprom[e] = jv
    return sorted(pool), vprom, n3


def draw(P, c, m, r, cache):
    """Same seed and same first draw (class-1 ids) as v219; then the v221 pools."""
    seed = seed_of(c, m, r); rng = np.random.default_rng(seed); n = len(P.ids)
    k = int(round(FRAC1 * n)); c1 = np.sort(rng.choice(n, k, replace=False))
    g = {'cohort': c, 'mech': m, 'rep': r, 'seed': seed, 'parent': PARENT[c], 'n': n, 'ids_sha256': sha_arr(P.ids), 'class1_ids': P.ids[c1].tolist()}
    if m == 'driver':
        if 'dpool' not in cache: cache['dpool'] = driver_pool(P)
        if len(cache['dpool']) < MIN_DRV_POOL: raise RuntimeError(f'K1: driver pool {len(cache["dpool"])} < {MIN_DRV_POOL} ({c})')
        gi = int(rng.choice(cache['dpool'])); chrom, mid, sym = P.pos(); nb, d = S19.nearest(gi, chrom, mid, sym)
        g.update(gene=P.mcols[gi], symbol=str(sym[gi]), neighbors=P.mcols[nb].tolist(), neighbor_dist_bp=[float(x) for x in d],
                 floor_share=float(P.floor()[gi]))
    elif m == 'epigenetic':
        if 'epool' not in cache: cache['epool'] = epi_pool(P)
        pool, vprom, n3 = cache['epool']
        if len(pool) < MIN_EPI_POOL: raise RuntimeError(f'K1: epigenetic pool {len(pool)} < {MIN_EPI_POOL} ({c}; genes with 3 visible probes {n3})')
        genes = [str(x) for x in rng.choice(np.array(pool), N_EPI, replace=False)]
        g.update(genes=genes, probes={e: P.pcols[vprom[e]].tolist() for e in genes})
        g['n_probes'] = int(len(epi_groups(P, g)[0]))
    elif m == 'program':
        if 'ppool' not in cache: cache['ppool'] = program_pool(P)
        gi = rng.choice(cache['ppool'], N_PROG, replace=False); sg = rng.choice([-1, 1], N_PROG)
        g.update(genes=P.mcols[gi].tolist(), signs=[int(s) for s in sg])
    return g


def y_of(P, g):
    return np.where(np.isin(P.ids, g['class1_ids']), '1', '0')


# ---------------------------------------------------------------- plants per mechanism (same code for calibration and build)
def _z(P, idx, X):
    return (X - P.mu[idx]) / np.where(P.sd[idx] > 1e-8, P.sd[idx], 1.0)


def epi_groups(P, g):
    """Visible promoter probes only (change 6): (sorted unique meth idx, per-gene positions into that list)."""
    pix = {c: i for i, c in enumerate(P.pcols)} if not hasattr(P, '_pix') else P._pix
    P._pix = pix
    js = [np.array([pix[p] for p in g['probes'][e]], int) for e in g['genes']]
    allj = np.unique(np.concatenate(js)); pos = {int(j): k for k, j in enumerate(allj)}
    return allj, [np.array([pos[int(j)] for j in jj]) for jj in js]


def planted_idx(P, g):
    """{omic: column idx} of the planted columns of a group."""
    m = g['mech']
    if m == 'driver': return {'mrna': np.array([P.col_of[g['gene']]] + [P.col_of[c] for c in g['neighbors']])}
    if m == 'program': return {'mrna': np.array([P.col_of[c] for c in g['genes']])}
    if m == 'epigenetic': return {'mrna': np.array([P.col_of[c] for c in g['genes']]), 'meth': epi_groups(P, g)[0]}
    return {}


class GroupPlant:
    """Rank-shift plans of one group (built once from the parent, reused for every strength)."""
    def __init__(self, P, g):
        self.P, self.g = P, g; y = y_of(P, g); self.y01 = (y == '1').astype(int); in1 = self.y01 == 1; self.idx = planted_idx(P, g); m = g['mech']
        self.mplans = [ColPlan(P.mrna[:, j], 'mrna', in1) for j in self.idx['mrna']]
        if m == 'epigenetic':
            self.bplans = [ColPlan(P.meth[:, j], 'meth', in1) for j in self.idx['meth']]; self.grp = epi_groups(P, g)[1]

    def driver(self, delta):
        k = len(self.idx['mrna']); return shift_block(self.P.mrna, self.idx['mrna'], self.mplans, delta * np.r_[1.0, [0.5] * (k - 1)], np.ones(k))

    def program(self, e):
        k = len(self.idx['mrna']); return shift_block(self.P.mrna, self.idx['mrna'], self.mplans, np.full(k, e), np.asarray(self.g['signs'], float))

    def meth(self, gg):
        k = len(self.idx['meth']); return shift_block(self.P.meth, self.idx['meth'], self.bplans, np.full(k, gg), np.ones(k))

    def echo(self, mm):
        k = len(self.idx['mrna']); return shift_block(self.P.mrna, self.idx['mrna'], self.mplans, np.full(k, mm), -np.ones(k))

    # oracle scores
    def s_driver(self, X): return X[:, 0]
    def s_program(self, X): return np.nanmean(_z(self.P, self.idx['mrna'], X) * np.asarray(self.g['signs'], float)[None, :], 1)
    def s_meth(self, B): return np.nanmean(np.column_stack([np.nanmean(B[:, k], 1) for k in self.grp]), 1)
    def s_echo(self, X): return -np.nanmean(_z(self.P, self.idx['mrna'], X), 1)


def best_f1(y01, s):
    """Best-threshold macro-F1 of a score (class 1 = high score), in sample: the oracle macro-F1 ceiling of a task (K5)."""
    s = np.asarray(s, float); s = np.where(np.isnan(s), np.nanmedian(s), s); y01 = np.asarray(y01, int)
    o = np.argsort(-s, kind='mergesort'); ss, yy = s[o], y01[o]; n1 = yy.sum(); n0 = len(yy) - n1
    cut = np.r_[np.flatnonzero(np.diff(ss) != 0) + 1, len(ss)]           # predict class 1 for the top `cut` patients (whole tie groups)
    tp = np.cumsum(yy)[cut - 1]; k = cut; fp = k - tp; fn = n1 - tp; tn = n0 - fp
    f1a = 2 * tp / np.maximum(2 * tp + fp + fn, 1); f1b = 2 * tn / np.maximum(2 * tn + fn + fp, 1)
    allzero = 0.5 * (0.0 + 2 * n0 / (2 * n0 + n1))
    return float(max(allzero, ((f1a + f1b) / 2).max()))


# ---------------------------------------------------------------- calibration of one group at all strengths
def calibrate_group(P, g, gp=None):
    gp = gp or GroupPlant(P, g); y01 = gp.y01; out = {}; m = g['mech']
    for a in AUCS:
        t = {'target_auc': a, 'stage': 1 if a == 0.97 else 2}
        if m == 'driver':
            f = lambda d: auc(y01, gp.s_driver(gp.driver(d))); d, v = solve(f, a, 0.0, 1.0)
            t.update(delta=d, oracle_auc=v, oracle_f1_ceiling=best_f1(y01, gp.s_driver(gp.driver(d))))
        elif m == 'program':
            f = lambda e: auc(y01, gp.s_program(gp.program(e))); e, v = solve(f, a, 0.0, 1.0)
            t.update(e=e, oracle_auc=v, oracle_f1_ceiling=best_f1(y01, gp.s_program(gp.program(e))))
        elif m == 'epigenetic':
            f = lambda gg: auc(y01, gp.s_meth(gp.meth(gg))); gg, v = solve(f, a, 0.0, 1.0)
            ta = 0.5 + ECHO_SHARE * (a - 0.5)
            fm = lambda mm: auc(y01, gp.s_echo(gp.echo(mm))); mm, vm = solve(fm, ta, 0.0, 1.0)
            t.update(g=gg, m=mm, oracle_auc=v, echo_target_auc=ta, echo_oracle_auc=vm, oracle_f1_ceiling=best_f1(y01, gp.s_meth(gp.meth(gg))))
            if abs(vm - ta) > TOL: raise RuntimeError(f'K1: echo off target {g["cohort"]} {a}: {vm}')
        if abs(t['oracle_auc'] - a) > TOL: raise RuntimeError(f'K1: calibration off target {g["cohort"]} {m} {a}: {t["oracle_auc"]}')
        out[tok(a)] = t
    return out


# ---------------------------------------------------------------- applying a plant to full arrays, in place
def apply(P, g, t):
    """Plant into P.mrna and P.meth in place. Returns (y, oracle dict). mu/sd for z scores come from the parent (unchanged by the plant)."""
    gp = GroupPlant(P, g); y = y_of(P, g); y01 = gp.y01; m = g['mech']; orc = {}; idx = gp.idx
    if m == 'driver':
        X = gp.driver(t['delta']); P.mrna[:, idx['mrna']] = X; orc['oracle_auc'] = auc(y01, P.mrna[:, idx['mrna'][0]])
    elif m == 'program':
        X = gp.program(t['e']); P.mrna[:, idx['mrna']] = X; orc['oracle_auc'] = auc(y01, gp.s_program(P.mrna[:, idx['mrna']]))
    elif m == 'epigenetic':
        B = gp.meth(t['g']); X = gp.echo(t['m']); P.meth[:, idx['meth']] = B; P.mrna[:, idx['mrna']] = X
        orc['oracle_auc'] = auc(y01, gp.s_meth(P.meth[:, idx['meth']])); orc['echo_oracle_auc'] = auc(y01, gp.s_echo(P.mrna[:, idx['mrna']]))
    return y, orc


# ---------------------------------------------------------------- spec file and guards
def spec_sha():
    return hashlib.sha256(SPEC_PATH.read_bytes()).hexdigest()


def guard_a4():
    if os.environ.get('SPIKE_V221_NOGUARD') == '1': return
    if not FREEZE_A4.exists(): raise SystemExit(f'REFUSED: {FREEZE_A4} is missing (A4b is not frozen)')
    if not SPEC_PATH.exists(): raise SystemExit('REFUSED: artifacts/spike_v221/plant_spec.json is missing')
    if spec_sha() not in FREEZE_A4.read_text(): raise SystemExit('REFUSED: plant_spec.json hash is not the one in FREEZE_v221_A4.md')


def build(name):
    """Returns (blocks, y, ids) for an sb_* name."""
    guard_a4()
    spec = json.loads(SPEC_PATH.read_text()); c, m, a, r = parse(name)
    g = spec['groups'][gkey(c, m, r)]; t = spec['tasks'][name]
    z = np.load(SETS_DIR / f'{g["parent"]}.npz', allow_pickle=True); P = Parent(z)
    if sha_arr(P.ids) != g['ids_sha256']: raise SystemExit(f'STOP: parent patient list differs from the plant file for {name}')
    y, orc = apply(P, g, t)
    if ysha(y) != t['y_sha256']: raise SystemExit(f'STOP: label hash differs for {name}')
    for k in ('oracle_auc', 'echo_oracle_auc'):
        if k in orc and abs(orc[k] - t[k]) > 0.001: raise SystemExit(f'STOP: {k} {orc[k]:.4f} differs from the plant file {t[k]:.4f} for {name}')
    return {'mrna': P.mrna, 'meth': P.meth, 'mirna': P.mirna}, y, P.ids


# ---------------------------------------------------------------- checks run inside calibration
def multiset_check(P, Q, idx):
    """T1/T2 on real data: every planted column keeps its sorted values and its frozen cells (bit-identical)."""
    ok = True
    for o, jj in idx.items():
        A, B = (P.mrna, Q.mrna) if o == 'mrna' else (P.meth, Q.meth)
        for j in jj:
            a, b = A[:, j], B[:, j]
            ok &= bool(np.array_equal(np.sort(a), np.sort(b), equal_nan=True) and np.array_equal(frozen_mask(a, o), frozen_mask(b, o))
                       and np.array_equal(a[frozen_mask(a, o)], b[frozen_mask(a, o)], equal_nan=True))
    return ok


def null_identity(P, c, r, v219spec, folds_ref=None):
    """Change 11: the v221 null build equals the v219 null build (arrays, y hash, fold hash). The v219 null is the parent with the v219
    classes; the v221 draw with the same seed gives the classes here. folds_ref: test idx per fold (0 to 4) read from the stored v219 rows."""
    name = f's_{c}_null_000_{r}'; g = draw(P, c, 'null', r, {}); y = y_of(P, g)
    g19 = v219spec['groups'][gkey(c, 'null', r)]; y19 = np.where(np.isin(P.ids, g19['class1_ids']), '1', '0')
    f21 = G.fold_list(y); f19 = G.fold_list(y19)
    fh = lambda F: hashlib.sha256(json.dumps([(a.tolist(), b.tolist()) for a, b in F]).encode()).hexdigest()
    out = {'y_sha256_v221': ysha(y), 'y_sha256_v219_spec': v219spec['tasks'][name]['y_sha256'], 'fold_sha256_v221': fh(f21), 'fold_sha256_v219': fh(f19),
           'class1_equal': g['class1_ids'] == g19['class1_ids'], 'arrays': 'parent arrays, no plant in either version'}
    ok = out['y_sha256_v221'] == out['y_sha256_v219_spec'] and out['fold_sha256_v221'] == out['fold_sha256_v219'] and out['class1_equal']
    if folds_ref is not None:
        out['stored_v219_test_idx_match'] = all(np.array_equal(np.sort(f21[k][1]), np.sort(folds_ref[k])) for k in range(len(folds_ref)))
        ok &= out['stored_v219_test_idx_match']
    out['pass'] = bool(ok); return out


def stored_test_idx(name):
    """Test idx of folds 0 to 4 from the stored v219 pred files of a null task (None if not there)."""
    d = V219_RESULTS / name
    if not (d / 'pred_fold0.csv').exists(): return None
    out = []
    for k in range(5):
        p = pd.read_csv(d / f'pred_fold{k}.csv'); out.append(np.unique(p.idx.to_numpy()))
    return out


# ---------------------------------------------------------------- gates for one task
def ref_idx(n_cols, exclude, k=200, seed=2026):
    rng = np.random.default_rng(seed); pool = np.setdiff1d(np.arange(n_cols), np.asarray(exclude, int)); return np.sort(rng.choice(pool, min(k, len(pool)), replace=False))


def parent_block(P, idx):
    return np.column_stack([(P.mrna if o == 'mrna' else P.meth)[:, jj] for o, jj in idx.items()])


def gate_task(P, Q, idx, y01, folds, oracle, lim, with_g2=True, with_g4=True, with_g5=True, null=False, log=None):
    """Gates on one task (A1.5). P = parent, Q = planted copy, idx = {omic: planted columns}, lim = twin limits of the group.
    Gates: G1, G3 (task level, null limits from 20 random-class twins), G4. G2 (A1 matched null) is descriptive only."""
    res = {}; t0 = time.time()
    g1 = {}
    for o, jj in idx.items():
        Xp, X0 = (Q.mrna, P.mrna) if o == 'mrna' else (Q.meth, P.meth)
        ref = ref_idx(X0.shape[1], jj); g1[o] = G.g1(Xp[:, jj], X0[:, jj], o, y01, X0[:, ref])
    res['G1'] = {'pass': all(v['pass'] for v in g1.values()), 'by_omic': g1}
    Xp = np.column_stack([(Q.mrna if o == 'mrna' else Q.meth)[:, jj] for o, jj in idx.items()])
    X0 = np.column_stack([(P.mrna if o == 'mrna' else P.meth)[:, jj] for o, jj in idx.items()])
    if with_g2: res['G2_descriptive'] = G.g2(Xp, X0, y01, folds, oracle, oracle_part=not null)
    res['G3'] = G.g3(Xp, y01, folds, oracle, lim)
    if with_g4: res['G4'] = G.g4(P, Q, idx, folds, prefilter_keep)
    if with_g5:
        g5 = {}
        for o, jj in idx.items():
            Xq = Q.mrna if o == 'mrna' else Q.meth; ref = ref_idx(Xq.shape[1], jj, seed=2027); g5[o] = G.g5(Xq[:, jj], y01, Xq[:, ref])
        res['G5_reported'] = g5
    gates = ['G1', 'G3'] + (['G4'] if with_g4 else [])
    res['pass'] = bool(all(res[k]['pass'] for k in gates)); res['seconds'] = round(time.time() - t0, 1)
    return res


# ---------------------------------------------------------------- calibration main
def calibrate(cohorts, out, gates_out, log=print, controls=True):
    guard_off = os.environ.get('SPIKE_V221_NOGUARD'); os.environ['SPIKE_V221_NOGUARD'] = '1'
    spec = {'version': VERSION, 'plant': 'rank-shift reassignment', 'frac1': FRAC1, 'tolerance': TOL, 'aucs': AUCS, 'pools': {}, 'groups': {}, 'tasks': {},
            'null_tasks': {}, 'unit_tests': {}}
    gates = {'version': VERSION, 'amendment': 'A1 with A1.5', 'tasks': {}, 'positive_control': {}, 'negative_control': {}, 'null_identity': {}, 'twin_limits': {}, 'K1': None}
    v219 = json.loads(V219_SPEC.read_text()) if V219_SPEC.exists() else None
    out.parent.mkdir(parents=True, exist_ok=True); gates_out.parent.mkdir(parents=True, exist_ok=True)

    def save():
        out.write_text(json.dumps(spec, indent=1)); gates_out.write_text(json.dumps(gates, indent=1, default=float))

    try:
        for c in cohorts:
            t0 = time.time(); z = np.load(SETS_DIR / f'{PARENT[c]}.npz', allow_pickle=True); P = Parent(z); cache = {}
            log(f'{c}: parent {PARENT[c]} n={len(P.ids)} mrna={P.mrna.shape} meth={P.meth.shape} load {time.time() - t0:.0f}s', flush=True)
            vm, vr = P.visible('meth'), P.visible('mrna'); twins = G.twin_classes(len(P.ids), int(round(FRAC1 * len(P.ids))), COH.index(c))
            for m in MECH[:3]:
                for r in range(REPS):
                    g = draw(P, c, m, r, cache); key = gkey(c, m, r); gp = GroupPlant(P, g); sp = calibrate_group(P, g, gp)
                    spec['groups'][key] = g; folds = G.fold_list(y_of(P, g))
                    lim = G.twin_limits(parent_block(P, gp.idx), twins); gates['twin_limits'][key] = lim
                    if v219 is not None: spec['unit_tests'][f'pairing_{key}'] = {'pass': bool(g['class1_ids'] == v219['groups'][key]['class1_ids'])}
                    for tk, t in sp.items():
                        name = f'sb_{c}_{m}_{tk}_{r}'
                        Q = copy_parent(P, meth=(m == 'epigenetic')); y, orc = apply(Q, g, t)
                        t['y_sha256'] = ysha(y); t['oracle_auc_rebuilt'] = orc['oracle_auc']
                        ok = abs(orc['oracle_auc'] - t['target_auc']) <= TOL and abs(orc['oracle_auc'] - t['oracle_auc']) < 1e-9
                        if 'echo_oracle_auc' in orc: ok &= abs(orc['echo_oracle_auc'] - t['echo_oracle_auc']) < 1e-9
                        ms = multiset_check(P, Q, gp.idx)
                        spec['unit_tests'][name] = {'oracle_rebuilt_equal_and_within_tol': bool(ok), 'multiset_and_frozen_cells_identical': ms, 'pass': bool(ok and ms)}
                        spec['tasks'][name] = {'group': key, **t}
                        gr = gate_task(P, Q, gp.idx, gp.y01, folds, t['oracle_auc'], lim); gates['tasks'][name] = gr; g3 = gr['G3']
                        log(f'  {name} ' + ' '.join(f'{k}={v:.4f}' for k, v in t.items() if isinstance(v, float)) +
                            f' | G1 {gr["G1"]["pass"]} G3 {g3["pass"]} (xgb-oracle {g3["xgb_minus_oracle"]:.3f} lim {g3["lim_oracle"]:.3f}; xgb-l2 {g3["xgb_minus_l2"]:.3f}'
                            f' lim {g3["lim_l2"]:.3f}) G4 {gr["G4"]["pass"]} | G2 descriptive {gr["G2_descriptive"]["n_fail"]} of {gr["G2_descriptive"]["n_features"]} {gr["seconds"]}s', flush=True)
                        del Q
                    save()
            spec['pools'][c] = {'driver': int(len(cache['dpool'])), 'program': int(len(cache['ppool'])), 'epigenetic': int(len(cache['epool'][0])),
                                'epigenetic_genes_with_3_visible_probes_any_beta': int(cache['epool'][2]), 'visible_mrna': int(vr.sum()), 'visible_meth': int(vm.sum())}
            # null tasks: identity with v219 (change 11) and negative control (G1 to G3, 200 random genes, oracle 0.5)
            for r in range(REPS):
                name = f's_{c}_null_000_{r}'; g = draw(P, c, 'null', r, {}); y = y_of(P, g); y01 = (y == '1').astype(int); folds = G.fold_list(y)
                spec['null_tasks'][name] = {'group': gkey(c, 'null', r), 'reused_from': 'v219', 'y_sha256': ysha(y)}
                if v219 is not None: gates['null_identity'][name] = null_identity(P, c, r, v219, stored_test_idx(name))
                if controls:
                    rng = np.random.default_rng(2026 + 1000 + 10 * COH.index(c) + r); okc = np.where(np.isfinite(P.sd) & (P.sd > 1e-6))[0]
                    idx = {'mrna': np.sort(rng.choice(okc, N_PROG, replace=False))}
                    lim = G.twin_limits(parent_block(P, idx), twins); gates['twin_limits'][name] = lim
                    gates['negative_control'][name] = gate_task(P, P, idx, y01, folds, 0.5, lim, with_g4=False, with_g5=False, null=True)
                    nc = gates['negative_control'][name]; g3 = nc['G3']
                    log(f'  null {name} G1 {nc["G1"]["pass"]} G3 {g3["pass"]} (xgb-0.5 {g3["xgb_minus_oracle"]:.3f} lim {g3["lim_oracle"]:.3f}; xgb-l2 {g3["xgb_minus_l2"]:.3f} lim {g3["lim_l2"]:.3f})'
                        f' | G2 descriptive {nc["G2_descriptive"]["n_fail"]} of {nc["G2_descriptive"]["n_features"]}', flush=True)
            # positive control: the v219 additive plant, program and epigenetic groups at 0.70 and 0.97 (G1, G2, G3; fail = G1 or G3 fails)
            if controls and v219 is not None:
                S19.CPG_PATH = CPG_PATH; P19 = S19.Parent(z)
                for m in ['program', 'epigenetic']:
                    for r in range(REPS):
                        g19 = v219['groups'][gkey(c, m, r)]
                        if m == 'program': idx = {'mrna': np.array([P19.col_of[x] for x in g19['genes']])}
                        else: idx = {'mrna': np.array([P19.col_of[x] for x in g19['genes']]), 'meth': S19.epi_groups(P19, g19)[0]}
                        lim = G.twin_limits(parent_block(P19, idx), twins); gates['twin_limits'][f'v219_{gkey(c, m, r)}'] = lim
                        for tk in ['070', '097']:
                            name = f's_{c}_{m}_{tk}_{r}'; t19 = v219['tasks'][name]
                            Q = S19.Parent.__new__(S19.Parent); Q.__dict__.update(P19.__dict__); Q.mrna = P19.mrna.copy(); Q.meth = P19.meth.copy() if m == 'epigenetic' else P19.meth
                            y, orc = S19.apply(Q, g19, t19); y01 = (y == '1').astype(int); folds = G.fold_list(y)
                            pr = gate_task(P19, Q, idx, y01, folds, t19['oracle_auc'], lim, with_g2=False, with_g4=False, with_g5=False)
                            pr['flagged'] = bool((not pr['G1']['pass']) or (not pr['G3']['pass'])); gates['positive_control'][name] = pr
                            log(f'  v219 {name} flagged {pr["flagged"]} G1 {pr["G1"]["pass"]} G3 {pr["G3"]["pass"]} (xgb-oracle {pr["G3"]["xgb_minus_oracle"]:.3f} lim {pr["G3"]["lim_oracle"]:.3f};'
                                f' xgb-l2 {pr["G3"]["xgb_minus_l2"]:.3f} lim {pr["G3"]["lim_l2"]:.3f})', flush=True)
                            del Q
                del P19
            save(); del P
    except RuntimeError as e:
        gates['K1'] = str(e); log(f'K1 STOP: {e}', flush=True); spec['K1'] = str(e)

    # summary
    T = gates['tasks']; pc = gates['positive_control']; ncn = gates['negative_control']; ni = gates['null_identity']
    summ = {'K1': gates['K1'], 'tasks_gated': len(T)}
    for k in ['G1', 'G3', 'G4']: summ[f'{k}_tasks_failing'] = sorted(n for n, v in T.items() if not v[k]['pass'])
    summ['G2_descriptive_tasks_with_any_fail'] = sorted(n for n, v in T.items() if not v['G2_descriptive']['pass'])
    summ['all_task_gates_pass'] = bool(len(T) > 0 and all(v['pass'] for v in T.values()))
    summ['positive_control_flagged'] = int(sum(v['flagged'] for v in pc.values())); summ['positive_control_tasks'] = len(pc)
    summ['positive_control_hnsc_program_070_0_flagged'] = bool(pc.get('s_hnsc_program_070_0', {}).get('flagged', False))
    summ['positive_control_pass'] = bool(len(pc) > 0 and summ['positive_control_flagged'] == len(pc))   # A1.5: every v219 task must be flagged
    summ['positive_control_missed'] = sorted(n for n, v in pc.items() if not v['flagged'])
    summ['negative_control_failing'] = sorted(n for n, v in ncn.items() if not v['pass'])
    summ['negative_control_G1_failing'] = sorted(n for n, v in ncn.items() if not v['G1']['pass'])
    summ['negative_control_G3_failing'] = sorted(n for n, v in ncn.items() if not v['G3']['pass'])
    # A1.6: at most 1 null task may fail G3 (a second failure is a K2 stop); G1 must pass on every null task
    summ['negative_control_pass'] = bool(len(ncn) > 0 and not summ['negative_control_G1_failing'] and len(summ['negative_control_G3_failing']) <= 1)
    summ['null_identity_pass'] = bool(len(ni) > 0 and all(v['pass'] for v in ni.values()))
    summ['unit_tests_pass'] = bool(len(spec['unit_tests']) > 0 and all(v['pass'] for v in spec['unit_tests'].values()))
    full = set(cohorts) == set(COH)
    summ['all_pass'] = bool(gates['K1'] is None and summ['all_task_gates_pass'] and summ['unit_tests_pass'] and (not full or (summ['positive_control_pass']
                            and len(pc) == 36 and summ['negative_control_pass'] and summ['null_identity_pass'] and len(T) == 108)))
    gates['summary'] = summ; spec['all_unit_tests_pass'] = summ['unit_tests_pass']; save()
    log('SUMMARY ' + json.dumps(summ), flush=True)
    log(f'wrote {out} sha256 {hashlib.sha256(out.read_bytes()).hexdigest()}; {gates_out} sha256 {hashlib.sha256(gates_out.read_bytes()).hexdigest()}', flush=True)
    if guard_off is None: os.environ.pop('SPIKE_V221_NOGUARD', None)
    return summ['all_pass']


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--calibrate', action='store_true'); ap.add_argument('--cohorts', default=','.join(COH))
    ap.add_argument('--out', default=str(SPEC_PATH)); ap.add_argument('--gates-out', default=str(GATES_PATH))
    a = ap.parse_args()
    if a.calibrate: sys.exit(0 if calibrate(a.cohorts.split(','), Path(a.out), Path(a.gates_out)) else 1)
    print(len(task_list()), 'planted tasks;', len(task_list(1)), 'stage 1;', len(null_tasks()), 'null tasks reused from v219')
