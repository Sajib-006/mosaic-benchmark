#!/usr/bin/env python3
"""v219 A4 spike-in simulation (docs/PREREG_v219.md section 2). In-job planting: no synthetic set is written to disk.

build(name) returns (blocks, y, ids) for a name s_<cohort>_<mech>_<auc3>_<rep>. It loads the parent set, replaces the label with the random classes
of the plant file, plants the signal into the arrays in memory and checks the result against the plant file (y hash, oracle AUC).
`python spike_v219.py --calibrate` draws classes and genes, bisects the strengths and writes artifacts/spike_v219/plant_spec.json.

Set mRNA columns of the parent sets are HGNC symbols. Positions come from the frozen v215 BioMart table through the frozen function
gene_table() (autosomes, one row per symbol with the lowest start, midpoint = (start + end) / 2).
"""
import json, hashlib, os, sys, argparse, time
from pathlib import Path
import numpy as np, pandas as pd
from sklearn.metrics import roc_auc_score

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bench_data_v193 as BD

ROOT = BD.ROOT
SETS_DIR = BD.B / 'sets'
SPEC_PATH = ROOT / 'artifacts/spike_v219/plant_spec.json'
CPG_PATH = ROOT / 'data/raw/pad_v210/cpg_gene_map.tsv.gz'
FREEZE_A4 = ROOT / 'docs/FREEZE_v219_A4.md'
FREEZE_P1 = ROOT / 'docs/FREEZE_v219.md'

COH = ['hnsc', 'blca', 'prad']
PARENT = {'hnsc': 'r_hnsc_cdkn2a', 'blca': 'r_blca_ccnd1', 'prad': 'r_prad_myc'}
MECH = ['driver', 'epigenetic', 'program', 'null']
AUCS = [0.70, 0.80, 0.90, 0.97]
REPS = 3
FRAC1 = 0.25
N_EPI, N_PROG, N_NEIGH, CAP_BP, EPI_BETA = 100, 200, 5, 2_000_000, 0.2
ECHO_SHARE = 0.25          # mRNA echo oracle AUC = 0.5 + ECHO_SHARE * (target - 0.5)
TOL = 0.005


# ---------------------------------------------------------------- names and seeds
def tok(a):
    return f'{int(round(a * 100)):03d}'


def task_list():
    """All 117 task names: (name, cohort, mech, auc or None, rep)."""
    out = []
    for c in COH:
        for m in MECH[:3]:
            for a in AUCS:
                for r in range(REPS):
                    out.append((f's_{c}_{m}_{tok(a)}_{r}', c, m, a, r))
        for r in range(REPS):
            out.append((f's_{c}_null_000_{r}', c, 'null', None, r))
    return out


def parse(name):
    p = name.split('_')
    assert p[0] == 's' and len(p) == 5 and p[1] in COH and p[2] in MECH, name
    return p[1], p[2], (None if p[2] == 'null' else int(p[3]) / 100), int(p[4])


def seed_of(c, m, r):
    return 2026 + 100 * COH.index(c) + 10 * MECH.index(m) + r


def gkey(c, m, r):
    return f'{c}_{m}_{r}'


# ---------------------------------------------------------------- helpers
def sha_arr(a):
    return hashlib.sha256('\n'.join(map(str, a)).encode()).hexdigest()


def auc(y01, s):
    s = np.asarray(s, float)
    if np.isnan(s).any():
        s = np.where(np.isnan(s), np.nanmedian(s), s)
    return float(roc_auc_score(y01, s))


def solve(f, target, lo, hi, tol=0.0005, it=80):
    """Bisection for a nondecreasing f. Expands hi (and lo downward) until the target is bracketed."""
    k = 0
    while f(hi) < target:
        hi *= 2; k += 1
        if k > 40: raise RuntimeError('target not reachable')
    k = 0
    while f(lo) > target:
        lo = lo - max(1.0, abs(lo)); k += 1
        if k > 40: raise RuntimeError('target not reachable (low side)')
    for _ in range(it):
        mid = 0.5 * (lo + hi); v = f(mid)
        if abs(v - target) < tol: return mid, v
        if v < target: lo = mid
        else: hi = mid
    mid = 0.5 * (lo + hi); return mid, f(mid)


# ---------------------------------------------------------------- gene positions (frozen v215 table)
def gene_positions(cols):
    """For each mRNA column (HGNC symbol): chromosome (int, 0 if unpositioned), midpoint, symbol. Straight from the frozen gene_table()."""
    import dosesplit_lib_v215 as D
    gt = D.gene_table(); cols = np.asarray(cols).astype(str); loc = gt.index.get_indexer(cols); has = loc >= 0
    chrom = np.zeros(len(cols), int); mid = np.full(len(cols), np.nan)
    chrom[has] = gt['chr'].to_numpy(int)[loc[has]]; mid[has] = gt['mid'].to_numpy(float)[loc[has]]
    return chrom, mid, np.where(has, cols, '')


def nearest(gi, chrom, mid, sym, k=N_NEIGH):
    """k nearest positioned set columns on the same chromosome (smallest midpoint distance, ties by symbol), excluding gi."""
    cand = np.where((chrom == chrom[gi]) & (np.arange(len(chrom)) != gi) & (chrom > 0))[0]
    d = np.abs(mid[cand] - mid[gi]); o = np.lexsort((sym[cand], d))
    return cand[o[:k]], d[o[:k]]


class Parent:
    """Parent set arrays plus label-free helpers (all computed from the parent only)."""
    def __init__(self, z):
        self.ids = np.asarray(z['ids']).astype(str)
        self.mrna = z['mrna_X']; self.meth = z['meth_X']; self.mirna = z['mirna_X']
        self.mcols = np.asarray(z['mrna_cols']).astype(str); self.pcols = np.asarray(z['meth_cols']).astype(str)
        self.col_of = {c: i for i, c in enumerate(self.mcols)}
        self.mu = np.nanmean(self.mrna, 0); self.sd = np.nanstd(self.mrna, 0); self.med = np.nanmedian(self.mrna, 0)
        self._pos = None; self._prom = None

    def pos(self):
        if self._pos is None: self._pos = gene_positions(self.mcols)
        return self._pos

    def promoter(self):
        """entrez -> array of meth column indices (promoter probes present in the set), only for genes with an mRNA column."""
        if self._prom is None:
            cm = pd.read_csv(CPG_PATH, sep='\t', dtype=str)
            cm = cm[cm.promoter.astype(str) == 'True']; cm = cm.rename(columns={'entrez': 'e0', 'symbol': 'entrez'})   # genes are keyed by HGNC symbol, as the set columns
            pidx = pd.Series(np.arange(len(self.pcols)), index=self.pcols)
            cm = cm[cm.cg.isin(pidx.index) & cm.entrez.isin(self.col_of)]
            cm = cm.assign(j=pidx.reindex(cm.cg).to_numpy()).drop_duplicates(['entrez', 'j'])
            self._prom = {e: np.sort(g.j.to_numpy()) for e, g in cm.groupby('entrez')}
        return self._prom

    def promoter_median(self):
        """median over patients of the gene promoter beta (mean of its promoter probes), for the genes in promoter()."""
        prom = self.promoter(); out = {}
        for e, j in prom.items():
            out[e] = float(np.nanmedian(np.nanmean(self.meth[:, j], 1)))
        return out


# ---------------------------------------------------------------- plants on small sub-blocks (same code for calibration and build)
def _z(P, cols_idx, X):
    return (X - P.mu[cols_idx]) / np.where(P.sd[cols_idx] > 1e-8, P.sd[cols_idx], 1.0)


def plant_driver(P, spec, delta, rows):
    idx = [P.col_of[spec['gene']]] + [P.col_of[c] for c in spec['neighbors']]
    w = np.array([1.0] + [0.5] * len(spec['neighbors']))
    X = P.mrna[:, idx].copy(); X[rows] += (delta * w * P.sd[idx])[None, :]
    return idx, X


def driver_score(P, X):
    return X[:, 0]


def plant_program(P, spec, e, rows):
    idx = [P.col_of[c] for c in spec['genes']]; sg = np.asarray(spec['signs'], float)
    X = P.mrna[:, idx].copy(); X[rows] += (e * sg * P.sd[idx])[None, :]
    return idx, X


def program_score(P, spec, X):
    idx = [P.col_of[c] for c in spec['genes']]; sg = np.asarray(spec['signs'], float)
    return np.nanmean(_z(P, idx, X) * sg[None, :], 1)


def epi_groups(P, spec):
    prom = P.promoter(); js = [prom[e] for e in spec['genes']]
    allj = np.unique(np.concatenate(js)); pos = {int(j): k for k, j in enumerate(allj)}
    return allj, [np.array([pos[int(j)] for j in g]) for g in js]


def plant_epi(P, spec, g, m, rows):
    """Returns (meth probe idx, planted meth sub-block, mrna idx, planted mrna sub-block)."""
    allj, _ = epi_groups(P, spec)
    B = P.meth[:, allj].copy(); B[rows] = np.clip(B[rows] + g, 0.0, 1.0)
    midx = [P.col_of[c] for c in spec['genes']]
    X = P.mrna[:, midx].copy(); X[rows] -= (m * P.sd[midx])[None, :]
    return allj, B, midx, X


def epi_meth_score(P, spec, B):
    _, grp = epi_groups(P, spec)
    return np.nanmean(np.column_stack([np.nanmean(B[:, k], 1) for k in grp]), 1)


def epi_mrna_score(P, spec, X):
    midx = [P.col_of[c] for c in spec['genes']]
    return -np.nanmean(_z(P, midx, X), 1)


# ---------------------------------------------------------------- drawing
def driver_pool(P):
    chrom, mid, sym = P.pos()
    ok = np.isfinite(P.med) & np.isfinite(P.sd)
    lo_m, hi_m = np.percentile(P.med[ok], [25, 75]); lo_s, hi_s = np.percentile(P.sd[ok], [25, 75])
    cand = np.where(ok & (P.med >= lo_m) & (P.med <= hi_m) & (P.sd >= lo_s) & (P.sd <= hi_s) & (chrom > 0))[0]
    keep = []
    for gi in cand:
        nb, d = nearest(gi, chrom, mid, sym)
        if len(nb) == N_NEIGH and d[-1] <= CAP_BP: keep.append(gi)
    return np.array(keep)


def draw(P, c, m, r, cache):
    seed = seed_of(c, m, r); rng = np.random.default_rng(seed); n = len(P.ids)
    k = int(round(FRAC1 * n)); c1 = np.sort(rng.choice(n, k, replace=False))
    g = {'cohort': c, 'mech': m, 'rep': r, 'seed': seed, 'parent': PARENT[c], 'n': n, 'ids_sha256': sha_arr(P.ids), 'class1_ids': P.ids[c1].tolist()}
    if m == 'driver':
        if 'dpool' not in cache: cache['dpool'] = driver_pool(P)
        gi = int(rng.choice(cache['dpool'])); chrom, mid, sym = P.pos(); nb, d = nearest(gi, chrom, mid, sym)
        g.update(gene=P.mcols[gi], symbol=str(sym[gi]), neighbors=P.mcols[nb].tolist(), neighbor_dist_bp=[float(x) for x in d])
    elif m == 'epigenetic':
        if 'epool' not in cache:
            pm = P.promoter_median(); cache['epool'] = sorted(e for e, v in pm.items() if v < EPI_BETA)
        genes = [str(x) for x in rng.choice(np.array(cache['epool']), N_EPI, replace=False)]
        g.update(genes=genes, n_probes=int(len(epi_groups(P, {'genes': genes})[0])))
    elif m == 'program':
        okc = np.where(np.isfinite(P.sd) & (P.sd > 1e-6))[0]
        gi = rng.choice(okc, N_PROG, replace=False); sg = rng.choice([-1, 1], N_PROG)
        g.update(genes=P.mcols[gi].tolist(), signs=[int(s) for s in sg])
    return g


def y_of(P, g):
    return np.where(np.isin(P.ids, g['class1_ids']), '1', '0')


# ---------------------------------------------------------------- calibration of one group at all strengths
def calibrate_group(P, g):
    y = y_of(P, g); y01 = (y == '1').astype(int); rows = np.where(y01 == 1)[0]; out = {}
    m = g['mech']
    for a in AUCS:
        t = {'target_auc': a}
        if m == 'driver':
            f = lambda d: auc(y01, driver_score(P, plant_driver(P, g, d, rows)[1]))
            d, v = solve(f, a, 0.0, 1.0); t.update(delta=d, oracle_auc=v)
        elif m == 'program':
            f = lambda e: auc(y01, program_score(P, g, plant_program(P, g, e, rows)[1]))
            e, v = solve(f, a, 0.0, 0.05); t.update(e=e, oracle_auc=v)
        elif m == 'epigenetic':
            f = lambda gg: auc(y01, epi_meth_score(P, g, plant_epi(P, g, gg, 0.0, rows)[1]))
            gg, v = solve(f, a, 0.0, 0.05)
            ta = 0.5 + ECHO_SHARE * (a - 0.5)
            fm = lambda mm: auc(y01, epi_mrna_score(P, g, plant_epi(P, g, 0.0, mm, rows)[3]))
            mm, vm = solve(fm, ta, 0.0, 0.1)
            t.update(g=gg, m=mm, oracle_auc=v, echo_target_auc=ta, echo_oracle_auc=vm)
        if abs(t['oracle_auc'] - a) > TOL: raise RuntimeError(f'calibration off target {g["cohort"]} {m} {a}: {t["oracle_auc"]}')
        out[tok(a)] = t
    return out


# ---------------------------------------------------------------- applying a plant to full arrays, in place
def apply(P, g, t):
    """Plant into P.mrna and P.meth in place. Returns (y, oracle dict). The reference mu/sd must be taken before this call (Parent computes them at load)."""
    y = y_of(P, g); y01 = (y == '1').astype(int); rows = np.where(y01 == 1)[0]; m = g['mech']; orc = {}
    if m == 'driver':
        idx, X = plant_driver(P, g, t['delta'], rows); P.mrna[:, idx] = X; orc['oracle_auc'] = auc(y01, P.mrna[:, idx[0]])
    elif m == 'program':
        idx, X = plant_program(P, g, t['e'], rows); P.mrna[:, idx] = X
        orc['oracle_auc'] = auc(y01, program_score(P, g, P.mrna[:, idx]))
    elif m == 'epigenetic':
        allj, B, midx, X = plant_epi(P, g, t['g'], t['m'], rows); P.meth[:, allj] = B; P.mrna[:, midx] = X
        orc['oracle_auc'] = auc(y01, epi_meth_score(P, g, P.meth[:, allj])); orc['echo_oracle_auc'] = auc(y01, epi_mrna_score(P, g, P.mrna[:, midx]))
    return y, orc


# ---------------------------------------------------------------- spec file and guards
def spec_sha():
    return hashlib.sha256(SPEC_PATH.read_bytes()).hexdigest()


def guard_a4():
    if os.environ.get('SPIKE_V219_NOGUARD') == '1': return
    if not FREEZE_A4.exists(): raise SystemExit(f'REFUSED: {FREEZE_A4} is missing (A4 is not frozen)')
    if not SPEC_PATH.exists(): raise SystemExit('REFUSED: plant_spec.json is missing')
    if spec_sha() not in FREEZE_A4.read_text(): raise SystemExit('REFUSED: plant_spec.json hash is not the one in FREEZE_v219_A4.md')


def guard_p1():
    if os.environ.get('SPIKE_V219_NOGUARD') == '1': return
    if not FREEZE_P1.exists(): raise SystemExit(f'REFUSED: {FREEZE_P1} is missing (Part 1 is not frozen)')


def build(name):
    """Returns (blocks, y, ids) for an s_* name."""
    guard_a4()
    spec = json.loads(SPEC_PATH.read_text()); c, m, a, r = parse(name)
    g = spec['groups'][gkey(c, m, r)]; t = spec['tasks'][name]
    z = np.load(SETS_DIR / f'{g["parent"]}.npz', allow_pickle=True); P = Parent(z)
    if sha_arr(P.ids) != g['ids_sha256']: raise SystemExit(f'STOP: parent patient list differs from the plant file for {name}')
    y, orc = apply(P, g, t) if m != 'null' else (y_of(P, g), {})
    if hashlib.sha256('\n'.join(y).encode()).hexdigest() != t['y_sha256']: raise SystemExit(f'STOP: label hash differs for {name}')
    for k in ('oracle_auc', 'echo_oracle_auc'):
        if k in orc and abs(orc[k] - t[k]) > 0.001: raise SystemExit(f'STOP: {k} {orc[k]:.4f} differs from the plant file {t[k]:.4f} for {name}')
    return {'mrna': P.mrna, 'meth': P.meth, 'mirna': P.mirna}, y, P.ids


# ---------------------------------------------------------------- calibration main
def calibrate(cohorts, out, log=print):
    guard_off = os.environ.get('SPIKE_V219_NOGUARD'); os.environ['SPIKE_V219_NOGUARD'] = '1'
    spec = {'version': 'v219', 'frac1': FRAC1, 'tolerance': TOL, 'aucs': AUCS, 'groups': {}, 'tasks': {}, 'unit_tests': {}}
    for c in cohorts:
        t0 = time.time(); z = np.load(SETS_DIR / f'{PARENT[c]}.npz', allow_pickle=True); P = Parent(z); cache = {}
        log(f'{c}: parent {PARENT[c]} n={len(P.ids)} mrna={P.mrna.shape} meth={P.meth.shape} load {time.time() - t0:.0f}s', flush=True)
        for m in MECH:
            for r in range(REPS):
                g = draw(P, c, m, r, cache); key = gkey(c, m, r)
                if m == 'null':
                    y = y_of(P, g); sp = {'000': {'target_auc': None}}
                    spec['tasks'][f's_{c}_null_000_{r}'] = {'group': key, 'y_sha256': hashlib.sha256('\n'.join(y).encode()).hexdigest()}
                    # unit test: random gene scores on the null classes sit near 0.5
                    rng = np.random.default_rng(seed_of(c, m, r)); gi = rng.choice(len(P.mcols), 20, replace=False)
                    aucs = [auc((y == '1').astype(int), P.mrna[:, j]) for j in gi]
                    spec['unit_tests'][f'null_random_gene_auc_{c}_{r}'] = {'mean': float(np.mean(aucs)), 'min': float(np.min(aucs)), 'max': float(np.max(aucs)), 'pass': bool(abs(np.mean(aucs) - 0.5) < 0.05)}
                else:
                    sp = calibrate_group(P, g)
                    for tk, t in sp.items():
                        name = f's_{c}_{m}_{tk}_{r}'
                        # unit test: rebuild from the plant file on a copy and compare oracle and label hash
                        Q = Parent.__new__(Parent); Q.__dict__.update(P.__dict__); Q.mrna = P.mrna.copy(); Q.meth = P.meth.copy()
                        y, orc = apply(Q, g, t)
                        t['y_sha256'] = hashlib.sha256('\n'.join(y).encode()).hexdigest(); t['oracle_auc_rebuilt'] = orc['oracle_auc']
                        ok = abs(orc['oracle_auc'] - t['target_auc']) <= 0.01 and abs(orc['oracle_auc'] - t['oracle_auc']) < 1e-6
                        if 'echo_oracle_auc' in orc: ok &= abs(orc['echo_oracle_auc'] - t['echo_oracle_auc']) < 1e-6
                        spec['unit_tests'][name] = {'oracle_within_0.01_of_target': bool(ok)}
                        spec['tasks'][name] = {'group': key, **t}
                        log(f'  {name} ' + ' '.join(f'{k}={v:.4f}' for k, v in t.items() if isinstance(v, float)), flush=True)
                        del Q
                spec['groups'][key] = g
        del P
    allok = all(v.get('pass', v.get('oracle_within_0.01_of_target', False)) for v in spec['unit_tests'].values())
    spec['all_unit_tests_pass'] = bool(allok)
    out.parent.mkdir(parents=True, exist_ok=True); out.write_text(json.dumps(spec, indent=1))
    log(f'wrote {out} sha256 {hashlib.sha256(out.read_bytes()).hexdigest()} unit tests pass: {allok}', flush=True)
    if guard_off is None: os.environ.pop('SPIKE_V219_NOGUARD', None)
    return allok


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--calibrate', action='store_true'); ap.add_argument('--cohorts', default=','.join(COH)); ap.add_argument('--out', default=str(SPEC_PATH))
    a = ap.parse_args()
    if a.calibrate: sys.exit(0 if calibrate(a.cohorts.split(','), Path(a.out)) else 1)
    print(len(task_list()), 'tasks')
