"""Unit tests T1 to T14 for scripts/spike_v221.py (docs/PREREG_v221_A4b.md 9.2) on a fake parent set. Run: python3 -m pytest tests/test_spike_v221.py
Needs the BioMart file and cytoBand (env SPIKE_TEST_DOSE = folder that holds them); everything else is made here.
The fake parent has columns with 20 percent exact zeros, columns with 60 percent zeros, 2-decimal grid columns, NaN cells, beta columns with
exact 0 and 1 cells, and promoter probes that are visible or not visible after the prefilter."""
import os, sys, json, hashlib
from pathlib import Path
import numpy as np, pandas as pd, pytest
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'scripts'))
import bench_data_v193 as BD
import spike_v219 as S19
import spike_v221 as S
import gates_v221 as G
import dosesplit_lib_v215 as D

DOSE = Path(os.environ.get('SPIKE_TEST_DOSE', str(D.DR)))
pytestmark = pytest.mark.skipif(not (DOSE / 'biomart_grch37_genes.tsv').exists(), reason='BioMart file not available')
N = 200


def make_world(tmp):
    D.DR = DOSE
    bm = pd.read_csv(DOSE / 'biomart_grch37_genes.tsv', sep='\t'); bm.columns = ['entrez', 'sym', 'chr', 'start', 'end']
    bm = bm.dropna(subset=['entrez', 'sym']); bm = bm[bm.chr.isin([str(i) for i in range(1, 23)])]
    ent = bm.sym.drop_duplicates().to_numpy(); rng = np.random.default_rng(1)
    cols = np.sort(rng.choice(ent, 12000, replace=False)); n = N
    mu = rng.uniform(4, 12, len(cols)); sd = rng.uniform(0.2, 1.5, len(cols)); mrna = np.abs(mu + sd * rng.standard_normal((n, len(cols)))).astype(np.float32)   # expression is not negative, so 0 is the floor
    perm = rng.permutation(len(cols)); z20, z60, grid, nanc = perm[:600], perm[600:700], perm[700:1000], perm[1000:1200]
    for j in z20: mrna[rng.choice(n, n // 5, replace=False), j] = 0.0
    for j in z60: mrna[rng.choice(n, 3 * n // 5, replace=False), j] = 0.0
    for j in grid: mrna[:, j] = np.round(mrna[:, j], 2)
    for j in nanc: mrna[rng.choice(n, 4, replace=False), j] = np.nan
    # promoter probes: 350 genes with visible (wider) probes, 50 genes with narrow probes (dropped by the prefilter)
    geneprom = cols[rng.choice(len(cols), 400, replace=False)]; probes, rows, sds = [], [], []
    for i, e in enumerate(geneprom):
        for k in range(5): probes.append(f'cgG{e}_{k}'); rows.append((f'cgG{e}_{k}', '1', e, True, False)); sds.append(0.06 if i < 350 else 0.005)
    other = [f'cgO{i}' for i in range(14000)]; pcols = np.array(probes + other)
    base = np.r_[np.full(len(probes), 0.06), rng.uniform(0.1, 0.9, 14000)]; s2 = np.r_[np.array(sds), np.full(14000, 0.03)]
    meth = (base[None, :] + s2[None, :] * rng.standard_normal((n, len(pcols))))
    hi = len(probes) + np.arange(50); meth[:, hi] += 0.5          # some probes reach the ceiling 1.0
    meth = np.clip(meth, 0, 1).astype(np.float32); meth[rng.choice(n, 3), len(probes) + 100] = np.nan
    for i in other[:200]: rows.append((i, '999999', 'ZZZ', False, True))
    pd.DataFrame(rows, columns=['cg', 'entrez', 'symbol', 'promoter', 'body']).to_csv(tmp / 'cpg.tsv.gz', sep='\t', index=False)
    ids = np.array([f'TCGA-XX-{i:04d}' for i in range(n)])
    sets = tmp / 'sets'; sets.mkdir()
    for c in S.COH:
        np.savez_compressed(sets / f'{S.PARENT[c]}.npz', ids=ids, y=np.array(['a'] * n), mrna_X=mrna, meth_X=meth, mirna_X=np.zeros((n, 5), np.float32),
                            mrna_cols=cols, meth_cols=pcols, mirna_cols=np.array(['m'] * 5))
    BD.PREFILTER = 11640                       # about 97 percent of mRNA columns visible, as 20,000 of about 20,500 in the real sets
    for M in (S19, S): M.SETS_DIR = sets; M.CPG_PATH = tmp / 'cpg.tsv.gz'
    S19.SPEC_PATH = tmp / 'spec219.json'; S19.FREEZE_A4 = tmp / 'FREEZE219.md'; S19.FREEZE_P1 = tmp / 'FREEZE219P1.md'
    S.SPEC_PATH = tmp / 'spec221.json'; S.GATES_PATH = tmp / 'gates221.json'; S.FREEZE_A4 = tmp / 'FREEZE221.md'; S.V219_SPEC = S19.SPEC_PATH; S.V219_RESULTS = tmp / 'none'
    S.MIN_EPI_POOL = 100
    BD.B = tmp; BD.FOLDS = tmp / 'folds'
    for k in ('SPIKE_V219_NOGUARD', 'SPIKE_V221_NOGUARD'): os.environ.pop(k, None)
    return dict(tmp=tmp, cols=cols, n=n, ids=ids, mrna=mrna, meth=meth, z20=z20, z60=z60, grid=grid, nanc=nanc, pcols=pcols)


@pytest.fixture(scope='module')
def world(tmp_path_factory):
    return make_world(tmp_path_factory.mktemp('spike221'))


@pytest.fixture(scope='module')
def spec(world):
    assert S19.calibrate(['hnsc'], S19.SPEC_PATH, log=lambda *a, **k: None)
    S19.FREEZE_A4.write_text('sha256 ' + S19.spec_sha() + '\n')
    S.calibrate(['hnsc'], S.SPEC_PATH, S.GATES_PATH, log=lambda *a, **k: None)
    S.FREEZE_A4.write_text('sha256 ' + S.spec_sha() + '\n')
    return json.loads(S.SPEC_PATH.read_text())


@pytest.fixture(scope='module')
def gates(spec):
    return json.loads(S.GATES_PATH.read_text())


def parent():
    return S.Parent(np.load(S.SETS_DIR / 'r_hnsc_cdkn2a.npz', allow_pickle=True))


def built(name):
    b, y, ids = BD.load(name); return b, y, ids


# ---------------------------------------------------------------- T1 T2 T3 T4 T8 on built tasks
@pytest.mark.parametrize('name', ['sb_hnsc_driver_097_0', 'sb_hnsc_program_090_1', 'sb_hnsc_epigenetic_097_2', 'sb_hnsc_program_097_0'])
def test_T1_T2_T3_T4_T8(spec, world, name):
    P = parent(); g = spec['groups'][spec['tasks'][name]['group']]; idx = S.planted_idx(P, g)
    b, y, ids = built(name); assert np.array_equal(ids, world['ids'])
    assert b['mrna'].dtype == np.float32 and b['meth'].dtype == np.float32
    assert np.array_equal(b['mirna'], P.mirna)
    for o, jj in [('mrna', idx.get('mrna', [])), ('meth', idx.get('meth', []))]:
        A, B = (P.mrna, b['mrna']) if o == 'mrna' else (P.meth, b['meth'])
        other = np.setdiff1d(np.arange(A.shape[1]), jj)
        assert np.array_equal(A[:, other], B[:, other], equal_nan=True)                       # T3
        for j in jj:
            a, q = A[:, j], B[:, j]
            assert np.array_equal(np.sort(a), np.sort(q), equal_nan=True)                     # T1 multiset
            assert np.nanmin(a) == np.nanmin(q) and np.nanmax(a) == np.nanmax(q) and np.nanmean(a) == pytest.approx(np.nanmean(q), abs=1e-5)
            assert np.nanstd(a) == pytest.approx(np.nanstd(q), abs=1e-5)
            fa, fq = S.frozen_mask(a, o), S.frozen_mask(q, o)                                   # T2 frozen cells
            assert np.array_equal(fa, fq) and np.array_equal(a[fa], q[fa], equal_nan=True)
            assert np.array_equal(np.isnan(a), np.isnan(q)) and np.array_equal(a == 0, q == 0)
            if o == 'meth': assert np.array_equal(a == 1, q == 1)
            assert len(np.unique(a[~np.isnan(a)])) == len(np.unique(q[~np.isnan(q)]))         # T8 distinct values
            for cl in ('0', '1'):                                                              # T4 within-class order
                rows = np.where((y == cl) & ~fa)[0]; o2 = np.argsort(a[rows], kind='stable'); assert np.all(np.diff(q[rows][o2]) >= 0)
    assert list(P.mcols) == list(world['cols'])


def test_T8_grid_columns(spec, world):
    P = parent(); x = P.mrna[:, world['grid'][0]]; rows = np.arange(0, N, 4)
    q = S.rank_shift(x, rows, 1.5, 1); assert np.allclose(q * 100, np.round(q * 100), atol=1e-3)
    assert len(np.unique(q)) == len(np.unique(x)) and np.array_equal(np.sort(q), np.sort(x))


# ---------------------------------------------------------------- T5 T6
def test_T5_monotone_and_identity(world):
    P = parent(); rng = np.random.default_rng(3); rows = np.sort(rng.choice(N, N // 4, replace=False)); y01 = np.isin(np.arange(N), rows).astype(int)
    for j in [world['z20'][0], world['grid'][1], world['nanc'][0], 5]:
        x = P.mrna[:, j]; assert np.array_equal(S.rank_shift(x, rows, 0.0, 1), x, equal_nan=True)
        a = [S.auc(y01, S.rank_shift(x, rows, s, 1)) for s in np.linspace(0, 4, 25)]; assert np.all(np.diff(a) >= -1e-12)
    x = P.meth[:, 3]; a = [S.auc(y01, S.rank_shift(x, rows, s, 1, 'meth')) for s in np.linspace(0, 4, 25)]; assert np.all(np.diff(a) >= -1e-12)


def test_T6_calibration_and_rebuild(spec):
    assert spec['all_unit_tests_pass']
    for name, t in spec['tasks'].items():
        assert abs(t['oracle_auc'] - t['target_auc']) <= 0.005, name
        assert abs(t['oracle_auc_rebuilt'] - t['oracle_auc']) < 1e-9
        if 'echo_oracle_auc' in t: assert abs(t['echo_oracle_auc'] - t['echo_target_auc']) <= 0.005
        assert 0.5 < t['oracle_f1_ceiling'] <= 1.0
    for name in ['sb_hnsc_driver_080_1', 'sb_hnsc_epigenetic_090_0']:
        b, y, ids = built(name); assert S.ysha(y) == spec['tasks'][name]['y_sha256']
    s = [spec['tasks'][f'sb_hnsc_driver_{a}_0']['delta'] for a in ['070', '080', '090', '097']]; assert s == sorted(s)


# ---------------------------------------------------------------- T7 gates
def test_T7_gates_catch_leaks(world):
    P = parent(); rng = np.random.default_rng(5); rows = np.sort(rng.choice(N, N // 4, replace=False)); y01 = np.isin(np.arange(N), rows).astype(int)
    y = y01.astype(str); folds = G.fold_list(y); jj = world['z20'][:20]; X0 = P.mrna[:, jj].copy(); ref = P.mrna[:, 3000:3200]
    # v219-style additive plant on columns with 20 percent zeros: G1 fails
    Xa = X0.copy(); Xa[rows] += 0.3 * np.nanstd(X0, 0)[None, :]; assert not G.g1(Xa, X0, 'mrna', y01, ref)['pass']
    # class-1 zeros replaced by a small constant (a pure step, no real signal, oracle 0.5): G2 and G3 fail
    Xs = X0.copy(); Xs[rows] = np.where(Xs[rows] == 0, 0.01, Xs[rows])
    assert not G.g2(Xs[:, :3], X0[:, :3], y01, folds, 0.5)['pass']
    assert G.g2(X0[:, :3], X0[:, :3], y01, folds, 0.5, oracle_part=False)['pass']   # null: planted equals parent
    lim = G.twin_limits(X0, G.twin_classes(N, N // 4, 0)); assert lim['lim_oracle'] >= 0.03 and lim['lim_l2'] >= 0.03
    assert not G.g3(Xs, y01, folds, 0.5, lim)['pass']
    assert G.g3(X0, y01, folds, 0.5, lim)['xgb_minus_oracle'] <= 0.5
    # the clean plant of the same columns passes G1 (indicators identical to the parent)
    Xc = np.column_stack([S.rank_shift(X0[:, k], rows, 0.8, 1) for k in range(X0.shape[1])]); assert G.g1(Xc, X0, 'mrna', y01, ref)['pass']


def test_T7_gates_on_calibrated_tasks_and_controls(gates):
    s = gates['summary']
    assert s['G1_tasks_failing'] == [] and s['G4_tasks_failing'] == []
    pc = gates['positive_control']; assert len(pc) == 12 and all(v['flagged'] for v in pc.values()), s['positive_control_missed']   # A1.5 item 4


def test_T7_clean_plant_and_null_pass_all_gates(gates):
    """A1.5 and A1.6: G2 is descriptive; G1, G3 (twin max + 0.02) and G4 must pass on every clean task; nulls: G1 on all, G3 fails on at most 1."""
    s = gates['summary']
    assert s['G3_tasks_failing'] == [], s['G3_tasks_failing']
    assert s['all_task_gates_pass'], s
    assert s['negative_control_pass'] and len(s['negative_control_G3_failing']) <= 1, s['negative_control_failing']   # A1.6 null rule
    assert all('G2_descriptive' in v for v in gates['tasks'].values())


# ---------------------------------------------------------------- T9 T10
def test_T9_reach_and_driver_pool(spec, world):
    P = parent(); pool = S.driver_pool(P); fs = P.floor(); assert len(pool) > 50 and (fs[pool] <= 0.02).all()
    assert not np.isin(world['z20'], pool).any()
    pp = S.program_pool(P); assert not np.isin(world['z60'], pp).any() and np.isin(world['z20'], pp).mean() > 0.9
    for r in range(3): assert spec['groups'][f'hnsc_driver_{r}']['floor_share'] <= 0.02
    with pytest.raises(RuntimeError): S.solve(lambda s: 0.6, 0.9, 0.0, 1.0)


def test_T10_epigenetic_visible_probes(spec, gates, world):
    P = parent(); vm = P.visible('meth'); pix = {c: i for i, c in enumerate(P.pcols)}
    assert vm.sum() == BD.PREFILTER and np.array_equal(np.sort(S.prefilter_keep(P.meth, np.arange(N))), np.sort(np.flatnonzero(vm)))
    # index form of the prefilter equals bench_data_v193.prefilter
    tr = np.arange(0, N, 2); k = S.prefilter_keep(P.meth, tr)
    med = np.nanmedian(P.meth[tr], 0); med = np.where(np.isnan(med), 0, med); assert np.array_equal(BD.prefilter({'meth': P.meth}, tr)['meth'], np.where(np.isnan(P.meth), med, P.meth)[:, k].astype(np.float32))
    for r in range(3):
        g = spec['groups'][f'hnsc_epigenetic_{r}']
        for e in g['genes']:
            j = np.array([pix[p] for p in g['probes'][e]]); assert len(j) >= 3 and vm[j].all()
            assert not any(p.startswith(f'cgG{e}_') and not vm[pix[p]] for p in g['probes'][e])
        narrow = set(world['pcols'][1750:2000]); assert not any(p in narrow for e in g['genes'] for p in g['probes'][e])
    for n, v in gates['tasks'].items():
        assert v['G4']['pass']
        for f in v['G4']['folds']:
            for o in ('mrna', 'meth'):
                if o in f: assert abs(f[o]['kept_parent'] - f[o]['kept_planted']) <= f[o]['tol']


# ---------------------------------------------------------------- T11 T12
def test_T11_null_identity(spec, world):
    P = parent(); v219 = json.loads(S19.SPEC_PATH.read_text())
    for r in range(3):
        out = S.null_identity(P, 'hnsc', r, v219); assert out['pass']
        b19, y19, ids19 = BD.load(f's_hnsc_null_000_{r}')
        assert S.ysha(y19) == out['y_sha256_v221'] and np.array_equal(b19['mrna'], P.mrna, equal_nan=True) and np.array_equal(b19['meth'], P.meth, equal_nan=True)
        F = BD.folds(f's_hnsc_null_000_{r}', y19)[:5]
        assert hashlib.sha256(json.dumps([(a.tolist(), c.tolist()) for a, c in F]).encode()).hexdigest() == out['fold_sha256_v221']


def test_T12_pairing(spec):
    v219 = json.loads(S19.SPEC_PATH.read_text())
    for m in ['driver', 'epigenetic', 'program']:
        for r in range(3): assert spec['groups'][f'hnsc_{m}_{r}']['class1_ids'] == v219['groups'][f'hnsc_{m}_{r}']['class1_ids']
    assert all(v['pass'] for k, v in spec['unit_tests'].items() if k.startswith('pairing_'))


# ---------------------------------------------------------------- T13 T14
def test_T13_routing_and_guards(spec, world, tmp_path):
    import score_spike_v221 as SC
    b, y, _ = BD.load('sb_hnsc_driver_090_0'); assert S.ysha(y) == spec['tasks']['sb_hnsc_driver_090_0']['y_sha256']
    b, y, _ = BD.load('s_hnsc_driver_090_0'); assert S.ysha(y) == json.loads(S19.SPEC_PATH.read_text())['tasks']['s_hnsc_driver_090_0']['y_sha256']
    assert not ({x[0] for x in S.task_list()} & {x[0] for x in S19.task_list()})
    with pytest.raises(AssertionError): S.parse('s_hnsc_driver_090_0')
    good = S.FREEZE_A4.read_text()
    S.FREEZE_A4.write_text('sha256 0000\n')
    with pytest.raises(SystemExit): S.build('sb_hnsc_driver_080_1')
    S.FREEZE_A4.unlink()
    with pytest.raises(SystemExit): S.build('sb_hnsc_driver_080_1')
    sp = S.SPEC_PATH.read_text(); d = json.loads(sp); d['tasks']['sb_hnsc_driver_080_1']['delta'] += 0.01
    S.FREEZE_A4.write_text(good); S.SPEC_PATH.write_text(json.dumps(d))
    with pytest.raises(SystemExit): S.build('sb_hnsc_driver_080_1')          # changed plant file: hash no longer in the freeze
    S.SPEC_PATH.write_text(sp); S.FREEZE_A4.write_text(good); S.build('sb_hnsc_driver_080_1')
    with pytest.raises(SystemExit): SC.require_readability(tmp_path / 'missing.json', root=tmp_path)
    (tmp_path / 'r.json').write_text('{}')
    with pytest.raises(SystemExit): SC.require_readability(tmp_path / 'r.json', root=tmp_path)   # not committed


def test_T14_stages():
    a, b, c = S.task_list(), S.task_list(1), S.task_list(2)
    assert len(a) == 108 and len(b) == 27 and len(c) == 81 and all(x[3] == 0.97 for x in b) and all(x[3] != 0.97 for x in c)
    assert {x[0] for x in b} | {x[0] for x in c} == {x[0] for x in a} and all(x[0].startswith('sb_') for x in a)
    assert len(S.null_tasks()) == 9 and all(x[0].startswith('s_') and '_null_000_' in x[0] for x in S.null_tasks())
    assert S.parse('sb_prad_epigenetic_097_2') == ('prad', 'epigenetic', 0.97, 2)
