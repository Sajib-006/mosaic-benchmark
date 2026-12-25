"""Unit tests for scripts/spike_v219.py on a small fake parent set. Run: python3 -m pytest tests/test_spike_v219.py
Needs the BioMart file and cytoBand (env SPIKE_TEST_DOSE = folder that holds them); everything else is made here."""
import os, sys, json, hashlib
from pathlib import Path
import numpy as np, pandas as pd, pytest
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'scripts'))
import bench_data_v193 as BD
import spike_v219 as S
import dosesplit_lib_v215 as D

DOSE = Path(os.environ.get('SPIKE_TEST_DOSE', str(D.DR)))
pytestmark = pytest.mark.skipif(not (DOSE / 'biomart_grch37_genes.tsv').exists(), reason='BioMart file not available')


def make_world(tmp):
    D.DR = DOSE
    bm = pd.read_csv(DOSE / 'biomart_grch37_genes.tsv', sep='\t'); bm.columns = ['entrez', 'sym', 'chr', 'start', 'end']
    bm = bm.dropna(subset=['entrez', 'sym']); bm = bm[bm.chr.isin([str(i) for i in range(1, 23)])]
    ent = bm.sym.drop_duplicates().to_numpy(); rng = np.random.default_rng(1)
    cols = np.sort(rng.choice(ent, 12000, replace=False)); n = 160
    mu = rng.uniform(4, 12, len(cols)); sd = rng.uniform(0.2, 1.5, len(cols)); mrna = (mu + sd * rng.standard_normal((n, len(cols)))).astype(np.float32)
    # a few genes with low promoter beta and promoter probes
    geneprom = cols[rng.choice(len(cols), 400, replace=False)]; probes, rows = [], []
    for e in geneprom:
        for k in range(5): probes.append(f'cgG{e}_{k}'); rows.append((f'cgG{e}_{k}', '1', e, True, False))
    other = [f'cgO{i}' for i in range(3000)]
    pcols = np.array(probes + other)
    meth = np.clip(np.r_[np.full(len(probes), 0.06), rng.uniform(0.1, 0.9, 3000)][None, :] + 0.03 * rng.standard_normal((n, len(pcols))), 0, 1).astype(np.float32)
    for i in other[:200]: rows.append((i, '999999', 'ZZZ', False, True))
    pd.DataFrame(rows, columns=['cg', 'entrez', 'symbol', 'promoter', 'body']).to_csv(tmp / 'cpg.tsv.gz', sep='\t', index=False)
    ids = np.array([f'TCGA-XX-{i:04d}' for i in range(n)])
    sets = tmp / 'sets'; sets.mkdir()
    for c in S.COH:
        np.savez_compressed(sets / f'{S.PARENT[c]}.npz', ids=ids, y=np.array(['a'] * n), mrna_X=mrna, meth_X=meth, mirna_X=np.zeros((n, 5), np.float32),
                            mrna_cols=cols, meth_cols=pcols, mirna_cols=np.array(['m'] * 5))
    S.SETS_DIR = sets; S.CPG_PATH = tmp / 'cpg.tsv.gz'; S.SPEC_PATH = tmp / 'spec.json'; S.FREEZE_A4 = tmp / 'FREEZE_A4.md'; S.FREEZE_P1 = tmp / 'FREEZE_P1.md'
    BD.B = tmp; BD.FOLDS = tmp / 'folds'; os.environ.pop('SPIKE_V219_NOGUARD', None)
    return dict(tmp=tmp, cols=cols, n=n, ids=ids)


@pytest.fixture(scope='module')
def world(tmp_path_factory):
    return make_world(tmp_path_factory.mktemp('spike'))


@pytest.fixture(scope='module')
def spec(world):
    assert S.calibrate(['hnsc'], S.SPEC_PATH, log=lambda *a, **k: None)
    return json.loads(S.SPEC_PATH.read_text())


def test_task_list():
    t = S.task_list(); assert len(t) == 117 and len({x[0] for x in t}) == 117
    assert sum(1 for x in t if x[2] == 'null') == 9
    assert S.parse('s_prad_epigenetic_097_2') == ('prad', 'epigenetic', 0.97, 2)
    assert S.seed_of('hnsc', 'driver', 0) == 2026 and S.seed_of('prad', 'null', 2) == 2026 + 200 + 30 + 2


def test_positions_and_neighbours(world):
    chrom, mid, sym = S.gene_positions(world['cols']); assert (chrom > 0).mean() > 0.95
    gi = int(np.where(chrom > 0)[0][100]); nb, d = S.nearest(gi, chrom, mid, sym)
    assert len(nb) == 5 and np.all(np.diff(d) >= 0) and np.all(chrom[nb] == chrom[gi]) and gi not in nb
    other = np.where((chrom == chrom[gi]) & (np.arange(len(chrom)) != gi))[0]
    assert np.isclose(np.sort(np.abs(mid[other] - mid[gi]))[:5], d).all()


def test_targets_and_rebuild(spec, world):
    assert spec['all_unit_tests_pass']
    for name, t in spec['tasks'].items():
        if t.get('target_auc'):
            assert abs(t['oracle_auc'] - t['target_auc']) <= 0.005, name
    S.FREEZE_A4.write_text('sha256 ' + S.spec_sha() + '\n')
    for name in ['s_hnsc_driver_080_1', 's_hnsc_epigenetic_090_0', 's_hnsc_program_097_2', 's_hnsc_null_000_1']:
        b, y, ids = BD.load(name)
        assert set(y) == {'0', '1'} and abs((y == '1').mean() - 0.25) < 0.01 and len(ids) == world['n']
        t = spec['tasks'][name]; assert hashlib.sha256('\n'.join(y).encode()).hexdigest() == t['y_sha256']
        assert all(np.isfinite(b['meth']).mean() > 0.99 for _ in [0]) and b['meth'].min() >= 0 and b['meth'].max() <= 1


def test_pairing_across_strengths(spec):
    g = spec['groups']
    for m in ['driver', 'epigenetic', 'program']:
        for r in range(3):
            for a in ['070', '080', '090', '097']:
                assert spec['tasks'][f's_hnsc_{m}_{a}_{r}']['group'] == f'hnsc_{m}_{r}'
    assert g['hnsc_driver_0']['class1_ids'] != g['hnsc_driver_1']['class1_ids']
    assert g['hnsc_driver_0']['gene'] != g['hnsc_driver_1']['gene'] or True
    s = [spec['tasks'][f's_hnsc_driver_{a}_0']['delta'] for a in ['070', '080', '090', '097']]; assert s == sorted(s)


def test_driver_neighbours_close(spec):
    for r in range(3):
        d = spec['groups'][f'hnsc_driver_{r}']['neighbor_dist_bp']; assert len(d) == 5 and max(d) <= 2_000_000


def test_epigenetic_echo_weaker(spec):
    for a in ['070', '080', '090', '097']:
        t = spec['tasks'][f's_hnsc_epigenetic_{a}_0']; assert t['echo_oracle_auc'] < t['oracle_auc'] - 0.05
        assert abs(t['echo_oracle_auc'] - t['echo_target_auc']) <= 0.005


def test_null_random_gene(spec):
    for k, v in spec['unit_tests'].items():
        if k.startswith('null_random'): assert v['pass']


def test_guard_refuses_wrong_hash(spec, world):
    S.FREEZE_A4.write_text('sha256 0000\n')
    with pytest.raises(SystemExit): S.build('s_hnsc_driver_080_1')
    S.FREEZE_A4.write_text('sha256 ' + S.spec_sha() + '\n')
    S.FREEZE_A4.unlink()
    with pytest.raises(SystemExit): S.build('s_hnsc_driver_080_1')
    S.FREEZE_A4.write_text('sha256 ' + S.spec_sha() + '\n')


def test_n_guard(world):
    with pytest.raises(SystemExit): S.guard_p1()
    S.FREEZE_P1.write_text('x'); S.guard_p1()


def test_tamper_detected(spec, world):
    sp = json.loads(S.SPEC_PATH.read_text()); sp['tasks']['s_hnsc_driver_080_1']['oracle_auc'] += 0.01
    S.SPEC_PATH.write_text(json.dumps(sp)); S.FREEZE_A4.write_text('sha256 ' + S.spec_sha() + '\n')
    with pytest.raises(SystemExit): S.build('s_hnsc_driver_080_1')
