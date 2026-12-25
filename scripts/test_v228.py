#!/usr/bin/env python3
"""Unit tests for the v228 code. Prints ALL PASSED. Run on ARC: venv/bin/python scripts/test_v228.py (needs data/processed/v227 and v228 and docs/v228)."""
import sys, subprocess, tempfile, shutil, json
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import v227_lib as L, fit_v228 as F, scorelib_v228 as S, fit_v227 as F7
ok = []


def t(name):
    def deco(fn): fn(); ok.append(name); print('ok', name); return fn
    return deco


@t('crossing with a corrected curve')
def _():
    us = [0, .125, .25, .375, .5, 1]; ms = [0, .01, .03, .06, .09, .3]; v, flag = S.crossing(us, ms, S.DELTA); assert 0.25 < v < 0.375 and flag == ''
    assert S.crossing(us, [0, 0, 0, 0, 0, 0.01], S.DELTA) == (None, 'not_reached')


def synth(effect, n_c=12, seed=0):
    rng = np.random.RandomState(seed); rows = []
    for layer in ('meth', 'mirna', 'rppa'):
        for u in S.US_ALL:
            for kind in ('dense', 'sparse'):
                for d in ((0, 1) if u == 0 else (0,)):
                    for c in range(n_c): rows.append(dict(job=f'{layer}{u}{kind}{d}', layer=layer, u=u, pkind=kind, draw=d, cell=f'C{c}', gB=0.02 + effect(u) + rng.normal(0, 0.005), gO=0.0, gA=0.0))
    return pd.DataFrame(rows)


@t('baseline correction removes the u = 0 level and u* is found')
def _():
    W = S.baseline_correct(synth(lambda u: 0.4 * u)); g = W[W.u == 0.0]['gB_c']; assert abs(g.mean()) < 0.01
    us = S.u_star(W, 'meth'); assert us['u_star'] is not None and abs(us['u_star'] - S.DELTA / 0.4) < 0.03, us
    b = S.boot_u_star(W, 'meth', B=200); assert b['lo'] <= b['hi'] and b['share_not_reached'] == 0
    W0 = S.baseline_correct(synth(lambda u: 0.0)); assert S.u_star(W0, 'meth')['u_star'] is None


@t('baseline correction: a constant gain at all u (a level shift) never crosses')
def _():
    W = S.baseline_correct(synth(lambda u: 0.0)); assert abs(W[W.u == 1.0]['gB_c'].mean()) < 0.01


@t('tie words')
def _():
    rng = np.random.RandomState(1); n = 60; W = pd.DataFrame(dict(yB=rng.normal(0.0, 0.03, n), cell=[f'C{i % 12}' for i in range(n)])); assert S.tost_row(W, 'yB')['word'] == 'TIE'
    W['yB'] = rng.normal(-0.2, 0.03, n); assert S.tost_row(W, 'yB')['word'] == 'FUSION AHEAD'
    W['yB'] = rng.normal(0.2, 0.03, n); assert S.tost_row(W, 'yB')['word'] == 'MRNA AHEAD'


@t('u = 0 label does not depend on the layer-only part')
def _():
    rng = np.random.RandomState(0); n = 400; g = np.array(['A'] * 200 + ['B'] * 200); PM = rng.normal(size=(n, 10)); R1 = rng.normal(size=(n, 30)); R2 = rng.normal(size=(n, 30))
    y1, _, _ = L.draw_planted(PM, L.top_pcs(R1, 10), R1, g, 0.0, 'dense', 5); y2, _, _ = L.draw_planted(PM, L.top_pcs(R2, 10), R2, g, 0.0, 'dense', 5); assert (y1 == y2).all()
    y3, _, _ = L.draw_planted(PM, L.top_pcs(R1, 10), R1, g, 0.5, 'dense', 5); assert (y1 != y3).any()


@t('fit script refuses without a valid freeze and does not import the scorer')
def _():
    src = (Path(__file__).parent / 'fit_v228.py').read_text(); assert 'scorelib' not in src and 'f1_score' not in src
    tmp = Path(tempfile.mkdtemp()); old = F.DOC; F.DOC = tmp
    try:
        for kw in ('no freeze', 'bad hash', 'bad code hash'):
            for p in tmp.glob('*'): p.unlink()
            if kw != 'no freeze':
                (tmp / 'FREEZE_v228.md').write_text('hello'); (tmp / 'FREEZE_v228.hash').write_text(('0' * 64 if kw == 'bad hash' else F.sha(tmp / 'FREEZE_v228.md')) + '  x\n')
            try: F.guard('real'); assert False, kw
            except SystemExit as e: assert 'refused' in str(e), kw
    finally: F.DOC = old; shutil.rmtree(tmp)
    r = subprocess.run([sys.executable, str(Path(__file__).parent / 'fit_v228.py'), '--mode', 'real'], capture_output=True, text=True)
    if not (F.DOC / 'FREEZE_v228.md').exists(): assert r.returncode != 0 and 'refused' in (r.stderr + r.stdout)
    r = subprocess.run([sys.executable, str(Path(__file__).parent / 'fit_v228.py'), '--mode', 'real', '--smoke-out', '/tmp/x'], capture_output=True, text=True); assert r.returncode != 0 and 'refused' in (r.stderr + r.stdout)


@t('scorer refuses without a freeze')
def _():
    if not (F.DOC / 'FREEZE_v228.md').exists():
        r = subprocess.run([sys.executable, str(Path(__file__).parent / 'score_v228.py')], capture_output=True, text=True); assert r.returncode != 0 and 'refused' in (r.stderr + r.stdout)


@t('job lists')
def _():
    assert len(F.units('real')) == 17 * 3 * 5 and len(F.units('planted')) == 42 * 5 and len(F.units('k4')) == 3 * 2 * 2, (len(F.units('real')), len(F.units('planted')), len(F.units('k4')))
    reused = 0
    for j, n, d, f in F.units('real'):
        for g in ('M',):
            p = F.pred_path('real', j, n, d, f, g, False)
            if j['pilot']: assert 'artifacts/v227/p1' in str(p) and p.exists(), p; reused += 1
            else: assert 'artifacts/v228/real' in str(p)
        assert 'artifacts/v228/real' in str(F.pred_path('real', j, n, d, f, 'F', False))
    assert reused == 8 * 3 * 5
    names = [j['job'] for j in F.jobs('planted')]; assert len(set(names)) == 42; us = sorted({j['meta']['u'] for j in F.jobs('planted')}); assert us == [0.0, 0.125, 0.25, 0.375, 0.5, 1.0]
    assert sum(1 for j in F.jobs('planted') if j['meta']['u'] == 0.0) == 12 and all(j['sizes'] == {4000: 1} for j in F.jobs('planted'))


@t('planted files: labels only, folds disjoint and nested, seeds fresh')
def _():
    pl = np.load(F.PD8 / 'planted_tcga.npz'); meta = F.planted_meta(); old = json.loads((F.DOC / 'v227/planted_tcga_v227.json').read_text())['labels']
    assert not ({m['seed'] for m in meta} & {m['seed'] for m in old}) and all(m['seed'] >= L.PSEED + 8000 for m in meta)
    assert set(k.rsplit('__', 1)[1] for k in pl.files) == {'y', 'rows', 'zM', 'zR'}
    cancer = np.load(F.PD7 / 'cancer.npy'); m = meta[7]; y = pl[m['name'] + '__y'].astype(int); fo = np.load(F.PD8 / 'folds' / f"planted_{m['name']}.npz")
    for f in range(5):
        te, od = fo[f'te_f{f}'], fo[f'order_f{f}_d0']; assert not (set(te) & set(od)) and len(od) >= 4000 and len(set(od)) == len(od)
    # rebuild one label from its seed
    Xm = np.load(F.PD7 / 'Xm5000_tcga.npy'); Rl = np.load(F.PD7 / f"R_tcga_{m['layer']}.npy"); i = meta.index(m)
    y2, _, _ = L.draw_planted(L.top_pcs(Xm, 10), L.top_pcs(Rl, 10), Rl, cancer, m['u'], m['kind'], m['seed']); assert (y2 == y).all()


print('ALL PASSED', len(ok), 'tests')
