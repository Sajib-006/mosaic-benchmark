#!/usr/bin/env python3
"""v227 unit tests (checklist item 6). Synthetic data only. Run: python3 test_v227.py [ROOT]. Exit code 1 if any test fails."""
import sys, hashlib
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import v227_lib as L
from sklearn.model_selection import StratifiedKFold
from sklearn.metrics import f1_score
fails = []
def check(name, ok, info=''):
    print(('PASS ' if ok else 'FAIL ') + name, info, flush=True)
    if not ok: fails.append(name)
rng = np.random.RandomState(0); n = 360; cancer = np.array(['A'] * 150 + ['B'] * 120 + ['C'] * 90); y = (rng.uniform(size=n) < 0.3).astype(int)
mk = lambda w: (rng.normal(size=(n, w)) + 0.8 * y[:, None] * (rng.uniform(size=w) < 0.1)).astype(np.float32)
blocks = {'mrna': mk(300), 'meth': mk(250), 'mirna': mk(60), 'rppa': mk(40)}; blocks['rppa'][::7, :5] = np.nan; C = L.onehot(cancer)
folds = L.outer_folds(cancer); tr0, te = folds[0]
# 1 test rows do not change the fit
b2 = {k: v.copy() for k, v in blocks.items()}
for k in b2: b2[k][te] = rng.normal(size=b2[k][te].shape) * 5
order = L.TCGA_BLOCKS; o1 = L.fit_fold(blocks, C, y, tr0, te, 0, 'F', order, niter=3); o2 = L.fit_fold(b2, C, y, tr0, te, 0, 'F', order, niter=3)
check('test rows do not change the fit (inner scores)', all(abs(o1[k][1] - o2[k][1]) < 1e-12 for k in o1), {k: round(o1[k][1], 4) for k in o1})
p1 = L.prefilter_block(blocks['mrna'], tr0, 0.0, topk=100); p2 = L.prefilter_block(b2['mrna'], tr0, 0.0, topk=100); check('prefilter on training rows only', np.array_equal(p1[tr0], p2[tr0]))
# 2 MRNA head of LE equals MRNA to 1e-12
inner = StratifiedKFold(3, shuffle=True, random_state=L.SEED + 0); pf = L.prefilter(blocks, tr0, order)
hs = L.heads_stack(pf, C, y, tr0, te, 2, inner, order, niter=3); rs, X = L.head_search(pf['mrna'], C, y, tr0, inner, niter=3)
check('MRNA head of LE equals MRNA to 1e-12', np.abs(hs['mrna'][0] - rs.predict_proba(X[te])).max() < 1e-12)
# 3 subsample inside the training fold and sizes nested
ords = L.subsample_order(tr0, cancer, y, 5); ok_in = set(ords) == set(tr0); nested = all(np.array_equal(ords[:m][:m], ords[:m]) for m in (50, 100))
o_b = L.subsample_order(tr0, cancer, y, 5); check('subsample inside training fold, nested, deterministic', ok_in and nested and np.array_equal(ords, o_b) and not (set(ords[:100]) & set(te)))
sh = [np.mean(y[ords[:100]]), np.mean(y[tr0])]; check('prefix keeps the class share', abs(sh[0] - sh[1]) < 0.06, sh)
# 4 cancer-type block in every block and not filtered
w = 40; q = C.shape[1]; head = L.head_pipe(w, q, 5); Xh = np.hstack([pf['mrna'][:, :w], C]); head.fit(Xh[tr0], y[tr0]); T = head.named_steps['t'].transform(Xh[tr0])
check('cancer block passes through the head selector', np.allclose(T[:, -q:], C[tr0]) and T.shape[1] == 5 + q)
sel = L.selector({'a': 30, 'b': 20}, 5, q); Xs = np.hstack([pf['mrna'][:, :30], pf['meth'][:, :20], C]); Ts = sel.fit(Xs[tr0], y[tr0]).transform(Xs[tr0]); check('cancer block passes through the concat selector', np.allclose(Ts[:, -q:], C[tr0]) and Ts.shape[1] == 10 + q)
# 5 planting leaves features unchanged, z_R uncorrelated with z_M inside each cancer, share 30 percent, u = 0 has no layer weight
Xm = L.scale_within(blocks['mrna'], cancer); Ry = L.scale_within(blocks['meth'], cancer); PM = L.top_pcs(Xm, 10); PR = L.top_pcs(Ry, 10)
h0 = [hashlib.sha256(a.tobytes()).hexdigest() for a in (Xm, Ry, PM, PR)]
yp, zM, zR = L.draw_planted(PM, PR, Ry, cancer, 0.5, 'dense', 11); h1 = [hashlib.sha256(a.tobytes()).hexdigest() for a in (Xm, Ry, PM, PR)]; check('planting leaves every feature hash unchanged', h0 == h1)
cc = [abs(np.corrcoef(zM[cancer == c], zR[cancer == c])[0, 1]) for c in 'ABC']; check('z_R uncorrelated with z_M inside each cancer', max(cc) < 1e-8, cc)
check('positive share 30 percent inside every cancer', all(abs(yp[cancer == c].mean() - 0.3) < 0.01 for c in 'ABC'), [round(yp[cancer == c].mean(), 3) for c in 'ABC'])
ya, _, _ = L.draw_planted(PM, PR, Ry, cancer, 0.0, 'dense', 11); yb, _, _ = L.draw_planted(PM, PR * 3 + 1, Ry * 2, cancer, 0.0, 'dense', 11); check('at u = 0 the layer-only direction has no weight', np.array_equal(ya, yb))
ys, _, zRs = L.draw_planted(PM, PR, Ry, cancer, 1.0, 'sparse', 12); check('sparse kind runs and keeps 30 percent', all(abs(ys[cancer == c].mean() - 0.3) < 0.01 for c in 'ABC'))
# 6 shuffled layers
bs, perm = L.shuffle_layers(blocks, cancer, 3); ok = np.array_equal(bs['mrna'], blocks['mrna']) and all(np.array_equal(bs[k], blocks[k][perm], equal_nan=True) for k in ('meth', 'mirna', 'rppa')) and all(set(perm[cancer == c]) == set(np.where(cancer == c)[0]) for c in 'ABC')
check('shuffled layers keep mRNA, labels and cancer type in place', ok and not np.array_equal(perm, np.arange(n)))
# 7 zero score, INT pick and tie rule
check('zero score is set to 0.01', L.score_floor(0.0) == 0.01 and L.score_floor(0.4) == 0.4)
rows = {'LE': (None, 0.5), 'late_stack': (None, 0.7), 'ENET': (None, 0.7), 'L2C': (None, 0.6), 'XGB': (None, 0.1)}
check('INT pick and tie rule (first row in pool order)', L.pick_int(rows, L.INT_POOL) == 'late_stack' and L.pick_int({'MRNA': (None, 0.5), 'ENET_M': (None, 0.5), 'L2C_M': (None, 0.4), 'XGB_M': (None, 0.5)}, L.INT_M_POOL) == 'MRNA')
# 8 TOST equals v222 function
try:
    root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).parent.parent; sys.path.insert(0, str(root / 'scripts')); import v222_common as V
    yy = rng.normal(0.01, 0.05, 40); cl = np.repeat(np.arange(10), 4); a = L.tost(yy, cl); b = V.tost(yy, cl)
    check('TOST equals the v222 function', all(abs(a[k] - b[k]) < 1e-12 for k in ('mu', 'se', 'p', 'ratio')), (a['p'], b['p']))
except Exception as e: check('TOST equals the v222 function', False, repr(e)[:120])
# 9 chance value equals a simulated blind caller
big = 400000; ok = True
for p, q in ((0.3, 0.3), (0.3, 0.5), (0.1, 0.2), (0.5, 0.5)):
    yt = rng.uniform(size=big) < p; yc = rng.uniform(size=big) < q; sim = f1_score(yt, yc, average='macro'); ok &= abs(sim - L.chance_macro_f1(p, q)) < 0.004
check('chance value c(p, q) equals a simulated blind caller', ok)
# 10 slope and CR2 standard error on a toy table
sl = L.cell_slope([8, 9, 10, 11, 12], [0.1, 0.12, 0.14, 0.16, 0.18]); check('cell slope on a straight line', abs(sl - 0.02) < 1e-12, sl)
v = np.array([1.0, 2.0, 4.0, 3.0]); mu, se, df = L.cr2_mean(v, np.arange(4)); Nn = 4; exp_se = np.sqrt(((v - v.mean()) ** 2 / (1 - 1 / Nn)).sum()) / Nn
check('CR2 standard error on a toy table (one cell per cluster)', abs(se - exp_se) < 1e-12 and df == 3, (se, exp_se))

# ---------------------------------------------------------------- tests added with the fit and score scripts (A1 and Freeze 1)
import tempfile, subprocess, pickle, json
import fit_v227 as F, scorelib_v227 as S
import pandas as pd
# 11 dual ridge equals the primal form and sklearn Ridge (out of fold, seed 2027)
from sklearn.linear_model import Ridge
from sklearn.model_selection import KFold
Xr = rng.normal(size=(120, 60)).astype(np.float32); Yr = (Xr[:, :5] @ rng.normal(size=(5, 4)) + rng.normal(size=(120, 4))).astype(np.float32)
Rd, r2d, bd = L.ridge_residual(Xr, Yr, lams=(1, 10, 100), dual=True); Rp, r2p, bp = L.ridge_residual(Xr, Yr, lams=(1, 10, 100)); Pk = np.zeros_like(Yr)
for a_, b_ in KFold(5, shuffle=True, random_state=2027).split(np.zeros(120)): Pk[b_] = Ridge(alpha=bd, fit_intercept=False).fit(Xr[a_], Yr[a_]).predict(Xr[b_])
check('dual ridge equals the primal form and sklearn Ridge', bd == bp and np.abs(Rd - Rp).max() < 1e-4 and np.abs((Yr - Pk) - Rd).max() < 1e-4, (bd, float(np.abs(Rd - Rp).max())))
# 12 a ridge fit inside one cancer does not use the other cancers (A1): changing rows of cancer B leaves the residual of cancer A unchanged
Xc = rng.normal(size=(n, 40)).astype(np.float32); Yc = rng.normal(size=(n, 6)).astype(np.float32); ra = np.where(cancer == 'A')[0]; Xc2 = Xc.copy(); Xc2[cancer == 'B'] *= 7; Yc2 = Yc.copy(); Yc2[cancer == 'B'] += 3
check('single-cancer ridge uses its own cancer only', np.array_equal(L.ridge_residual(Xc[ra], Yc[ra], dual=True)[0], L.ridge_residual(Xc2[ra], Yc2[ra], dual=True)[0]))
# 13 real label loader, permuted block, oracle rows
with tempfile.TemporaryDirectory() as td:
    tsv = Path(td) / 'x.tsv'; pd.DataFrame({'patient': ['p3', 'p1', 'p5'], 'cancer': ['A', 'A', 'B'], 'label': [1, 0, 1]}).to_csv(tsv, sep='\t', index=False)
    yy, rr = F.load_real_y(tsv, {f'p{i}': i for i in range(6)}, 6); check('real label loader (zeros outside the call set)', yy.tolist() == [0, 0, 0, 1, 0, 1] and rr.tolist() == [3, 1, 5])
perm = np.random.RandomState(1).permutation(n); pb = F.PermBlock(blocks['meth'], perm)
check('PermBlock equals the permuted block and gives the same prefilter', np.array_equal(pb[:, 3:20], blocks['meth'][perm][:, 3:20]) and np.array_equal(L.prefilter_block(pb, tr0, 0.0, topk=50), L.prefilter_block(blocks['meth'][perm], tr0, 0.0, topk=50)))
zMo = rng.normal(size=n); zRo = rng.normal(size=n); yo = ((zMo + 2 * zRo + rng.normal(size=n) * 0.5) > 1).astype(int); orr = F.oracle_rows(zMo, zRo, C, yo, tr0, te)
check('oracle rows return probabilities of the test rows, the full oracle reads the layer-only direction', orr['ORACLE_F'][0].shape == (len(te), 2) and f1_score(yo[te], orr['ORACLE_F'][0].argmax(1), average='macro') > f1_score(yo[te], orr['ORACLE_M'][0].argmax(1), average='macro'))
# 14 scoring pieces on synthetic tables
check('crossing between u values and at the first u', S.crossing((0.25, 0.5, 0.75, 1.0), (0.0, 0.1, 0.2, 0.3), 0.05)[0] == 0.375 and S.crossing((0.25, 0.5), (0.06, 0.2), 0.05) == (0.25, 'at_or_below_first') and S.crossing((0.25, 0.5), (0.0, 0.01), 0.05)[0] is None)
check('Holm step-down', S.holm([0.001, 0.2, 0.012]) == [True, False, True] and S.holm([0.04, 0.03, 0.2]) == [False, False, False])
yv = np.array([0.1, 0.12, 0.3, 0.28, 0.5, 0.55]); cv = np.array([0, 0, 1, 1, 2, 2]); sdw, sdb = S.variance_components(yv, cv); check('variance parts', abs(sdw - np.sqrt(((np.array([0.1, 0.12, 0.3, 0.28, 0.5, 0.55]) - np.repeat([0.11, 0.29, 0.525], 2)) ** 2).sum() / 3)) < 1e-12 and sdb > 0.15)
ci = S.ci90(yv, cv); check('90 percent interval matches the CR2 statistic', abs(ci['mu'] - yv.mean()) < 1e-12 and ci['df'] == 2 and ci['lo'] < ci['mu'] < ci['hi'])
# 15 verdict words
import score_v227 as SV
base = dict(flat=False, falls=False, tie_at_max=False, ahead_at_max=False)
cases = [(dict(base, falls=True, ahead_at_max=True), True, 'SIZE RULE'), (dict(base, flat=True, ahead_at_max=True), True, 'FUSION AHEAD FLAT'), (dict(base, flat=True, tie_at_max=True), True, 'FLAT TIE'), (dict(base, flat=True, tie_at_max=True), False, 'FLAT TIE UNREAD'),
         (dict(base, falls=True, tie_at_max=True), False, 'CATCH-UP'), (dict(base), True, 'NOT SETTLED')]
check('verdict words in the order of section 9', all(SV.verdict(h, u) == w for h, u, w in cases))
# 16 H2 on a toy table: a flat table is called flat and a falling one falls
rows_ = []
for lab in range(4):
    for c in range(6):
        for nn_ in (250, 500, 1000, 2000, 4000): rows_.append(dict(job=f'j{lab}', cell=f'c{c}', size=nn_, yy=float(rng.normal(0, 0.003))))
Wt = pd.DataFrame(rows_); h = SV.h2_pair(Wt, 'yy'); check('flat toy table is flat and ties', h['flat'] and h['tie_at_max'] and not h['falls'], (h['slope']['beta'], h['slope']['p_flat']))
Wt['yy2'] = Wt.yy - 0.03 * np.log2(Wt['size'] / 250); h2 = SV.h2_pair(Wt, 'yy2'); check('falling toy table falls, fusion ahead at the top size and the size rule is finite', h2['falls'] and h2['ahead_at_max'] and np.isfinite(h2['size_rule']['n_star']), h2['size_rule'])
# 17 K4 band: a blind caller sits inside the band, a row far above chance does not
fake = []
for pm in range(5):
    for cc in 'ABC':
        for r_, sc_ in (('MRNA', None), ('LE', 0.80)):
            p_, q_ = 0.3, 0.3; s_ = L.chance_macro_f1(p_, q_) + rng.normal(0, 0.005) if sc_ is None else sc_; fake.append(dict(mode='p3s', job=f'perm__x__{pm}', size=240, draw=0, cell=cc, row=r_, s=s_, p=p_, q=q_, n=240))
kk = S.k4_single(pd.DataFrame(fake)); check('K4 band: chance row inside, a row far above chance outside', (not kk['MRNA']['outside']) and kk['LE']['outside'], kk)
# 18 job lists, reuse of pilot fits, counts (needs the step 0 files, so skipped where they are absent)
if (F.DOC / 'v227/tasklist_v227.json').exists():
    cnt = {m: len(F.units(m)) for m in F.PILOT_MODES}; check('pilot unit counts', cnt == {'p1': 200, 'p2s': 560, 'p2p': 56, 'p3s': 175, 'p3p': 6}, cnt)
    jr = F.jobs('main_real'); jp = [j for j in jr if j['pilot']][0]; jn = [j for j in jr if not j['pilot']][0]
    pm_ = F.pred_path('main_real', jp, 250, 1, 2, 'M', False); pf_ = F.pred_path('main_real', jp, 250, 1, 2, 'F', False); pn_ = F.pred_path('main_real', jp, 250, 2, 2, 'M', False)
    check('main fits reuse pilot files and never refit them', '/p1/' in str(pm_) and '/main_real/' in str(pf_) and '/main_real/' in str(pn_))
    jpp = [j for j in F.jobs('main_planted_pooled') if j['pilot']][0]; check('pooled planted reuse only folds 0 and 1 at sizes 250 and 4000', '/p2p/' in str(F.pred_path('main_planted_pooled', jpp, 4000, 0, 1, 'O', False)) and '/main_planted_pooled/' in str(F.pred_path('main_planted_pooled', jpp, 4000, 0, 2, 'O', False)) and '/main_planted_pooled/' in str(F.pred_path('main_planted_pooled', jpp, 1000, 0, 1, 'O', False)))
    # 19 plumbing of the scorer on FAKE predictions with random labels (no real label is scored): p3p on the real fold files
    with tempfile.TemporaryDirectory() as td:
        F.PRED = Path(td)
        for j, n_, d_, f_ in F.units('p3p'):
            te_ = np.load(F.PD / 'folds' / f"{j['fold_file']}.npz")[f'te_f{f_}']; yf = (rng.uniform(size=len(te_)) < 0.3).astype(int)
            for g_ in ('M', 'F'):
                for x_ in (False, True):
                    names = {('M', False): ['MRNA', 'ENET_M', 'L2C_M'], ('M', True): ['XGB_M'], ('F', False): ['LE', 'late_stack', 'ENET', 'L2C', 'head_mrna', 'head_meth', 'head_mirna', 'head_rppa'], ('F', True): ['XGB']}[(g_, x_)]
                    pr_ = {k: (np.column_stack([1 - (v := rng.uniform(size=len(te_))), v]), float(rng.uniform())) for k in names}; p_ = F.pred_path('p3p', j, n_, d_, f_, g_, x_); p_.parent.mkdir(parents=True, exist_ok=True)
                    pickle.dump(dict(job=j['job'], size=n_, draw=d_, fold=f_, group=g_, xgb=x_, device='cpu', te=te_, y_te=yf, rows=pr_, sec=1.0, niter=1), open(p_, 'wb'))
        miss = S.missing_files(['p3p']); Sx = S.score_mode('p3p', ['MRNA', 'LE', 'INT', 'INT_M', 'LE3'], np.load(F.PD / 'cancer.npy')); k4p = S.k4_pooled(Sx)
        check('scorer plumbing on fake predictions (all rows incl. INT, INT_M, LE3)', not miss and set(Sx.row) == {'MRNA', 'LE', 'INT', 'INT_M', 'LE3'} and len(k4p) == 5 and Sx.s.between(0.01, 1).all(), len(Sx))
# 20 the freeze guards: no freeze, wrong hash, missing code hash all refuse. A correct freeze passes (checked on temporary files, the real freeze is not touched)
import score_pilot_v227 as SP, hashlib as _h
F.PRED = Path('/nonexistent'); here = Path(__file__).parent
def refuses(fn, *a):
    try: fn(*a); return False
    except SystemExit as e: return 'refused' in str(e)
with tempfile.TemporaryDirectory() as td:
    td = Path(td); F.DOC = SP.DOC = SV.DOC = td; (td / 'EXPERIMENT_LEDGER.md').write_text('')
    r1 = refuses(F.guard, 'p1'); (td / 'FREEZE_v227_pilot.md').write_text('freeze text'); (td / 'FREEZE_v227_pilot.hash').write_text('0' * 64 + '  x\n'); r2 = refuses(F.guard, 'p1')
    hv = _h.sha256((td / 'FREEZE_v227_pilot.md').read_bytes()).hexdigest(); (td / 'FREEZE_v227_pilot.hash').write_text(hv + '  x\n'); r3 = refuses(F.guard, 'p1')   # hash right, code hashes missing
    codes = ' '.join(_h.sha256((here / c).read_bytes()).hexdigest() for c in ('fit_v227.py', 'v227_lib.py')); (td / 'FREEZE_v227_pilot.md').write_text(codes); hv = _h.sha256(codes.encode()).hexdigest(); (td / 'FREEZE_v227_pilot.hash').write_text(hv + '  x\n')
    ok = not refuses(F.guard, 'p1'); r4 = refuses(F.guard, 'main_real')   # main modes need Freeze 2
    r5 = refuses(SP.guard); r6 = refuses(SV.guard)
check('fit guard: no freeze, wrong hash and missing code hash refuse; a good freeze passes; main modes need Freeze 2', r1 and r2 and r3 and ok and r4, (r1, r2, r3, ok, r4))
check('score guards refuse without the freeze, and without the hash in the ledger', r5 and r6, (r5, r6))
print('FAILED:', fails) if fails else print('ALL PASSED'); sys.exit(1 if fails else 0)
