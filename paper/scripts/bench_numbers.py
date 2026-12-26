#!/usr/bin/env python3
"""Numbers for results_benchmark.tex, computed only from local stored tables.
Inputs: artifacts/stats_v218/a3_row_metrics.csv (mean macro-F1 per task and row),
poster/figs_v2/data/fig_mechanism_table.csv (mRNA-only and LE for brca, brca_tcga, kipan, lgg).
Output: paper/numbers/*.csv and a printed summary."""
from pathlib import Path
import numpy as np, pandas as pd

R = Path(__file__).resolve().parents[2]; OUT = R / 'paper/numbers'; OUT.mkdir(exist_ok=True)
d = pd.read_csv(R / 'artifacts/stats_v218/a3_row_metrics.csv')
MAIN = ['LE', 'late_stack', 'l2_concat', 'enet_concat', 'svm_rbf', 'xgboost', 'mrna_only_lr', 'mmdynamics', 'cmgl', 'tabpfnwide', 'mogonet']
SIMPLE = MAIN[:7]; DEEP = MAIN[7:]
OLD = ['brca', 'brca_tcga', 'coadread', 'hnsc', 'kipan', 'lgg', 'prad', 'rosmap', 'stad', 'ucec']
grp = lambda t: 'design' if t in OLD else ('design_driver' if t.startswith('d_') else ('heldout' if t.startswith('f_') else 'panel'))
d = d[d.row.isin(MAIN)].copy(); d['g'] = d.task.map(grp)
W = d.loc[d.groupby('task').f1_macro.idxmax(), ['task', 'g', 'row', 'f1_macro']].rename(columns={'row': 'winner', 'f1_macro': 'best'})
W.to_csv(OUT / 'winners_11classifiers.csv', index=False)
print('winners by group'); print(W.groupby('g').winner.value_counts().to_string())
print('distinct winners all tasks', W.winner.nunique(), 'LE best on', (W.winner == 'LE').sum(), 'of', len(W))
# regret to best of the 11 classifiers
d = d.merge(W[['task', 'best']], on='task'); d['regret'] = d.best - d.f1_macro
d['ratio_to_best'] = d.f1_macro / d.best
reg = d.groupby(['g', 'row']).regret.agg(['mean', 'sem', 'count']).reset_index(); reg.to_csv(OUT / 'regret_by_group_row.csv', index=False)
deeptasks = sorted(d[d.row.isin(DEEP)].task.unique())
r21 = d[d.task.isin(deeptasks)].groupby('row').agg(mean_regret=('regret', 'mean'), se=('regret', 'sem'), n=('regret', 'count'), wins=('regret', lambda x: int((x == 0).sum())))
r21.to_csv(OUT / 'regret_tasks_with_deep_rows.csv'); print('tasks with deep rows', len(deeptasks)); print(r21.round(4).to_string())
# deep vs best simple per task
rows = []
for t, g in d.groupby('task'):
    s = g[g.row.isin(SIMPLE)]; bs = s.f1_macro.max(); bsr = s.loc[s.f1_macro.idxmax(), 'row']
    for r in DEEP:
        x = g[g.row == r]
        if len(x): rows.append({'task': t, 'g': g.g.iloc[0], 'deep': r, 'deep_f1': x.f1_macro.iloc[0], 'best_simple_row': bsr, 'best_simple_f1': bs, 'ratio': x.f1_macro.iloc[0] / bs,
                                'LE_f1': g[g.row == 'LE'].f1_macro.iloc[0]})
dv = pd.DataFrame(rows); dv.to_csv(OUT / 'deep_vs_best_simple.csv', index=False)
print('deep vs best simple: pairs', len(dv), 'deep >= best simple', int((dv.ratio >= 1).sum()))
print(dv.groupby('deep').ratio.agg(['median', 'min', 'max', 'count']).round(3).to_string())
bd = dv.groupby('task').agg(best_deep=('deep_f1', 'max'), best_simple=('best_simple_f1', 'first'))
print('tasks where best deep >= best simple', int((bd.best_deep >= bd.best_simple).sum()), 'of', len(bd), list(bd.index[bd.best_deep >= bd.best_simple]))
dv['ratio_LE'] = dv.deep_f1 / dv.LE_f1; print('deep vs LE: pairs above LE', int((dv.ratio_LE > 1).sum()), 'of', len(dv))
# mRNA-only vs LE
m = d[d.row.isin(['mrna_only_lr', 'LE'])].pivot(index='task', columns='row', values='f1_macro').dropna().reset_index()
mt = pd.read_csv(R / 'poster/figs_v2/data/fig_mechanism_table.csv', index_col=0)
extra = pd.DataFrame({'task': ['brca', 'brca_tcga', 'kipan', 'lgg'], 'LE': mt.loc[['brca', 'brca_tcga', 'kipan', 'lgg'], 'le'].values,
                      'mrna_only_lr': mt.loc[['brca', 'brca_tcga', 'kipan', 'lgg'], 'mrna'].values})
m = pd.concat([m, extra], ignore_index=True); m['g'] = m.task.map(grp); m['ratio'] = m.mrna_only_lr / m.LE
m.to_csv(OUT / 'mrna_vs_le.csv', index=False)
for g, x in list(m.groupby('g')) + [('all', m)]:
    print(f'mRNA/LE {g}: n {len(x)} better {(x.ratio > 1).sum()} worse {(x.ratio < 1).sum()} mean ratio {x.ratio.mean():.4f} se {x.ratio.sem():.4f} '
          f'median {x.ratio.median():.4f} min {x.ratio.min():.3f} ({x.loc[x.ratio.idxmin(), "task"]}) max {x.ratio.max():.3f} ({x.loc[x.ratio.idxmax(), "task"]}) within2pct {(abs(x.ratio - 1) <= 0.02).sum()}')

# ---------------------------------------------------------------------------------------------------------------
# Derived numbers of the v224 story lock (section 0 and 8). Plain arithmetic on stored CSV and JSON files, no model fit.
# All three are post hoc and descriptive. Output: paper/numbers/derived_v224.csv (column "status" says so).
import json
from scipy import stats
derived = []

# 1. Share of the score kept without methylation, split by how the label is defined (late fusion, head left out).
p = pd.read_csv(R / 'figures/v222/missing_panelA_share_kept_per_task.csv')
x = p[(p.row == 'late_equal') & (p['mode'] == 'drop') & (p.cond == 'drop_meth')]
epi = x[x.cls == 'epigenetic']; oth = x[x.cls != 'epigenetic']
for name, s in [('meth_loss_epigenetic_all', epi), ('meth_loss_epigenetic_methylation_defined', epi[epi.circular]),
                ('meth_loss_epigenetic_other_definition', epi[~epi.circular]), ('meth_loss_other_labels', oth)]:
    derived.append({'name': name, 'value': s.share_kept.mean(), 'se': s.share_kept.sem(), 'n_tasks': len(s), 'status': 'post hoc, descriptive'})

# 2. Outside tie on tasks where MRNA or late fusion reaches macro-F1 0.65 outside. Same CR2 test by cohort as the primary.
def cr2_mean(y, coh):
    y = np.asarray(y, float); coh = np.asarray(coh); N = len(y); mu = y.mean(); V = 0.0
    for g in np.unique(coh):
        i = coh == g; S = float((y[i] - mu).sum()); h = i.sum() / N; V += S * S / (1 - h) if h < 1 else S * S
    return mu, float(np.sqrt(V) / N), max(len(np.unique(coh)) - 1, 1)
def tost(y, coh, delta=-np.log(0.95)):
    mu, se, df = cr2_mean(y, coh); lo = 1 - stats.t.cdf((mu + delta) / se, df); hi = stats.t.cdf((mu - delta) / se, df); q = stats.t.ppf(0.95, df)
    return dict(ratio=float(np.exp(mu)), lo=float(np.exp(mu - q * se)), hi=float(np.exp(mu + q * se)), p=float(max(lo, hi)), n=len(y), cohorts=len(np.unique(coh)))
S = json.load(open(R / 'docs/transfer_v222/scored_v222.json'))
tasks = list(S['y']); coh = [S['S10'][t]['cohort'] for t in tasks]; y = [S['y'][t] for t in tasks]
chk = tost(y, coh)   # must give the stored primary numbers back
assert abs(chk['ratio'] - S['primary']['ratio']) < 1e-9 and abs(chk['p'] - S['primary']['p_tost']) < 1e-9, chk
print('primary reproduced', chk)
keep = [i for i, t in enumerate(tasks) if max(S['S10'][t]['f1']['mrna_only_lr'], S['S10'][t]['f1']['late_equal']) >= 0.65]
w = tost([y[i] for i in keep], [coh[i] for i in keep]); print('tasks with macro-F1 >= 0.65 outside', w)
for k, v in w.items(): derived.append({'name': 'outside_tie_f1_0.65_' + k, 'value': v, 'se': np.nan, 'n_tasks': w['n'], 'status': 'post hoc, descriptive'})
# per-task range and cohort means of the primary ratio
rt = np.exp(y); derived += [{'name': 'outside_ratio_min', 'value': rt.min(), 'se': np.nan, 'n_tasks': 30, 'status': 'file value'}, {'name': 'outside_ratio_max', 'value': rt.max(), 'se': np.nan, 'n_tasks': 30, 'status': 'file value'}]

# 3. v217 non-circular reading: mapped row against always using elastic net on the 16 non-circular new tasks.
v = pd.read_csv(R / 'docs/RESULT_v217_mechanism_panel_per_task.csv'); nc = v[v.circular == 0]
best = nc[['LE', 'ENET', 'XGB', 'MRNA', 'L2C']].max(axis=1)
mapped = nc.apply(lambda r: r[{'ENET': 'ENET', 'L2C': 'L2C', 'MRNA': 'MRNA'}[r['map row']]], axis=1)
derived.append({'name': 'v217_noncircular_map_regret', 'value': float((best - mapped).mean()), 'se': float((best - mapped).sem()), 'n_tasks': len(nc), 'status': 'post hoc, descriptive'})
derived.append({'name': 'v217_noncircular_always_enet_regret', 'value': float((best - nc.ENET).mean()), 'se': float((best - nc.ENET).sem()), 'n_tasks': len(nc), 'status': 'post hoc, descriptive'})
dd = pd.DataFrame(derived); dd.to_csv(OUT / 'derived_v224.csv', index=False); print(dd.round(4).to_string())

# ---------------------------------------------------------------------------------------------------------------
# LaTeX macros for the text (paper/numbers/numbers.tex). Every value is read from a stored file named above or below.
J = S; MS = json.load(open(R / 'docs/v222_scores/missing_P2.json')); CV = json.load(open(R / 'docs/v222_scores/curves.json'))
tb = pd.read_csv(R / 'figures/v222/curves_panelA_tost_by_size.csv'); ap = pd.read_csv(R / 'figures/v222/allpat_panelA_ratio_per_task.csv')
dg = pd.read_csv(R / 'figures/v222/diablo_panelA_per_task.csv'); pa = pd.read_csv(R / 'figures/v222_outside/panel_a.csv')
mk = pd.read_csv(R / 'figures/v222/missing_panelA_share_kept_mean.csv'); ob = pd.read_csv(R / 'figures/v217/panel_c_observed.csv').iloc[0]
dd2 = dd.set_index('name').value
def g(x, n=3): return f'{x:.{n}f}'
def pp(p): return g(p, 3) if p >= 0.01 else (f'{p:.4f}'.rstrip('0') if p > 0.0001 else 'below 0.0001')
def pv(p): return 'below 0.0001' if p < 0.0001 else f'{p:.4f}'.rstrip('0') if p < 0.001 else g(p, 3)
M = {}
P = J['primary']; M.update(OutRatio=g(P['ratio']), OutLo=g(P['ci90_ratio'][0], 4), OutHi=g(P['ci90_ratio'][1], 4), OutP=f"{P['p_tost']:.4f}", OutN=P['n'], OutCoh=P['cohorts'])
M.update(OutMin=g(rt.min()), OutMax=g(rt.max())); cm_ = pa.groupby('cohort').ratio_mrna_over_le.apply(lambda v: float(np.exp(np.log(v).mean()))); M.update(CohMin=g(cm_.min()), CohMax=g(cm_.max()))
M.update(LooMax=f"{max(J['S5_loco'].values()):.4f}", MarginP=pv(J['S1_margin93']['p_tost']), QuantRatio=g(J['S4_quantile']['ratio']), QuantP=f"{J['S4_quantile']['p_tost']:.4f}",
         PoolRatio=g(J['S3_pooled_v220']['ratio'], 4), PoolLo=g(J['S3_pooled_v220']['ci90_ratio'][0], 4), PoolHi=g(J['S3_pooled_v220']['ci90_ratio'][1], 4), PoolP=f"{J['S3_pooled_v220']['p_tost']:.4f}",
         IntRatio=g(J['S7']['vs_INT']['ratio']), IntLo=g(J['S7']['vs_INT']['ci90_ratio'][0]), IntHi=g(J['S7']['vs_INT']['ci90_ratio'][1]), IntP=f"{J['S7']['vs_INT']['p_tost']:.4f}",
         HindRatio=g(J['S7']['vs_best_other_hindsight']['ratio']), SameRatio=g(J['S8']['tost_tcga']['ratio']), SameLo=g(J['S8']['tost_tcga']['ci90_ratio'][0]), SameHi=g(J['S8']['tost_tcga']['ci90_ratio'][1]), SameP=f"{J['S8']['tost_tcga']['p_tost']:.4f}",
         WellRatio=g(dd2['outside_tie_f1_0.65_ratio']), WellLo=g(dd2['outside_tie_f1_0.65_lo']), WellHi=g(dd2['outside_tie_f1_0.65_hi']), WellP=f"{dd2['outside_tie_f1_0.65_p']:.4f}", WellN=int(dd2['outside_tie_f1_0.65_n']), WellCoh=int(dd2['outside_tie_f1_0.65_cohorts']),
         ShareMin=g(min(J['S8']['share_kept'][k] for k in ['late_equal', 'enet_concat', 'xgboost', 'mrna_only_lr', 'l2_concat', 'svm_rbf', 'late_stack', 'best_simple']), 2),
         ShareMax=g(max(J['S8']['share_kept'][k] for k in ['late_equal', 'enet_concat', 'xgboost', 'mrna_only_lr', 'l2_concat', 'svm_rbf', 'late_stack', 'best_simple']), 2),
         ShareMrna=g(J['S8']['share_kept']['mrna_only_lr'], 2), ShareLe=g(J['S8']['share_kept']['late_equal'], 2),
         DrvLe=g(J['S2_driver']['mean_regret_LE']), DrvEnet=g(J['S2_driver']['mean_regret_ENET']), DrvWil=g(J['S2_driver']['wilcoxon_p']), DrvCr=g(J['S2_driver']['cr2_p']), DrvN=J['S2_driver']['n'])
mm_ = pd.read_csv(R / 'paper/numbers/mrna_vs_le.csv'); M.update(TcgaN=len(mm_), TcgaRatio=g(mm_.ratio.mean()), TcgaSE=g(mm_.ratio.sem()), TcgaUp=int((mm_.ratio > 1).sum()), TcgaDown=int((mm_.ratio < 1).sum()))
for i, nme in enumerate(['A', 'B', 'C', 'D', 'E']):
    r = tb.iloc[i]; M[f'Size{nme}'] = g(r.ratio); M[f'SizeP{nme}'] = pp(r.p); M[f'SizeHi{nme}'] = g(r.hi90)
    ci = CV['c3_int'][str(r['size'])]; M[f'Int{nme}'] = g(ci['ratio']); M[f'IntP{nme}'] = pp(ci['p'])
M.update(SizeN=int(tb.n_tasks.iloc[0]), SizeCan=int(tb.n_cancers.iloc[0]))
dp_ = pd.read_csv(R / 'figures/v222/curves_panelC_deep_vs_best_simple.csv'); dm = dp_[dp_['size'] == 0.1].groupby('method').ratio.mean(); df_ = dp_[dp_['size'] == 1.0].groupby('method').ratio.mean()
M.update(DeepTenMin=g(dm.min(), 2), DeepTenMax=g(dm.max(), 2), DeepFullMin=g(df_.min(), 2), DeepFullMax=g(df_.max(), 2))
def sk(row, mode, cond): return float(mk[(mk.row == row) & (mk['mode'] == mode) & (mk.cond == cond)]['mean'].iloc[0])
for tag, (rw, md) in dict(Le=('late_equal', 'drop'), EnetMask=('enet_concat', 'mask'), EnetRefit=('enet_concat', 'refit')).items():
    for c, cn in [('drop_meth', 'Meth'), ('drop_mirna', 'Mirna'), ('drop_mrna', 'Mrna')]: M[f'Kept{tag}{cn}'] = g(sk(rw, md, c), 2)
M.update(EpiKept=g(MS['mean_share_epigenetic']), OthKept=g(MS['mean_share_driver_expression']), EpiN=MS['n_epigenetic'], OthN=MS['n_other'], MetP=f"{MS['p_one_sided']:.6f}")
M.update(MetDefKept=g(dd2['meth_loss_epigenetic_methylation_defined']), MetOtherKept=g(dd2['meth_loss_epigenetic_other_definition']))
ar = ap.groupby('row').ratio.mean(); M.update(AllLe=g(ar['late_equal']), AllMrna=g(ar['mrna_only_lr']), AllMrnaRaw=g(ap[ap.row == 'mrna_only_lr']['all'].mean()), AllLeRaw=g(ap[ap.row == 'late_equal'].cc.mean()))
M.update(DiaRatio=g(dg.ratio_best_simple.mean(), 2), DiaLe=g(dg.ratio_le.mean(), 2), DiaBest=int(dg.diablo_is_best.sum()), DiaN=len(dg), DiaAboveSimple=int((dg.ratio_best_simple > 1).sum()))
M.update(VSeventeenMap=g(ob.observed, 4), VSeventeenP=f'{ob.p:.5f}', VSeventeenNcMap=g(dd2['v217_noncircular_map_regret'], 4), VSeventeenNcEnet=g(dd2['v217_noncircular_always_enet_regret'], 4))

v20 = pd.read_csv(R / 'figures/v220/panel_a.csv'); v20m = v20.groupby('row').macro_f1_outside.mean()
M.update(VtwoMrna=g(v20m['MRNA']), VtwoLe=g(v20m['LE']), SlopeVal=g(abs(CV['c2']['mean_slope']), 4) if 'c2' in CV else '', SlopeP=g(CV['c2']['p'], 3), LowPMax=pp(tb.p_low.max()))

# ---------------------------------------------------------------------------------------------------------------
# More macros (added 2026-12-03). Everything that was typed in the Results, Discussion and Abstract is now read from a stored file.
# Design constants of the plans (margin 0.95, second margin 0.93, macro-F1 floor 0.65) are named once here.
import re
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr
MARGIN, MARGIN_ALT, FLOOR = 0.95, 0.93, 0.65
def sci(p):
    e = int(np.floor(np.log10(p))); m = int(round(p / 10 ** e))
    if m == 10: m, e = 1, e + 1
    return f'{m} \\times 10^{{{e}}}'
def pl(p):   # p value as in the text: 'below 0.001' when tiny
    return 'below 0.001' if p < 0.001 else (f'{p:.3f}' if p < 0.1 else f'{p:.2f}')
M.update(BandLo=g(MARGIN, 2), BandHi=g(1 / MARGIN, 3), MarginAlt=g(MARGIN_ALT, 2), WellThr=g(FLOOR, 2))
# --- v220 transfer file (ten earlier tasks, mRNA-only tier)
V20 = json.load(open(R / 'artifacts/transfer_v220_scored/scored_v220.json'))
rows5 = ['late_equal', 'enet_concat', 'xgboost', 'mrna_only_lr', 'l2_concat']
kept5 = {r: np.mean([V20['tasks'][t]['f1'][r] for t in V20['T3']]) / np.mean([V20['tasks'][t]['tcga'][r] for t in V20['T3']]) for r in rows5}
t1 = pd.DataFrame([{'task': t, 'platform': V20['S3'][t]['platform'], 'cohort': V20['S3'][t]['cohort'], 'share': V20['S3'][t]['outside'] / V20['S3'][t]['tcga']} for t in V20['T1']])
M.update(TenKeptMin=g(min(kept5.values()), 2), TenKeptMax=g(max(kept5.values()), 2), FriedmanP=g(V20['S1']['friedman_p'], 2), RhoMean=g(V20['S7']['mean'], 2),
         BestOutRate=g(V20['S8']['outside'], 2), BestTcgaRate=g(V20['S8']['tcga'], 2), TenN=len(V20['T3']), TenCoh=len(V20['S9']),
         TierRna=g(t1[t1.platform == 'rnaseq'].share.mean(), 2), TierArray=g(t1[t1.platform == 'array'].share.mean(), 2),
         TierRnaN=int((t1.platform == 'rnaseq').sum()), TierArrayN=int((t1.platform == 'array').sum()), TierN=len(t1), TierCoh=t1.cohort.nunique(),
         VOutP=g(V20['primary']['p'], 2), PoolN=J['S3_pooled_v220']['n'])
txt20 = (R / 'docs/RESULT_v220_transfer.md').read_text(); mp = re.search(r'power about ([0-9.]+) to ([0-9.]+)', txt20); M['VOutPower'] = f'{mp.group(1)} to {mp.group(2)}'
txtc = (R / 'docs/RESULT_v222_curves.md').read_text(); mc = re.search(r'Power was about ([0-9.]+) to ([0-9.]+)', txtc); M['SizePower'] = f'{mc.group(1)} to {mc.group(2)}'
# --- v222 missing omics, all-patient training, deep rows at 10 percent
MSF = json.load(open(R / 'docs/v222_scores/missing.json'))
M.update(MaskN=MSF['tasks_2a'], AllN=MSF['tasks_2b'], AllMrnaLo=g(MSF['allpat']['mrna_only_lr']['lo']), AllMrnaHi=g(MSF['allpat']['mrna_only_lr']['hi']),
         AllCancers=int(ap.task.map(lambda t: t.split('_')[1] if t.startswith('r_') else t).nunique()))
M['DeepTenN'] = int(min(x['count'] for x in CV['c4_deep'] if x['size'] == 0.1))
M['DeepTenK'] = len({x['method'] for x in CV['c4_deep']})
# --- epigenetic split and v217 panel
xe = x[(x.cls == 'epigenetic')]; M.update(EpiMetN=int(xe.circular.sum()), EpiOtherN=int((~xe.circular).sum()))
V17 = json.load(open(R / 'docs/RESULT_v217_mechanism_panel.json')); pt = pd.read_csv(R / 'docs/RESULT_v217_mechanism_panel_per_task.csv'); ic = pd.read_csv(R / 'paper/numbers/v217_inner_cv_pick.csv')
five = ['LE', 'ENET', 'XGB', 'MRNA', 'L2C']; pt['top'] = pt[five].max(axis=1)
dr = pt[pt['class'] == 'driver']; ep = pt[pt['class'] == 'epigenetic']
M.update(VNew=V17['n_tasks'], VDrvN=V17['counts']['driver'], VEpiN=V17['counts']['epigenetic'], VExprN=V17['counts']['expression'], VShuf=g(V17['T_shuffled_mean'], 4),
         VEpiMrna=g((ep.top - ep.MRNA).mean()), VEpiCirc=int(ep.circular.sum()), VInner=g((ic.max5 - ic.best_simple).mean(), 4),
         VNcN=int((pt.circular == 0).sum()), VDrvLe=g((dr.top - dr.LE).mean()), VDrvEnet=g((dr.top - dr.ENET).mean(), 4), VCircN=int(pt.circular.sum()),
         VTierA=int((pt.tier == 'A').sum()), VTierB=int((pt.tier == 'B').sum()))
M['DrvGap'] = g(J['S2_driver']['mean_regret_LE'] - J['S2_driver']['mean_regret_ENET'])
rep = [json.load(open(f))['diff_run2_vs_run1']['enet_concat'] for f in sorted((R / 'docs/transfer_v222/repro').glob('*.json'))]
M['EnetSD'] = g(np.std(rep), 3)
M['EtsShare'] = f"{100 * json.load(open(R / 'paper/numbers/prad_step0_v213.json'))['driver_share']:.1f}"
# --- biology (MLH1 chain, colon cohort, purity)
ch = pd.read_csv(R / 'figures/bio_v216/fig_b1_chain_panel_abc.csv'); pm = ch.protein[ch.MSI]; po = ch.protein[~ch.MSI]
u = mannwhitneyu(pm, po); M.update(BioN=len(ch), BioMsi=int(ch.MSI.sum()), BioMss=int((~ch.MSI).sum()), BioAuc=g(1 - u.statistic / (len(pm) * len(po))), BioP=sci(u.pvalue))
for k, (a_, b_) in dict(RhoMR=('meth_beta', 'mrna'), RhoRP=('mrna', 'protein'), RhoMP=('meth_beta', 'protein')).items():
    z = ch.dropna(subset=[a_, b_]); M[k] = g(spearmanr(z[a_], z[b_])[0], 2).replace('-', '$-$')
co = pd.read_csv(R / 'figures/bio_v216/fig_b1_replication_panel_cd.csv'); dm_ = co.MLH1_mrna[co.mmr == 'dMMR']; pm_ = co.MLH1_mrna[co.mmr == 'pMMR']; u2 = mannwhitneyu(dm_, pm_)
cx = co[co.cimp.isin(['+', '-'])]; tab = pd.crosstab(cx.mmr, cx.cimp); orr = (tab.loc['dMMR', '+'] * tab.loc['pMMR', '-']) / (tab.loc['dMMR', '-'] * tab.loc['pMMR', '+'])
M.update(ColonAuc=g(1 - u2.statistic / (len(dm_) * len(pm_))), ColonP=sci(u2.pvalue), ColonDmmr=len(dm_), ColonPmmr=len(pm_), ColonOr=g(orr, 1), ColonOrP=sci(fisher_exact(tab.values)[1]))
pu = pd.read_csv(R / 'figures/bio_v216/fig_b3_panel_a.csv').set_index('task')
for k, t in dict(Endo='ucec_MSI', Stad='stad_EBV', Crc='coadread_MSI').items(): M[f'Pur{k}U'] = g(pu.loc[t, 'AUC_unadjusted']); M[f'Pur{k}A'] = g(pu.loc[t, 'AUC_adjusted'])
mb = re.search(r'(\d+) scored tests: (\d+) PASS, (\d+) FAIL', (R / 'docs/RESULT_bio_v216.md').read_text()); M.update(BioTests=mb.group(1), BioPass=mb.group(2), BioFail=mb.group(3))
# --- benchmark section
W = pd.read_csv(R / 'paper/numbers/winners_11classifiers.csv'); wg = lambda gname: W[W.g == gname].winner.value_counts()
M.update(TaskAll=len(W), GrpDesign=int((W.g == 'design').sum()), GrpHeld=int((W.g == 'heldout').sum()), GrpPanel=int((W.g == 'panel').sum()), GrpCna=int((W.g == 'design_driver').sum()),
         WinDesignK=int(wg('design').size), WinHeldK=int(wg('heldout').size), WinAnyK=int(W.winner.nunique()), WinLeEleven=int((W.winner == 'LE').sum()))
for k, r_ in dict(Le='LE', Xgb='xgboost', Enet='enet_concat', Mrna='mrna_only_lr', Ltwo='l2_concat').items(): M[f'WinHeld{k}'] = int(wg('heldout').get(r_, 0))
M.update(WinCnaN=int(W.g.isin(['panel', 'design_driver']).sum()), WinCnaXgb=int(W[W.g.isin(['panel', 'design_driver'])].winner.eq('xgboost').sum()), WinCnaEnet=int(W[W.g.isin(['panel', 'design_driver'])].winner.eq('enet_concat').sum()))
A2 = pd.read_csv(R / 'artifacts/stats_v218/a2_tests.csv'); A2G = pd.read_csv(R / 'artifacts/stats_v218/a2_group.csv').set_index('group')
M.update(WinLeAll=int((A2.best_row == 'LE').sum()), HeldRows=int(A2[A2.group == 'heldout'].n_rows.iloc[0]), TholmAbove=int((A2.p_holm > 0.05).sum()), RealN=int(A2.real.sum()), NullOnlyN=int(((A2.null_p_holm < 0.05) & (A2.real == 0)).sum()))
rg = pd.read_csv(R / 'paper/numbers/regret_tasks_with_deep_rows.csv').set_index('row')
for k, r_ in dict(Enet='enet_concat', Mrna='mrna_only_lr', Le='LE', Stack='late_stack', Ltwo='l2_concat', Xgb='xgboost', Svm='svm_rbf', Cmgl='cmgl', Mmd='mmdynamics', Tab='tabpfnwide', Mog='mogonet').items(): M[f'Reg{k}'] = g(rg.loc[r_, 'mean_regret'])
M.update(RegMrnaN=int(rg.loc['mrna_only_lr', 'n']), RegDeepN=int(rg.loc['LE', 'n']), RegFourN=int(rg.loc['mogonet', 'n']))
dv = pd.read_csv(R / 'paper/numbers/deep_vs_best_simple.csv'); M.update(DeepPairs=len(dv), DeepWins=int((dv.ratio >= 1).sum()), DeepBelow=int((dv.ratio < 1).sum()))
for k, r_ in dict(Mmd='mmdynamics', Cmgl='cmgl', Mog='mogonet', Tab='tabpfnwide').items(): M[f'Med{k}'] = g(dv[dv.deep == r_].ratio.median())  # over all comparisons, as in the figure
dd_ = dv.set_index(['task', 'deep'])
M.update(BrcaMmd=g(dd_.loc[('brca', 'mmdynamics'), 'deep_f1']), BrcaCmgl=g(dd_.loc[('brca', 'cmgl'), 'deep_f1']), BrcaTab=g(dd_.loc[('brca', 'tabpfnwide'), 'deep_f1']), BrcaBest=g(dd_.loc[('brca', 'cmgl'), 'best_simple_f1']),
         TbrcaCmgl=g(dd_.loc[('brca_tcga', 'cmgl'), 'deep_f1']), TbrcaBest=g(dd_.loc[('brca_tcga', 'cmgl'), 'best_simple_f1']), PradMmd=g(dd_.loc[('prad', 'mmdynamics'), 'deep_f1']), PradCmgl=g(dd_.loc[('prad', 'cmgl'), 'deep_f1']),
         PradBest=g(dd_.loc[('prad', 'cmgl'), 'best_simple_f1']), SarcMmd=g(dd_.loc[('f_sarc_hist', 'mmdynamics'), 'deep_f1']), SarcBest=g(dd_.loc[('f_sarc_hist', 'mmdynamics'), 'best_simple_f1']))
for k, gname in dict(Hold='heldout', Des='design', Pan='panel').items():
    r_ = A2G.loc[gname]; M.update({f'{k}Obs': g(r_.obs_mean_gap), f'{k}Null': g(r_.null_mean_gap), f'{k}Fold': g(r_.obs_over_null_mean, 2 if k == 'Hold' else 1), f'{k}P': pl(r_.null_p),
                                   f'Xr{k}Beat': int(r_.picked_beats_LE), f'Xr{k}N': int(r_.n_tasks), f'Xr{k}P': g(r_.sign_p_two_sided, 2 if k != 'Pan' else 3), f'Xr{k}Gain': g(r_.honest_gain_mean)})
M['HoldP'] = g(A2G.loc['heldout'].null_p, 2)
for k, t in dict(Egfr='d_hnsc_egfr', Tp='f_blca_tp53', Cd='m_blca_cdkn2a').items():
    r_ = A2[A2.task == t].iloc[0]; M.update({f'{k}Best': g(r_.best), f'{k}Le': g(r_.LE), f'{k}Lo': g(r_.ci_lo), f'{k}Hi': g(r_.ci_hi)})
tau = pd.read_csv(R / 'artifacts/stats_v218/a3_tau.csv')
for k, c in dict(Bal='bal_acc', Auroc='auroc', Auprc='auprc', Logloss='logloss', Ece='ece').items(): M[f'Tau{k}'] = g(tau[f'tau_{c}'].median(), 2)
md_ = pd.read_csv(R / 'paper/numbers/method_designs.csv').set_index('design').detail
def nums(s): return re.findall(r'[0-9]+\.?[0-9]*', s)
a_, b_, c_ = nums(md_['P3-X ensemble']); M.update(EnsK=a_, EnsN=b_, EnsMargin=c_)
a_, b_, c_ = nums(md_['PaD']); M.update(PadK=a_, PadN=b_, PadMargin=c_)
a_, b_, c_, d_ = nums(md_['DoseSplit']); M.update(DoseK=a_, DoseN=b_, DoseNeed=c_, DoseOf=d_)
M.update(Designs=len(pd.read_csv(R / 'paper/numbers/method_designs.csv')))
# --- design counts
M.update(TaskDes=int(A2G.loc['design'].n_tasks), TaskHeld=int(A2G.loc['heldout'].n_tasks), TaskPan=int(A2G.loc['panel'].n_tasks), CohortN=len(set(S['S10'][t]['cohort'] for t in tasks)))
M.update(NoGradeRatio=g(J['S9_no_grade']['ratio']), NoGradeLo=g(J['S9_no_grade']['ci90_ratio'][0]), NoGradeHi=g(J['S9_no_grade']['ci90_ratio'][1]), NoGradeP=f"{J['S9_no_grade']['p_tost']:.4f}", NoGradeN=J['S9_no_grade']['n'],
         PrecRatio=g(J['S6_precision']['ratio']), PrecLo=g(J['S6_precision']['ci90_ratio'][0]), PrecHi=g(J['S6_precision']['ci90_ratio'][1]), PrecP=f"{J['S6_precision']['p_tost']:.5f}",
         EpiKeptTwo=g(MS['mean_share_epigenetic'], 2), OthKeptTwo=g(MS['mean_share_driver_expression'], 2), MetDefTwo=g(dd2['meth_loss_epigenetic_methylation_defined'], 2), MetOtherTwo=g(dd2['meth_loss_epigenetic_other_definition'], 2),
         NoMrnaLe=g(sk('late_equal', 'drop', 'drop_mrna'), 3))
M.update(GradeN=int(M['OutN']) - int(J['S2_driver']['n']), BestTol=re.search(r'within ([0-9.]+) of best', txt20).group(1))
# --- v222 runtime and memory (descriptive). Source: figures/v222/runtime_panelA_records.csv and runtime_panelB_summary.csv (commit 275118d), docs/RESULT_v222_runtime.md
rtA = pd.read_csv(R / 'figures/v222/runtime_panelA_records.csv'); rtB = pd.read_csv(R / 'figures/v222/runtime_panelB_summary.csv')
rng = lambda rows: (int(rtA[rtA.row.isin(rows)].sec_wall.min() + 0.5), int(rtA[rtA.row.isin(rows)].sec_wall.max() + 0.5))
M['RtLeLo'], M['RtLeHi'] = rng(['late_fusion']); M['RtMrnaLo'], M['RtMrnaHi'] = rng(['mrna_only_lr'])
M['RtDeepLo'], M['RtDeepHi'] = rng(['mmdynamics', 'mogonet', 'cmgl', 'tabpfnwide'])
M['RtGpuMax'] = int(round(rtB.gpu_torch_gb.max())); M['RtTabGpu'] = g(rtB[rtB.row == 'tabpfnwide'].gpu_torch_gb.max(), 1)
M['RtDiablo'] = int(round(rtB[rtB.row == 'diablo'].sec_wall.iloc[0]))
txtr = (R / 'docs/RESULT_v222_diablo.md').read_text(); mr = re.search(r'Mean fold time ([0-9.]+) s, longest ([0-9.]+) s', txtr); M['DiaFullMean'] = int(round(float(mr.group(1)))); M['DiaFullMax'] = int(round(float(mr.group(2))))
RT_ROWS = [('late_fusion', 'LE (late fusion, with stacked late fusion)', 'CPU'), ('mrna_only_lr', 'MRNA', 'CPU'), ('enet_concat', 'ENET', 'CPU'), ('l2_concat', 'L2C', 'CPU'), ('svm_rbf', 'SVM', 'CPU'),
           ('xgboost', 'XGB, CPU', 'CPU'), ('xgboost_cuda', 'XGB, GPU', 'A30'), ('mmdynamics', 'MMDynamics', 'A30'), ('mogonet', 'MOGONET', 'A30 (separate job)'), ('cmgl', 'CMGL', 'A30'), ('tabpfnwide', 'TabPFN-Wide', 'A30'), ('diablo', 'DIABLO', 'CPU')]
RT_TASKS = ['f_paad_grade', 'ucec', 'kipan']
def rcell(r_, t, col, nd):
    x = rtB[(rtB.row == r_) & (rtB.task == t)][col]
    return '--' if len(x) == 0 or pd.isna(x.iloc[0]) else f'{x.iloc[0]:.{nd}f}'
with open(OUT / 'runtime_table.tex', 'w') as fh:
    fh.write('% Generated by paper/scripts/bench_numbers.py from figures/v222/runtime_panelB_summary.csv. Do not edit.\n')
    fh.write(' \\\\\n'.join(f'{lab} & {wh} & ' + ' & '.join(rcell(r_, t, 'sec_wall', 0) for t in RT_TASKS) + ' & ' + ' & '.join(rcell(r_, t, 'gpu_smi_gb', 1) for t in RT_TASKS) for r_, lab, wh in RT_ROWS) + '\n')
# --- v228 readability test (docs/RESULT_v228.md). Real labels, planted-signal frontier and gates. Sources: figures/v228/*.csv, docs/v228/*.json,
# docs/v227/tasklist_v227.json, docs/v227/patients_v227.json; design constants are read from the fit code.
F8 = R / 'figures/v228'; S8 = json.load(open(R / 'docs/v228/scores_v228.json')); P8 = json.load(open(R / 'docs/v228/planted_v228.json'))
T7 = json.load(open(R / 'docs/v227/tasklist_v227.json')); pat = json.load(open(R / 'docs/v227/patients_v227.json'))['patients']
tt = pd.read_csv(F8 / 'real_tost_pair_B.csv').set_index('size'); us = pd.read_csv(F8 / 'u_star.csv').set_index('layer')
lib = (R / 'scripts/v227_lib.py').read_text(); plc = (R / 'scripts/planted_v227.py').read_text()
def code(pat_, txt=lib): return re.search(pat_, txt).group(1)
def sci1(p):
    e = int(np.floor(np.log10(p))); return f'{p / 10 ** e:.1f} \\times 10^{{{e}}}'
def com(n): return f'{int(n):,}'
M.update(FrPatients=com(len(pat)), FrCancers=len(set(pat.values())), FrLabels=T7['K0']['labels'], FrCells=T7['K0']['cells'], FrCellCancers=T7['K0']['cancer_types'],
         FrMut=sum(t['kind'] == 'mut' for t in T7['tasks']), FrCna=sum(t['kind'] != 'mut' for t in T7['tasks']), FrPilotLabels=len(T7['pilot_labels']))
for k, n in dict(A=250, B=1000, C=4000).items():
    r = tt.loc[n]; M.update({f'FrSize{k}': com(n), f'FrRatio{k}': g(r.ratio), f'FrLo{k}': g(r.lo90), f'FrHi{k}': g(r.hi90), f'FrP{k}': sci1(r.p)})
    a = S8['real'][str(n)]['pair_A']; M[f'FrLeRatio{k}'] = g(a['ratio'])
for k, n in dict(Mrna='MRNA', Le='LE', IntM='INT_M', Int='INT').items(): M[f'FrScore{k}'] = g(S8['real']['4000']['mean_score'][n])
orc = {}
for k, l in dict(Meth='meth', Mirna='mirna', Rppa='rppa').items():
    r = us.loc[l]; o = S8['planted']['u_star'][l]['oracle']['u_star']; orc[l] = o
    M.update({f'FrU{k}': g(r.u_star, 2), f'FrULo{k}': g(r.lo, 2), f'FrUHi{k}': g(r.hi, 2), f'FrOracle{k}': g(o, 2)})
M.update(FrUMin=g(us.u_star.min(), 2), FrUMax=g(us.u_star.max(), 2), FrOracleMin=g(min(orc.values()), 2), FrOracleMax=g(max(orc.values()), 2),
         FrTimesMin=g(min(us.u_star[l] / orc[l] for l in orc), 1), FrTimesMax=g(max(us.u_star[l] / orc[l] for l in orc), 1))
labs = P8['labels']; u_on = sorted({x['u'] for x in labs if x['u'] > 0})
M.update(FrPlanted=len(labs), FrPlantedOn=sum(x['u'] > 0 for x in labs), FrPlantedOff=sum(x['u'] == 0 for x in labs),
         FrUList=', '.join(f'{u:g}' for u in u_on[:-1]) + f' and {u_on[-1]:g}', FrPlantCancers=S8['planted']['G2']['layers']['meth']['ci']['df'] + 1)
G = S8['planted']; G1 = G['G1']; G2 = G['G2']; K3 = G['K3_corrected_gain_u1']
M.update(FrGoneOracleHi=g(G1['oracle']['ci']['hi'], 4), FrGonePairHi=g(G1['pair_B']['ci']['hi'], 4), FrMargin=g(-np.log(MARGIN), 4),
         FrGtwoMin=g(min(x['ci']['mu'] for x in G2['layers'].values()), 2), FrGtwoMax=g(max(x['ci']['mu'] for x in G2['layers'].values()), 2), FrGtwoShare=g(G2['share_above'], 2),
         FrKthreeMin=g(min(x['mu'] for x in K3.values()), 2), FrKthreeMax=g(max(x['mu'] for x in K3.values()), 2),
         FrShufMax=g(max(abs(x['D']) for x in S8['k4']['pooled'].values()), 3), FrShufBand=g(next(iter(S8['k4']['pooled'].values()))['band'], 2),
         FrKsixMean=g(S8['K6']['mean_r2'], 3).replace('-', '$-$'), FrKsixMax=g(S8['K6']['max_r2'], 3))
assert S8['gates_ok'] and S8['pair_B_tie_word_4000'] == 'TIE'
M.update(FrGenes=com(code(r'K = (\d+)', plc)), FrPrefilter=com(code(r'PREFILTER = 2026, 20, (\d+)')), FrPCs=code(r'PM = L\.top_pcs\(Xm, (\d+)\)', (R / 'scripts/planted_v228.py').read_text()),
         FrSparse=code(r'rng\.choice\(Rsc\.shape\[1\], (\d+)', lib), FrNoise=code(r'rng\.normal\(0, ([0-9.]+), n\)'),
         FrPosShare=format(100 * (1 - float(code(r'np\.quantile\(s, ([0-9.]+)\)'))), '.0f'), FrRppaFrac=format(100 * float(code("'rppa': ([0-9.]+)")), '.0f'),
         FrMinClass=re.search(r'each class has at least (\d+)', (R / 'docs/PREREG_v228.md').read_text()).group(1),
         FrBoot=f"{G['u_star']['meth']['boot90']['n_boot']:,}", FrAntibodies=re.search(r'\| (\d+) antibodies', (R / 'docs/PREREG_v227.md').read_text()).group(1))
# --- macros added after the final read (2026-12-24)
WORDS = 'zero one two three four five six seven eight nine ten eleven twelve'.split()
def word(n, cap=False): return WORDS[n].capitalize() if cap else WORDS[n]
# dropped outside cohorts: patients with all three omics in TCGA, from the frozen count file
CT = json.load(open(R / 'docs/transfer_v222/counts_tcga_v222.json'))
dc = [CT[k]['complete_case'] for k in ['cptac3_gbm', 'cptac3_skcm', 'cptac3_laml']]; M['DropCounts'] = f'{dc[0]}, {dc[1]} and {dc[2]}'
# spread of the per-task mRNA-only over late fusion ratio in TCGA
M.update(TcgaMin=g(mm_.ratio.min()), TcgaMax=g(mm_.ratio.max()), TcgaBelow=int((mm_.ratio < MARGIN).sum()), TcgaAbove=int((mm_.ratio > 1 / MARGIN).sum()))
M['TcgaOutBand'] = M['TcgaBelow'] + M['TcgaAbove']
# TabPFN-Wide rows of the held-out tasks (not counted in the score comparisons)
a3_ = pd.read_csv(R / 'artifacts/stats_v218/a3_row_metrics.csv'); SIMP = ['LE', 'late_stack', 'l2_concat', 'enet_concat', 'svm_rbf', 'xgboost', 'mrna_only_lr']
for tag, rw in [('Bag', 'TW_bag'), ('Full', 'TW_full')]:
    v_ = [gg[gg.row == rw].f1_macro.iloc[0] / gg[gg.row.isin(SIMP)].f1_macro.max() for t, gg in a3_[a3_.task.str.startswith('f_')].groupby('task')]
    M[f'TwHeld{tag}'] = g(np.median(v_), 2); assert len(v_) == int(M['TaskHeld'])
# expression-only score on planted labels at u = 0 against real labels
pu_ = pd.read_csv(F8 / 'planted_per_unit.csv'); q_ = pu_[(pu_['mode'] == 'planted') & (pu_.u == 0) & (pu_['size'] == 4000)]
M.update(FrPlantedScoreM=g(q_.INT_M.mean(), 2), FrRealScoreM=g(S8['real']['4000']['mean_score']['INT_M'], 2))
# counts that the text had typed
rows11 = ['LE', 'late_stack', 'l2_concat', 'enet_concat', 'svm_rbf', 'xgboost', 'mrna_only_lr', 'mmdynamics', 'cmgl', 'tabpfnwide', 'mogonet']
NSIMPLE = len(SIMP); NDEEP = len(rows11) - NSIMPLE
BUDGET, PERMS = 20, 10000   # plan constants: tuning budget per classifier and within-fold permutations (docs/PREREG_stats_v218.md)
M.update(ClfWord=word(len(rows11), True), SimpleWord=word(NSIMPLE, True), DeepWord=word(NDEEP), Budget=BUDGET, Perms=f'{PERMS:,}', FoldsShort=10, GradeWord=word(int(M['GradeN'])))
_mr = a3_[a3_.row == 'mrna_only_lr'].task.nunique()
M.update(TaskTcga=int((a3_.task.unique() != 'rosmap').sum()), MrnaRowN=_mr, MrnaMissN=a3_.task.nunique() - _mr, MrnaExtraN=len(extra), OtherSimpleWord=word(NSIMPLE - 1),
         BrcaMrnaOld=g(mt.loc['brca', 'mrna']), TbrcaMrnaOld=g(mt.loc['brca_tcga', 'mrna']))
mdz = pd.read_csv(R / 'paper/numbers/method_designs.csv')
M.update(DesignsWord=word(len(mdz), True), SafetyWord=word(int((mdz.rule_that_stopped_it == 'safety rule').sum()), True), BorrowWord=word(int((mdz['round'] == 'v211').sum()), True),
         OldSetsWord=word(int(re.search(r'(\d+) old sets', mdz.set_index('design').detail['ARB-LST']).group(1))), DffSetsWord=word(mdz.set_index('design').detail['DFF'].split(' more than')[0].count(' and ') + 1))
rn = rtA.groupby('task').n.first().sort_values(); M.update(RtTasksWord=word(len(rn)), RtFoldsWord=word(int(rtA.fold.nunique())), RtSizes=f'{rn.iloc[0]}, {rn.iloc[1]} and {rn.iloc[2]}')
M['RtGpuMax'] = g(rtB.gpu_smi_gb.max(), 1)
M.update(NullShown=f"{len(pd.read_csv(R / 'figures/v217/panel_c_null_20000.csv')):,}", NullAll='100,000')
b4 = pd.read_csv(R / 'figures/bio_v216/fig_b4_panel_ab.csv'); b4 = b4[b4.status == 'tested']; M.update(BfourPass=int(b4.pass_task.sum()), BfourN=len(b4))
M['VOrigP'] = g(float(re.search(r'S3 the original v214 map on v214 plus new tasks p = ([0-9.]+)', (R / 'docs/RESULT_v217_mechanism_panel.md').read_text()).group(1).rstrip('.')), 3)
# two pilots that their own rules stopped (rule values only; no finding is taken from them). Bars are the frozen ones.
PA = json.load(open(R / 'docs/v225/pilot_scores_v225.json')); PB = json.load(open(R / 'docs/v227/pilot_scores_v227.json'))
gb = PB['P2']['gates']['G1']['p2p@4000']['pair_B']
M.update(PilOnePower=g(PA['P1']['A']['power_low_side_at_ratio_1'], 3), PilOnePowerBar='0.70', PilOneShare=g(PA['P2']['G2_share_detected_at_u05_dense'], 3), PilOneShareBar='0.80',
         PilOneShuf=g(PA['NC2']['row_means']['late_stack'], 3), PilOneShufLo='0.45', PilOneShufHi='0.55',
         PilTwoPower=g(PB['P1']['A']['power_tie_at_4000'], 3), PilTwoPowerBar='0.80', PilTwoUnits=int(round(gb['share'] * gb['n'])), PilTwoN=gb['n'], PilTwoUnitsBar='0.20')
glog = (R / 'docs/GIT_LOG.txt').read_text().splitlines()
for tag, ver in [('One', 'v225'), ('Two', 'v227')]:
    h_ = (R / f'docs/FREEZE_{ver}_pilot.hash').read_text().split()[0]; M[f'Pil{tag}Hash'] = h_[:32] + '\\allowbreak{}' + h_[32:]
    M[f'Pil{tag}Commit'] = next(l.split()[0] for l in glog if f'{ver} pilot result' in l)
# one rule for p values (two significant digits) and one for regret (four decimals)
def p2(p): return np.format_float_positional(p, precision=2, unique=False, fractional=False, trim='k') if p >= 1e-4 else sci1(p)
A2H = A2G
M.update(OutP=p2(J['primary']['p_tost']), QuantP=p2(J['S4_quantile']['p_tost']), PoolP=p2(J['S3_pooled_v220']['p_tost']), IntP=p2(J['S7']['vs_INT']['p_tost']),
         SameP=p2(J['S8']['tost_tcga']['p_tost']), WellP=p2(dd2['outside_tie_f1_0.65_p']), NoGradeP=p2(J['S9_no_grade']['p_tost']), PrecP=p2(J['S6_precision']['p_tost']),
         DrvWil=p2(J['S2_driver']['wilcoxon_p']), DrvCr=p2(J['S2_driver']['cr2_p']), MetP=p2(MS['p_one_sided']), VSeventeenP=p2(ob.p), VOutP=p2(V20['primary']['p']),
         FriedmanP=p2(V20['S1']['friedman_p']), SlopeP=p2(CV['c2']['p']), LooMax=p2(max(J['S5_loco'].values())), MarginP=p2(J['S1_margin93']['p_tost']),
         HoldP=p2(A2H.loc['heldout'].null_p), LowPMax=p2(tb.p_low.max()))
for i, nme in enumerate(['A', 'B', 'C', 'D', 'E']):
    r_ = tb.iloc[i]; M[f'SizeP{nme}'] = p2(r_.p); M[f'IntP{nme}'] = p2(CV['c3_int'][str(r_['size'])]['p'])
for k, gname in dict(Hold='heldout', Des='design', Pan='panel').items(): M[f'Xr{k}P'] = p2(A2G.loc[gname].sign_p_two_sided)
for k, r_ in dict(Enet='enet_concat', Mrna='mrna_only_lr', Le='LE', Stack='late_stack', Ltwo='l2_concat', Xgb='xgboost', Svm='svm_rbf', Cmgl='cmgl', Mmd='mmdynamics', Tab='tabpfnwide', Mog='mogonet').items(): M[f'Reg{k}'] = g(rg.loc[r_, 'mean_regret'], 4)
M.update(DrvLe=g(J['S2_driver']['mean_regret_LE'], 4), DrvEnet=g(J['S2_driver']['mean_regret_ENET'], 4), DrvGap=g(J['S2_driver']['mean_regret_LE'] - J['S2_driver']['mean_regret_ENET'], 4),
         VEpiMrna=g((ep.top - ep.MRNA).mean(), 4), VDrvLe=g((dr.top - dr.LE).mean(), 4))
# post hoc: primary test with the plain (non-cluster) standard error over tasks; other counts used in Methods
_y = np.array(list(J['y'].values())); _n = len(_y); _se = _y.std(ddof=1) / np.sqrt(_n); _d = -np.log(MARGIN)
_plo = stats.t.sf((_y.mean() + _d) / _se, _n - 1); _phi = stats.t.cdf((_y.mean() - _d) / _se, _n - 1)
M.update(PlainSE=g(_se, 4), ClusterSE=g(J['primary']['se'], 4), PlainP=p2(max(_plo, _phi)), PlainDf=_n - 1,
         MaskBenchN=M['TaskTcga'] - 1, FrGonePairShare=g(G1['pair_B']['share'], 3))
# post hoc AUROC reading of the outside test (scripts/posthoc_auroc_v222.py)
_A = json.load(open(R / 'docs/transfer_v222/posthoc_auroc_v222.json')); _ap = _A['primary_auroc']
M.update(AucRatio=g(_ap['ratio']), AucLo=g(_ap['ci90_ratio'][0]), AucHi=g(_ap['ci90_ratio'][1]), AucP=g(_ap['p_tost'], 3), AucUp=_A['n_up'], AucDown=_A['n_down'],
         AucMrna=g(_A['mean_auroc_mrna']), AucLe=g(_A['mean_auroc_le']))
assert M['MaskBenchN'] + M['VNew'] == M['MaskN'] and max(_plo, _phi) < 0.05
print('plain SE one-sided p: low', _plo, 'high', _phi)
# post hoc: the primary test read at a 3 percent margin (cohort-cluster TOST as in scripts/score_transfer_v222.py, and the plain standard error)
_coh = np.array([J['S10'][t]['cohort'] for t in J['y']])
def _cluster_p(delta):
    mu = _y.mean(); V = 0.0
    for c in np.unique(_coh):
        i = _coh == c; V += (_y[i] - mu).sum() ** 2 / (1 - i.sum() / _n)
    se, df = np.sqrt(V) / _n, len(np.unique(_coh)) - 1
    return max(stats.t.sf((mu + delta) / se, df), stats.t.cdf((mu - delta) / se, df))
assert abs(_cluster_p(_d) - J['primary']['p_tost']) < 1e-9
_d3 = -np.log(0.97)
_p3 = _cluster_p(_d3)
_p3plain = max(stats.t.sf((_y.mean() + _d3) / _se, _n - 1), stats.t.cdf((_y.mean() - _d3) / _se, _n - 1))
M.update(MargThreePct=3, MargThreeP=p2(_p3), MargThreePlainP=p2(_p3plain))
# post hoc: mRNA-only against elastic net on all three omics, same outside tasks and cohort-cluster test
_en = tost([np.log(max(J['S10'][t]['f1']['mrna_only_lr'], 0.01) / max(J['S10'][t]['f1']['enet_concat'], 0.01)) for t in J['y']], _coh)
M.update(OutEnRatio=g(_en['ratio']), OutEnLo=g(_en['lo']), OutEnHi=g(_en['hi']), OutEnP=p2(_en['p']))
assert _en['p'] < 0.05 and _en['hi'] < 1
# first round of biology checks (scripts/bioval_*_v213.py), bars as listed in Methods
_bv = R / 'artifacts/bench_v213/bioval'; _bl, _bm, _bp = [json.load(open(_bv / f'{n}_check.json')) for n in ('lgg_idh', 'ucec_cptac_msi', 'prad_msk_erg')]
M.update(FirstLggWt=g(100 * _bl['A1_pancan_subtype']['CIMP-low_share_IDHwt'], 0), FirstLggMut=g(100 * _bl['A1_pancan_subtype']['G-CIMP-like_share_IDHmut'], 0), FirstLggCodel=g(100 * _bl['A2_codel']['share_in_Gcimp_like'], 0),
         FirstMsiShare=g(100 * _bm['share_beta_gt_0.3']['MSI'], 0), FirstMssShare=g(100 * _bm['share_beta_gt_0.3']['other'], 0),
         FirstErgAuc=g(_bp['ERG_FUSION_ACGH']['AUC'], 2), FirstErgHigh=g(100 * _bp['ERG_high_share_kmeans2'], 1), FoldsKidney=int(A2.set_index('task').loc['kipan', 'n_folds']))
print('3 percent margin p: cluster', _p3, 'plain', _p3plain)
# mutation labels among the outside driver tasks (docs/transfer_v222/tasklist_v222.json)
_TL = json.load(open(R / 'docs/transfer_v222/tasklist_v222.json'))['tasks']
M['OutDrvMut'] = sum(t['class'] == 'driver' and t['kind'] == 'mut' for t in _TL)
assert sum(t['class'] == 'driver' for t in _TL) == int(M['DrvN'])
# settings tried by the two deep models with fewer than the full budget (scripts/run_deep_baselines_v193.py; CMGL warmup_knn_k candidates)
_deep = (R / 'scripts/run_deep_baselines_v193.py').read_text()
_nk = len(re.search(r'KS = \[([0-9, ]+)\]', _deep).group(1).split(','))
_nadj = len(re.search(r'for a, k in itertools.product\(\[([0-9, ]+)\], KS\)', _deep).group(1).split(','))
_ncm = len(re.search(r'k-nearest-neighbour search \(([0-9, ]+)\)', _deep).group(1).split(','))
M.update(BudgetMogoWord=word(_nadj * _nk), BudgetCmglWord=word(_ncm))
json.dump({'inner_cv_pick': M['VInner'], 'outside_p': M['VOutP'], 'rho_mr': M['RhoMR'], 'rho_rp': M['RhoRP'], 'rho_mp': M['RhoMP'], 'well_n': M['WellN'],
           'cohort_counts': pd.Series([S['S10'][t]['cohort'] for t in tasks]).value_counts().to_dict(), 'ten_n': int(M['TenN']), 'tier_n': int(M['TierN']), 'tier_coh': int(M['TierCoh']),
           'wd_tasks': int(M['TaskDes'])}, open(OUT / 'figure_numbers.json', 'w'), indent=1)
with open(OUT / 'numbers.tex', 'w') as fh:
    fh.write('% Generated by paper/scripts/bench_numbers.py. Do not edit.\n')
    for k, v in M.items(): fh.write(f'\\newcommand{{\\N{k}}}{{{v}}}\n')
print('wrote', len(M), 'macros')
