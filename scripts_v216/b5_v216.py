#!/usr/bin/env python3
"""v216 B5: survival and clinical links. Bars and details: docs/PREREG_bio_v216.md (commit 50cfe00, addenda A2 and A2d).
Usage: b5_v216.py <outdir>"""
import sys, os, json
import numpy as np, pandas as pd
from statsmodels.duration.hazard_regression import PHReg
from scipy.stats import chi2
R = str(__import__('pathlib').Path(__file__).resolve().parents[1]); S = f'{R}/data/raw/bench_v192/sets'; FD = f'{R}/artifacts/bench_v193/folds'
A = f'{R}/artifacts/bench_v193/simple'; M = f'{R}/artifacts/bench_v204/mrna_only_lr'
O = sys.argv[1]; os.makedirs(O, exist_ok=True)
def dump(name, res): json.dump(res, open(f'{O}/{name}.json', 'w'), indent=1, default=float); print(json.dumps(res, indent=1, default=float)[:6000], flush=True)

cdr = pd.read_csv(f'{R}/data/raw/bench_v192/xena/Survival_SupplementalTable_S1_20171025_xena_sp', sep='\t')
cdr = cdr[cdr['sample'].str[13:15] == '01'].drop_duplicates('_PATIENT').set_index('_PATIENT')

def stage_group(s):
    if not isinstance(s, str) or not s.startswith('Stage '): return 'missing'
    r = s[6:].rstrip('ABC')
    if r in ('I', 'II'): return 'I-II'
    if r in ('III', 'IV'): return 'III-IV'
    return 'missing'

def cox(df, cols, time, event):
    d = df[cols + [time, event]].dropna()
    m = PHReg(d[time].values.astype(float), d[cols].values.astype(float), status=d[event].values.astype(int), ties='breslow').fit(disp=0)
    return m, d

def full_rank(X):
    keep = []
    for c in X.columns:
        t = keep + [c]
        if np.linalg.matrix_rank(X[t].values) == len(t): keep.append(c)
    return keep

# ---------- B5a
lg = pd.read_csv(f'{R}/artifacts/bench_v213/bioval/lgg_samples_with_labels.csv')
lg = lg[lg.IDH_STATUS == 'Mutant'].copy(); lg['cimp_low'] = (lg.grp == 'CIMP-low').astype(int)
lg = lg.join(cdr[['age_at_initial_pathologic_diagnosis', 'histological_grade', 'PFI', 'PFI.time', 'OS', 'OS.time']], on='pid')
lg['age'] = pd.to_numeric(lg.age_at_initial_pathologic_diagnosis, errors='coerce')
lg['g3'] = lg.histological_grade.map({'G2': 0, 'G3': 1})
res_a = dict(n_idh_mutant=len(lg), n_cimp_low=int(lg.cimp_low.sum()))
rows = []
for ep in ('PFI', 'OS'):
    m, d = cox(lg, ['cimp_low', 'age', 'g3'], f'{ep}.time', ep)
    b, se, p = m.params[0], m.bse[0], m.pvalues[0]
    r = dict(endpoint=ep, n=len(d), n_cimp_low=int(d.cimp_low.sum()), events=int(d[ep].sum()), events_cimp_low=int(d.loc[d.cimp_low == 1, ep].sum()),
             HR=float(np.exp(b)), lo=float(np.exp(b - 1.96 * se)), hi=float(np.exp(b + 1.96 * se)), p=float(p))
    res_a[ep] = r; rows.append(r)
res_a['testable'] = bool(res_a['PFI']['n_cimp_low'] >= 8 and res_a['PFI']['n'] >= 40)
res_a['PASS'] = bool(res_a['testable'] and res_a['PFI']['HR'] >= 1.5 and res_a['PFI']['p'] < 0.05)
pd.DataFrame(rows).to_csv(f'{O}/b5a_cox.csv', index=False)
lg[['pid', 'cimp_low', 'age', 'g3', 'PFI', 'PFI.time', 'OS', 'OS.time']].to_csv(f'{O}/b5a_samples.csv', index=False)
dump('b5a', res_a)

# ---------- B5b
def calls(name):
    z = np.load(f'{S}/{name}.npz', allow_pickle=True); ids = z['ids'].astype(str); y = z['y'].astype(str); cls = sorted(set(y.tolist()))
    folds = json.load(open(f'{FD}/{name}.json')); out = []
    for k in range(len(folds)):
        f = f'{A}/{name}/pred_fold{k}.csv'
        if not os.path.exists(f): continue
        g = pd.read_csv(f); le = g[g.method == 'late_equal']; pc = [c for c in g.columns if c.startswith('p_')]
        d = pd.DataFrame({'idx': le.idx.values, 'LE': [c[2:] for c in np.array(pc)[le[pc].values.argmax(1)]]})
        pm = f'{M}/{name}/prob_fold{k}.npy'
        if not os.path.exists(pm): continue
        P = np.load(pm); te = np.array(folds[k][1])
        if P.shape[0] != len(te) or P.shape[1] != len(cls): continue
        mp = dict(zip(te, np.array(cls)[P.argmax(1)])); d['MRNA'] = [mp.get(i) for i in d.idx]; out.append(d)
    d = pd.concat(out).dropna()
    def mode(v):
        vc = pd.Series(v).value_counts(); top = vc[vc == vc.max()].index; return sorted(top, key=cls.index)[0]
    g = d.groupby('idx').agg(LE=('LE', mode), MRNA=('MRNA', mode), n_rep=('LE', 'size')).reset_index()
    g['patient'] = ids[g.idx.values]; g['truth'] = y[g.idx.values]; return g

DESIGN = ['brca_tcga', 'coadread', 'hnsc', 'kipan', 'lgg', 'prad', 'stad', 'ucec']
rows = []; per = {}
for name in DESIGN:
    g = calls(name).join(cdr[['age_at_initial_pathologic_diagnosis', 'ajcc_pathologic_tumor_stage', 'clinical_stage', 'histological_grade', 'PFI', 'PFI.time', 'OS', 'OS.time']], on='patient')
    g['age'] = pd.to_numeric(g.age_at_initial_pathologic_diagnosis, errors='coerce')
    st = g.ajcc_pathologic_tumor_stage.where(g.ajcc_pathologic_tumor_stage.map(stage_group) != 'missing', g.clinical_stage)
    g['stage'] = st.map(stage_group)
    if name == 'lgg': g['stage'] = g.histological_grade.map({'G2': 'G2', 'G3': 'G3'}).fillna('missing')
    g.to_csv(f'{O}/b5b_calls_{name}.csv', index=False)
    for ep in ('PFI', 'OS'):
        d = g.dropna(subset=['age', f'{ep}.time', ep]).copy(); d = d[d[f'{ep}.time'] >= 0]
        dis = d.LE != d.MRNA; ev_dis = int(d.loc[dis, ep].sum())
        r = dict(task=name, endpoint=ep, n=len(d), events=int(d[ep].sum()), n_disagree=int(dis.sum()), events_disagree=ev_dis,
                 powered=bool(ev_dis >= 10 and dis.sum() >= 20))
        if r['powered']:
            X = pd.DataFrame({'age': d.age.values}, index=d.index)
            X = X.join(pd.get_dummies(d.stage, prefix='st', dtype=float).iloc[:, 1:])
            for col, pre in (('MRNA', 'mr'), ('LE', 'le')):
                lv = d[col].copy(); ev = d.groupby(col)[ep].sum()
                ref = lv.value_counts().index[0]
                lv = lv.where(lv.map(ev) > 0, ref)  # call levels with no event are merged into the most common level (A2d)
                X = X.join(pd.get_dummies(lv, prefix=pre, dtype=float).drop(columns=f'{pre}_{ref}'))
            X = X.loc[:, X.std() > 0]
            c0 = full_rank(X[[c for c in X.columns if not c.startswith('le_')]])
            c1 = full_rank(X[c0 + [c for c in X.columns if c.startswith('le_')]])
            T, E = d[f'{ep}.time'].values.astype(float), d[ep].values.astype(int)
            m0 = PHReg(T, X[c0].values, status=E, ties='breslow').fit(disp=0); m1 = PHReg(T, X[c1].values, status=E, ties='breslow').fit(disp=0)
            df_ = len(c1) - len(c0); lr = float(2 * (m1.llf - m0.llf))
            r.update(df=df_, LR=lr, p=float(chi2.sf(lr, df_)) if df_ > 0 else float('nan'), cov0=c0, added=[c for c in c1 if c not in c0])
        rows.append(r)
tb = pd.DataFrame(rows)
for ep in ('PFI', 'OS'):
    k = (tb.endpoint == ep) & tb.powered & tb.p.notna() if 'p' in tb else (tb.endpoint == ep) & False
    ps = tb.loc[k, 'p'].values; o = np.argsort(ps); m = len(ps); h = np.empty(m)
    if m:
        h[o] = np.minimum(np.maximum.accumulate((m - np.arange(m)) * ps[o]), 1); tb.loc[k, 'p_holm'] = h
tb.to_csv(f'{O}/b5b_lrt.csv', index=False)
pf = tb[tb.endpoint == 'PFI']
n_sig = int((pf.get('p_holm', pd.Series(dtype=float)) < 0.01).sum())
res_b = dict(n_tasks=len(DESIGN), n_powered_PFI=int(pf.powered.sum()), n_holm_below_001=n_sig, PASS=bool(n_sig >= 2),
             rows=tb.drop(columns=[c for c in ('cov0', 'added') if c in tb]).to_dict('records'))
dump('b5b', res_b)
open(f'{O}/COMPLETE', 'w').close()
