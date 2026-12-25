#!/usr/bin/env python3
"""v216 B3: purity and immune state. Bars in docs/PREREG_bio_v216.md (commit 50cfe00). Usage: b3_v216.py <part: a|b|c> <outdir>"""
import sys, json, glob, os, re
import numpy as np, pandas as pd
from sklearn.metrics import f1_score, roc_auc_score
R = str(__import__('pathlib').Path(__file__).resolve().parents[1]); S = f'{R}/data/raw/bench_v192/sets'; PC = f'{R}/data/raw/bio_v216_stage/pancan'
A = f'{R}/artifacts/bench_v193/simple'; M = f'{R}/artifacts/bench_v204/mrna_only_lr'; FD = f'{R}/artifacts/bench_v193/folds'
part, O = sys.argv[1], sys.argv[2]; os.makedirs(O, exist_ok=True)
CANCER = {'brca': 'BRCA', 'coadread': 'COADREAD', 'blca': 'BLCA', 'hnsc': 'HNSC', 'lgg': 'LGG', 'lihc': 'LIHC', 'paad': 'PAAD', 'prad': 'PRAD', 'cesc': 'CESC', 'sarc': 'SARC', 'thca': 'THCA', 'kipan': 'KIPAN', 'kirp': 'KIRP', 'pcpg': 'PCPG', 'stad': 'STAD', 'ucec': 'UCEC'}
def cancer_of(name):
    t = name.split('_'); k = t[1] if t[0] in ('d', 'f', 'm') else t[0]; return CANCER[k]
ab = pd.read_csv(f'{PC}/absolute.txt', sep='\t'); ab = ab[ab['array'].str.endswith('-01')].copy(); ab['pt'] = ab['array'].str[:12]
purity = ab.groupby('pt')['purity'].mean()
lk = pd.read_csv(f'{PC}/leuk.tsv', sep='\t', header=None, names=['cancer', 'barcode', 'frac']); lk = lk[lk.barcode.str[13:15] == '01'].copy(); lk['pt'] = lk.barcode.str[:12]
leuk = lk.groupby('pt')['frac'].mean()
SETS = sorted(os.path.basename(f)[:-4] for f in glob.glob(S + '/*.npz') if os.path.basename(f)[:-4] != 'rosmap')
def dump(name, res): json.dump(res, open(f'{O}/{name}.json', 'w'), indent=1, default=float); print(json.dumps(res, indent=1, default=float)[:6000])

def load_preds(name):
    """returns DataFrame rows: set, fold, patient, truth, pred_LE, pred_MRNA (None where missing)"""
    z = np.load(f'{S}/{name}.npz', allow_pickle=True); ids = z['ids'].astype(str); y = z['y'].astype(str); cls = sorted(set(y.tolist()))
    folds = json.load(open(f'{FD}/{name}.json')); out = []
    for k in range(len(folds)):
        f = f'{A}/{name}/pred_fold{k}.csv'
        if not os.path.exists(f): continue
        g = pd.read_csv(f); le = g[g.method == 'late_equal']
        pc = [c for c in g.columns if c.startswith('p_')]
        pr_le = np.array(pc)[le[pc].values.argmax(1)]; pr_le = np.array([c[2:] for c in pr_le])
        d = pd.DataFrame({'set': name, 'fold': k, 'idx': le.idx.values, 'truth': le.truth.astype(str).values, 'pred_LE': pr_le})
        pm = f'{M}/{name}/prob_fold{k}.npy'
        if os.path.exists(pm):
            P = np.load(pm); te = np.array(folds[k][1])
            if P.shape[0] == len(te) and P.shape[1] == len(cls):
                mp = dict(zip(te, np.array(cls)[P.argmax(1)])); d['pred_MRNA'] = [mp.get(i) for i in d.idx]
        d['patient'] = ids[d.idx.values]; out.append(d)
    return pd.concat(out) if out else None

if part == 'a':
    import statsmodels.api as sm
    D = [load_preds(n) for n in SETS]; D = pd.concat([d for d in D if d is not None]); D['cancer'] = D['set'].map(cancer_of)
    # alignment check for mRNA rows: macro-F1 vs folds.csv
    chk = []
    for n in SETS:
        f = f'{M}/{n}/folds.csv'
        if not os.path.exists(f): continue
        fc = pd.read_csv(f); s = D[(D['set'] == n) & D.pred_MRNA.notna()]
        for k, g in s.groupby('fold'):
            row = fc[fc.fold == k]
            if len(row) and 'f1_macro' in row: chk.append(abs(f1_score(g.truth, g.pred_MRNA, average='macro') - float(row.f1_macro.iloc[0])))
    res = {'mrna_alignment_max_abs_f1_diff': float(np.max(chk)) if chk else None, 'n_chk': len(chk)}
    D['pur'] = D.patient.map(purity); res['frac_rows_missing_purity'] = float(D.pur.isna().mean())
    D = D[D.pur.notna()].copy(); D['x'] = -D.pur / 0.2; D['grp'] = D.cancer + D.patient
    D['cell'] = D['set'] + '|' + D.truth
    def fit(df, col):
        y = (df['truth'] != df[col]).astype(int).values
        X = pd.get_dummies(df['cell'], drop_first=True, dtype=float); X.insert(0, 'x', df.x.values); X = sm.add_constant(X, has_constant='add')
        keep = [c for c in X.columns if c in ('const', 'x') or X[c].std() > 0]
        # drop cells with no variation in error (separation): none of the rows with error 0 or all error 1
        r = sm.Logit(y, X[keep]).fit(disp=0, maxiter=200, method='lbfgs') if False else sm.GLM(y, X[keep], family=sm.families.Binomial()).fit(cov_type='cluster', cov_kwds={'groups': pd.factorize(df.grp)[0]})
        b, se, p = r.params['x'], r.bse['x'], r.pvalues['x']; return dict(OR=float(np.exp(b)), lo=float(np.exp(b - 1.96 * se)), hi=float(np.exp(b + 1.96 * se)), p=float(p), n=len(df), n_patients=int(df.grp.nunique()), err_rate=float(y.mean()))
    rows = []
    for col in ['pred_LE', 'pred_MRNA']:
        df = D[D[col].notna()]
        pooled = fit(df, col); per = {}
        for c, g in df.groupby('cancer'):
            if g.grp.nunique() >= 100:
                try: per[c] = fit(g, col)
                except Exception as e: per[c] = {'error': str(e)[:80]}
        sign = [v['OR'] > 1 for v in per.values() if 'OR' in v]
        res[col] = dict(pooled=pooled, per_cancer=per, n_cancers=len(sign), n_cancers_OR_gt1=int(sum(sign)))
        for c, v in per.items(): rows.append(dict(method=col, cancer=c, **v))
        rows.append(dict(method=col, cancer='POOLED', **pooled))
    pd.DataFrame(rows).to_csv(f'{O}/b3a_or_table.csv', index=False)
    # purity bins for the figure
    D['bin'] = pd.cut(D.pur, [0, .4, .6, .8, 1.0]); fb = D.groupby('bin', observed=True).apply(lambda g: pd.Series(dict(n=len(g), err_LE=(g.truth != g.pred_LE).mean(), err_MRNA=(g.truth != g.pred_MRNA).mean() if g.pred_MRNA.notna().any() else np.nan)))
    fb.to_csv(f'{O}/b3a_error_by_purity_bin.csv')
    L = res['pred_LE']; res['PASS'] = bool(L['pooled']['OR'] >= 1.3 and L['pooled']['p'] < 0.001 and L['n_cancers_OR_gt1'] >= (2 / 3) * L['n_cancers'])
    dump('b3a', res)

if part == 'b':
    from sklearn.linear_model import LogisticRegression, LinearRegression
    TASKS = [('ucec', 'MSI'), ('stad', 'EBV'), ('coadread', 'MSI')]; res = {}; rows = []
    for name, pos in TASKS:
        z = np.load(f'{S}/{name}.npz', allow_pickle=True); ids = z['ids'].astype(str); y = (z['y'].astype(str) == pos).astype(int); X0 = z['meth_X'].astype(float)
        pur = pd.Series(ids).map(purity).values; folds = json.load(open(f'{FD}/{name}.json'))[:10]
        a_un, a_ad, miss = [], [], []
        for k, (tr, te) in enumerate(folds):
            tr, te = np.array(tr), np.array(te)
            med = np.nanmedian(X0[tr], 0); med = np.where(np.isnan(med), 0, med); X = np.where(np.isnan(X0), med, X0)
            keep = np.argsort(-X[tr].var(0))[:2000]; Xk = X[:, keep]
            pm = np.nanmedian(pur[tr]); p = np.where(np.isnan(pur), pm, pur); miss.append(float(np.isnan(pur[te]).mean()))
            def run(Z):
                mu, sd = Z[tr].mean(0), Z[tr].std(0) + 1e-6; Zs = (Z - mu) / sd
                m = LogisticRegression(C=0.1, max_iter=500).fit(Zs[tr], y[tr]); return roc_auc_score(y[te], m.decision_function(Zs[te]))
            a_un.append(run(Xk))
            okp = ~np.isnan(pur[tr]); lr = LinearRegression().fit(pur[tr][okp].reshape(-1, 1), Xk[tr][okp])
            Xr = Xk - lr.predict(p.reshape(-1, 1)); a_ad.append(run(Xr))
        res[f'{name}_{pos}'] = dict(n=len(y), n_pos=int(y.sum()), AUC_unadjusted=float(np.mean(a_un)), AUC_adjusted=float(np.mean(a_ad)), frac_test_missing_purity=float(np.mean(miss)), PASS=bool(np.mean(a_ad) >= np.mean(a_un) - 0.03))
        rows += [dict(task=f'{name}_{pos}', fold=k, AUC_unadjusted=u, AUC_adjusted=a) for k, (u, a) in enumerate(zip(a_un, a_ad))]
    res['PASS_all'] = bool(all(v['PASS'] for v in res.values() if isinstance(v, dict)))
    pd.DataFrame(rows).to_csv(f'{O}/b3b_folds.csv', index=False); dump('b3b', res)

if part == 'c':
    from scipy.stats import spearmanr
    rows = []; sd = []
    for n in SETS:
        z = np.load(f'{S}/{n}.npz', allow_pickle=True); ids = z['ids'].astype(str); y = z['y'].astype(str); lf = pd.Series(ids).map(leuk).values
        d = pd.DataFrame({'y': y, 'lf': lf}).dropna(); cm = d.groupby('y').lf.agg(['mean', 'count'])
        for c, r in cm.iterrows(): rows.append(dict(set=n, cls=c, mean_leuk=r['mean'], n=int(r['count'])))
        fl, fm = f'{A}/{n}/folds.csv', f'{M}/{n}/folds.csv'
        if os.path.exists(fl) and os.path.exists(fm) and len(cm) > 1:
            l = pd.read_csv(fl); l = l[l.method == 'late_equal'].f1_macro.mean(); m = pd.read_csv(fm); m = m[m.columns[m.columns.str.contains('f1_macro')][0]].mean()
            sd.append(dict(set=n, sd_class_leuk=float(cm['mean'].std()), LE_f1=float(l), MRNA_f1=float(m), ratio_LE_over_MRNA=float(l / m)))
    pd.DataFrame(rows).to_csv(f'{O}/b3c_class_leukocyte.csv', index=False); s = pd.DataFrame(sd); s.to_csv(f'{O}/b3c_sd_vs_gain.csv', index=False)
    rho, p = spearmanr(s.sd_class_leuk, s.ratio_LE_over_MRNA); dump('b3c', dict(n_tasks=len(s), spearman_sd_leuk_vs_ratio=float(rho), p=float(p), note='descriptive, no bar'))
