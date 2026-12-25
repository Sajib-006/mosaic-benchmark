#!/usr/bin/env python3
"""v216 B6: silencing index vs gain of late fusion over mRNA-only. Bars and details: docs/PREREG_bio_v216.md (commit 50cfe00, addenda A2 and A2e).
Usage: b6_v216.py index|test <outdir>   (gene tables are read from artifacts/bio_v216/b2/_gene, built with the B2 rule)"""
import sys, os, json, glob
import numpy as np, pandas as pd
from scipy.stats import spearmanr, rankdata
R = str(__import__('pathlib').Path(__file__).resolve().parents[1]); S = f'{R}/data/raw/bench_v192/sets'; FD = f'{R}/artifacts/bench_v193/folds'
A = f'{R}/artifacts/bench_v193/simple'; M = f'{R}/artifacts/bench_v204/mrna_only_lr'; GD = f'{R}/artifacts/bio_v216/b2/_gene'
part, O = sys.argv[1], sys.argv[2]; os.makedirs(O, exist_ok=True)
SIMPLE = ['enet_concat', 'l2_concat', 'svm_rbf', 'xgboost', 'late_equal', 'late_stack']
CIRC = {'m_hnsc_meth', 'm_lihc_meth', 'm_pcpg_meth', 'm_thca_meth', 'm_thca_mrna', 'brca_tcga', 'hnsc'}
def dump(name, res): json.dump(res, open(f'{O}/{name}.json', 'w'), indent=1, default=float); print(json.dumps(res, indent=1, default=float)[:6000], flush=True)
TASKS = sorted(os.path.basename(f)[:-4] for f in glob.glob(S + '/*.npz')
               if os.path.basename(f)[:-4] not in ('brca', 'rosmap') and os.path.exists(f'{A}/{os.path.basename(f)[:-4]}/folds.csv') and os.path.exists(f'{M}/{os.path.basename(f)[:-4]}/folds.csv'))

_B2 = []
def gene_matrix(name):
    if not _B2:
        import importlib.util
        argv = sys.argv; sys.argv = ['b2', 'none', f'{R}/artifacts/bio_v216/b2']
        spec = importlib.util.spec_from_file_location('b2', f'{R}/scripts_v216/b2_v216.py'); b2 = importlib.util.module_from_spec(spec); spec.loader.exec_module(b2)
        sys.argv = argv; _B2.append(b2)
    return _B2[0].gene_matrix(name)

def spearman_cols(Bm, Em):
    """column-wise Spearman between matching columns of Bm and Em (rows = samples)"""
    rb = np.apply_along_axis(rankdata, 0, Bm); re = np.apply_along_axis(rankdata, 0, Em)
    rb -= rb.mean(0); re -= re.mean(0)
    return (rb * re).sum(0) / (np.sqrt((rb ** 2).sum(0) * (re ** 2).sum(0)) + 1e-12)

if part == 'index':
    rows = []
    for name in TASKS:
        G, ent, sym, npb, y, ids = gene_matrix(name)
        z = np.load(f'{S}/{name}.npz', allow_pickle=True); mc = {c: i for i, c in enumerate(np.asarray(z['mrna_cols']).astype(str))}
        has = np.array([e in mc for e in sym]); Gm = G[:, has]; E = z['mrna_X'][:, [mc[e] for e in sym[has]]].astype(np.float32)  # v216 fix: mrna_cols are gene symbols, not Entrez ids
        med = np.nanmedian(E, 0); med = np.where(np.isnan(med), 0, med); E = np.where(np.isnan(E), med, E)
        folds = json.load(open(f'{FD}/{name}.json'))[:10]; cls = sorted(set(y.tolist()))
        per_fold = []
        for k, (tr, te) in enumerate(folds):
            tr = np.array(tr); yt = y[tr]; vals = []; Gt = Gm[tr]; Et = E[tr]
            for c in cls:
                m = yt == c
                if m.sum() < 8: continue
                gap = Gt[m].mean(0) - Gt[~m].mean(0); cand = np.where(gap >= 0.2)[0]
                if len(cand) == 0: vals.append(0.0); continue
                cand = cand[np.argsort(-gap[cand])][:200]
                rho = spearman_cols(Gt[:, cand], Et[:, cand]); vals.append(float((rho <= -0.3).mean()))
            per_fold.append(float(np.mean(vals)) if vals else np.nan)
        rows.append(dict(task=name, n_genes_with_mrna=int(has.sum()), index=float(np.nanmean(per_fold)), index_folds=';'.join(f'{v:.4f}' for v in per_fold)))
        print(name, rows[-1]['index'], flush=True); pd.DataFrame(rows).to_csv(f'{O}/b6_index.csv', index=False)

if part == 'test':
    ix = pd.read_csv(f'{O}/b6_index.csv').set_index('task'); rows = []
    for name in ix.index:
        s = pd.read_csv(f'{A}/{name}/folds.csv'); m = pd.read_csv(f'{M}/{name}/folds.csv').set_index('fold').f1_macro
        le = s[s.method == 'late_equal'].set_index('fold').f1_macro; kk = sorted(set(le.index) & set(m.index))
        gain = float(np.mean([le[k] / m[k] for k in kk]))
        mo = s[s.method.isin(SIMPLE)].groupby('fold').f1_macro.mean(); k2 = sorted(set(mo.index) & set(m.index))
        rows.append(dict(task=name, index=ix.loc[name, 'index'], gain_LE=gain, gain_multi_mean=float(np.mean([mo[k] / m[k] for k in k2])), n_folds=len(kk), circular=name in CIRC))
    d = pd.DataFrame(rows); d.to_csv(f'{O}/b6_tasks.csv', index=False)
    rng = np.random.default_rng(2026)
    def test(df, col):
        r = spearmanr(df['index'], df[col]).correlation; g = df[col].values.copy(); nul = np.empty(10000)
        for i in range(10000): nul[i] = spearmanr(df['index'], rng.permutation(g)).correlation
        return dict(n=len(df), rho=float(r), p_perm=float((1 + (np.abs(nul) >= abs(r)).sum()) / 10001))
    res = dict(all=test(d, 'gain_LE'), noncircular=test(d[~d.circular], 'gain_LE'),
               all_multi_mean=test(d, 'gain_multi_mean'), noncircular_multi_mean=test(d[~d.circular], 'gain_multi_mean'))
    a, n = res['all'], res['noncircular']
    res['PASS'] = bool(a['rho'] >= 0.5 and a['p_perm'] < 0.01 and n['rho'] >= 0.5 and n['p_perm'] < 0.01)
    dump('b6', res); open(f'{O}/COMPLETE', 'w').close()
