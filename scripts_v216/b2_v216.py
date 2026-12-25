#!/usr/bin/env python3
"""v216 B2: pan-cancer epigenetic carrier signature. Bars and details: docs/PREREG_bio_v216.md (commit 50cfe00, addenda A2 and A2b).
Usage: b2_v216.py gene|sig|pred <outdir>"""
import sys, os, json, glob
import numpy as np, pandas as pd, scipy.sparse as sp
from scipy.stats import mannwhitneyu, fisher_exact
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'scripts'))
R = str(__import__('pathlib').Path(__file__).resolve().parents[1]); S = f'{R}/data/raw/bench_v192/sets'; FD = f'{R}/artifacts/bench_v193/folds'
part, O = sys.argv[1], sys.argv[2]; os.makedirs(f'{O}/_gene', exist_ok=True)
SIG = [('ucec', 'MSI', 'MSI_UCEC', 'named'), ('stad', 'MSI', 'MSI_STAD', 'named'), ('coadread', 'MSI', 'MSI_COADREAD', 'named'), ('stad', 'EBV', 'EBV_STAD', 'named'), ('m_lgg_idh', 'Mutant', 'IDH_LGG', 'named'),
       ('m_hnsc_meth', None, 'CIMP_HNSC', 'circular'), ('m_lihc_meth', None, 'CIMP_LIHC', 'circular'), ('m_pcpg_meth', None, 'CIMP_PCPG', 'circular'), ('m_thca_meth', None, 'CIMP_THCA', 'circular')]
CANC = {'MSI_UCEC': 'UCEC', 'MSI_STAD': 'STAD', 'MSI_COADREAD': 'COADREAD', 'EBV_STAD': 'STAD', 'IDH_LGG': 'LGG', 'CIMP_HNSC': 'HNSC', 'CIMP_LIHC': 'LIHC', 'CIMP_PCPG': 'PCPG', 'CIMP_THCA': 'THCA'}
def dump(name, res): json.dump(res, open(f'{O}/{name}.json', 'w'), indent=1, default=float); print(json.dumps(res, indent=1, default=float)[:5000])
def sets(prefixes): return sorted(os.path.basename(f)[:-4] for f in glob.glob(S + '/*.npz') if os.path.basename(f).startswith(prefixes))

def gene_matrix(name):
    f = f'{O}/_gene/{name}.npz'
    if os.path.exists(f):
        z = np.load(f, allow_pickle=True); return z['G'], z['entrez'], z['symbol'], z['nprobe'], z['y'], z['ids']
    import pad_features_v210 as PF
    z = np.load(f'{S}/{name}.npz', allow_pickle=True); y = z['y'].astype(str); ids = z['ids'].astype(str)
    pcols = np.asarray(z['meth_cols']).astype(str); pos = {c: i for i, c in enumerate(pcols)}
    cm = PF.load_cpg_map(); cm = cm[cm.cg.isin(pos)]; prom = cm[cm.promoter].drop_duplicates(['cg', 'entrez'])
    genes = prom.entrez.unique(); gi = {g: i for i, g in enumerate(genes)}
    need = np.unique(prom.cg.map(pos).to_numpy()); B = z['meth_X']; sub = np.ascontiguousarray(B[:, need]).astype(np.float32); del B
    med = np.nanmedian(sub, 0); med = np.where(np.isnan(med), 0.5, med); sub = np.where(np.isnan(sub), med, sub)
    loc = {int(p): j for j, p in enumerate(need)}; r = prom.cg.map(pos).map(loc).to_numpy(); c = prom.entrez.map(gi).to_numpy()
    A = sp.csr_matrix((np.ones(len(r), np.float32), (r, c)), shape=(len(need), len(genes))); cnt = np.asarray(A.sum(0)).ravel(); A = A @ sp.diags(1 / cnt)
    G = np.asarray(sub @ A).astype(np.float32); sym = prom.drop_duplicates('entrez').set_index('entrez').symbol.reindex(genes).astype(str).values
    np.savez(f, G=G, entrez=genes.astype(str), symbol=sym, nprobe=cnt.astype(int), y=y, ids=ids); return G, genes.astype(str), sym, cnt.astype(int), y, ids

if part == 'gene':
    for n in sorted(set([s[0] for s in SIG] + sets(('f_', 'm_', 'd_')))):
        gene_matrix(n); print('done', n, flush=True)

def bh(p):
    p = np.asarray(p); o = np.argsort(p); q = np.empty(len(p)); r = p[o] * len(p) / (np.arange(len(p)) + 1); q[o] = np.minimum.accumulate(r[::-1])[::-1]; return np.minimum(q, 1)

def signature(name, cls):
    G, ent, sym, npb, y, ids = gene_matrix(name)
    if cls is None:  # hyper-methylated class = highest mean promoter beta
        cls = max(sorted(set(y)), key=lambda c: G[y == c].mean())
    m = y == cls; gap = G[m].mean(0) - G[~m].mean(0)
    cand = np.where(gap >= 0.2)[0]; p = np.ones(len(ent))
    for j in cand: p[j] = mannwhitneyu(G[m, j], G[~m, j]).pvalue
    q = np.ones(len(ent)); q[cand] = np.minimum(bh(p[cand]) * len(cand) / len(ent) if False else bh(p[cand]), 1)
    # BH over genes within the signature: tested genes = all genes; non-candidates have p=1 by construction (gap rule), so BH over the full gene list
    pf = np.ones(len(ent)); pf[cand] = p[cand]; qf = bh(pf)
    hyper = np.where((gap >= 0.2) & (qf < 0.01))[0]
    return dict(cls=cls, n_class=int(m.sum()), n_rest=int((~m).sum()), ent=ent, sym=sym, npb=npb, var=G.var(0), gap=gap, hyper=set(ent[hyper].tolist()), n_hyper=len(hyper))

if part == 'sig':
    rng = np.random.default_rng(2026); sigs = {}
    for name, cls, sid, kind in SIG:
        s = signature(name, cls); s['kind'] = kind; s['set'] = name; sigs[sid] = s; print(sid, s['cls'], s['n_class'], 'hyper genes', s['n_hyper'], flush=True)
    # cells
    for sid, s in sigs.items():
        pb = np.digitize(s['npb'], [2, 3, 4, 6]); vb = np.digitize(s['var'], np.quantile(s['var'], [.2, .4, .6, .8])); s['cell'] = dict(zip(s['ent'], pb * 5 + vb))
    ids = list(sigs); rows = []; npass = 0
    for i in range(len(ids)):
        for j in range(i + 1, len(ids)):
            a, b = sigs[ids[i]], sigs[ids[j]]
            if CANC[ids[i]] == CANC[ids[j]]: continue
            U = sorted(set(a['ent']) & set(b['ent'])); Au = a['hyper'] & set(U); Bu = b['hyper'] & set(U)
            obs = len(Au & Bu); Ul = np.array(U); cu = np.array([b['cell'][g] for g in U]); pool = {c: Ul[cu == c] for c in np.unique(cu)}
            need = {}
            for g in Bu: need[b['cell'][g]] = need.get(b['cell'][g], 0) + 1
            nulls = np.zeros(1000, int)
            for d in range(1000):
                draw = set()
                for c, k in need.items(): draw.update(rng.choice(pool[c], min(k, len(pool[c])), replace=False).tolist())
                nulls[d] = len(Au & draw)
            thr = float(np.percentile(nulls, 95)); ok = bool(obs > thr); npass += ok
            rows.append(dict(a=ids[i], b=ids[j], kinds=a['kind'] + '+' + b['kind'], n_a=len(Au), n_b=len(Bu), overlap=obs, null_mean=float(nulls.mean()), null_p95=thr, null_max=int(nulls.max()), p_emp=float((1 + (nulls >= obs).sum()) / 1001), above_p95=ok))
    pr = pd.DataFrame(rows); pr.to_csv(f'{O}/b2_pairs.csv', index=False)
    # polycomb
    gm = {l.split('\t')[0]: set(l.rstrip('\n').split('\t')[2:]) for f in glob.glob(f'{R}/data/raw/bio_v216_stage/msigdb/*.gmt') for l in open(f)}
    prow = []
    for sid, s in sigs.items():
        for gs, genes in gm.items():
            inset = np.array([x in genes for x in s['sym']]); hy = np.array([e in s['hyper'] for e in s['ent']])
            t = [[int((hy & inset).sum()), int((hy & ~inset).sum())], [int((~hy & inset).sum()), int((~hy & ~inset).sum())]]
            orr, p = fisher_exact(t); prow.append(dict(sig=sid, kind=s['kind'], geneset=gs, n_hyper=int(hy.sum()), n_in_set=t[0][0], odds_ratio=float(orr), p=float(p)))
    pc = pd.DataFrame(prow)
    for gs in gm:
        k = (pc.geneset == gs) & (pc.kind == 'named'); pc.loc[k, 'q'] = bh(pc.loc[k, 'p'].values)
        k = (pc.geneset == gs) & (pc.kind != 'named'); pc.loc[k, 'q'] = bh(pc.loc[k, 'p'].values)
    pc.to_csv(f'{O}/b2_polycomb.csv', index=False)
    prim = pc[(pc.geneset == 'BENPORATH_PRC2_TARGETS') & (pc.kind == 'named')]; n_enr = int(((prim.q < 0.01) & (prim.odds_ratio > 1)).sum())
    # core
    cnt = {}
    for sid, s in sigs.items():
        if s['kind'] == 'named':
            for g in s['hyper']: cnt[g] = cnt.get(g, 0) + 1
    core = sorted(g for g, c in cnt.items() if c >= 2); pd.DataFrame({'entrez': core}).to_csv(f'{O}/b2_core_genes.csv', index=False)
    npairs = len(pr); res = dict(n_signatures=len(sigs), n_hyper={k: v['n_hyper'] for k, v in sigs.items()}, n_pairs=npairs, n_pairs_above_p95=int(npass), frac=float(npass / npairs),
        PASS_overlap=bool(npass >= (2 / 3) * npairs), n_named_enriched=n_enr, PASS_polycomb=bool(n_enr >= 4), n_core=len(core))
    dump('b2_sig', res)

if part == 'pred':
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import roc_auc_score
    core = set(pd.read_csv(f'{O}/b2_core_genes.csv', dtype=str).entrez); rows = []
    for name in sets(('f_', 'm_', 'd_')):
        if name == 'm_lgg_idh': continue
        z = np.load(f'{S}/{name}.npz', allow_pickle=True); y = z['y'].astype(str); ids = z['ids'].astype(str)
        cl, cn = np.unique(y, return_counts=True); use = [c for c, n in zip(cl, cn) if n >= 8]
        if len(cl) == 2: use = [cl[np.argmin(cn)]] if cn.min() >= 8 else []
        if not use: continue
        G, ent, sym, npb, yg, idg = gene_matrix(name); cm = np.array([e in core for e in ent])
        Xm = z['meth_X'].astype(np.float32); Xr = z['mrna_X'].astype(np.float32); folds = json.load(open(f'{FD}/{name}.json'))[:10]
        auc = {c: {'m': [], 'r': []} for c in use}
        for k, (tr, te) in enumerate(folds):
            tr, te = np.array(tr), np.array(te)
            for key, X0 in (('m', Xm), ('r', Xr)):
                med = np.nanmedian(X0[tr], 0); med = np.where(np.isnan(med), 0, med); X = np.where(np.isnan(X0), med, X0)
                keep = np.argsort(-X[tr].var(0))[:2000]; Z = X[:, keep]; mu, sd = Z[tr].mean(0), Z[tr].std(0) + 1e-6; Z = (Z - mu) / sd
                for c in use:
                    yy = (y == c).astype(int)
                    if yy[te].sum() == 0 or yy[te].sum() == len(te): continue
                    mdl = LogisticRegression(C=0.1, max_iter=500).fit(Z[tr], yy[tr]); auc[c][key].append(roc_auc_score(yy[te], mdl.decision_function(Z[te])))
        for c in use:
            m = y == c; cs = float(G[m][:, cm].mean() - G[~m][:, cm].mean()) if cm.sum() else np.nan
            rows.append(dict(task=name, cls=c, n=int(m.sum()), auc_meth=float(np.mean(auc[c]['m'])), auc_mrna=float(np.mean(auc[c]['r'])), core_score=cs, flag=int(np.mean(auc[c]['m']) >= np.mean(auc[c]['r']))))
        print(name, len(use), flush=True); pd.DataFrame(rows).to_csv(f'{O}/b2_pred_classes.csv', index=False)
    d = pd.DataFrame(rows); d.to_csv(f'{O}/b2_pred_classes.csv', index=False)
    a = float(roc_auc_score(d.flag, d.core_score)) if d.flag.nunique() == 2 else float('nan')
    dump('b2_pred', dict(n_classes=len(d), n_flag=int(d.flag.sum()), AUC_core_for_flag=a, PASS=bool(a >= 0.75)))
