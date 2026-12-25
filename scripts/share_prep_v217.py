#!/usr/bin/env python3
"""v212 bio step 1: compact per-cohort cache (old cohorts only, never f_* sets).
Gene-level methylation = mean beta of promoter probes (TSS1500, TSS200, 5'UTR, 1stExon) per gene. Median fill is label-free (all rows)."""
import sys, numpy as np, pandas as pd, scipy.sparse as sp
from pathlib import Path
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'scripts'))
import pad_features_v210 as PF
ROOT = Path(str(__import__('pathlib').Path(__file__).resolve().parents[1])); OUT = ROOT / 'artifacts/share_v217/_cache'; OUT.mkdir(parents=True, exist_ok=True)
GOI = ['MLH1', 'CDKN2A', 'ERG', 'ETV1', 'ETV4', 'CD274', 'PDCD1LG2', 'IDH1', 'MGMT', 'TERT', 'CHI3L1', 'EGFR', 'PIK3CA', 'EPM2AIP1', 'MSH2', 'MSH6']
name = sys.argv[1]; assert not name.startswith('f_')
z = np.load(ROOT / f'data/raw/bench_v192/sets/{name}.npz', allow_pickle=True)
y = z['y'].astype(str); n = len(y); sym2id, id2sym, _ = PF.read_gene_info()
# mRNA
E = z['mrna_X'].astype(np.float32); med = np.nanmedian(E, 0); med = np.where(np.isnan(med), 0, med); E = np.where(np.isnan(E), med, E)
ent = PF.mrna_to_entrez(z['mrna_cols']); cols = np.asarray(z['mrna_cols']).astype(str)
mn = np.array([id2sym.get(g, c) if not g.startswith('sym:') else g[4:] for g, c in zip(ent, cols)])
# miRNA
Mi = z['mirna_X'].astype(np.float32); med = np.nanmedian(Mi, 0); med = np.where(np.isnan(med), 0, med); Mi = np.where(np.isnan(Mi), med, Mi)
# methylation
B = z['meth_X']; pcols = np.asarray(z['meth_cols']).astype(str); pos = {c: i for i, c in enumerate(pcols)}
cmap = PF.load_cpg_map(); cmap = cmap[cmap.cg.isin(pos)]
prom = cmap[cmap.promoter].drop_duplicates(['cg', 'entrez']); genes = prom.entrez.unique(); gi = {g: i for i, g in enumerate(genes)}
need = np.unique(np.r_[prom.cg.map(pos).to_numpy(), cmap[cmap.symbol.isin(GOI)].cg.map(pos).to_numpy()])
sub = np.ascontiguousarray(B[:, need]).astype(np.float32); del B
med = np.nanmedian(sub, 0); med = np.where(np.isnan(med), 0.5, med); sub = np.where(np.isnan(sub), med, sub)
loc = {int(p): j for j, p in enumerate(need)}
r = prom.cg.map(pos).map(loc).to_numpy(); c = prom.entrez.map(gi).to_numpy()
A = sp.csr_matrix((np.ones(len(r), np.float32), (r, c)), shape=(len(need), len(genes))); cnt = np.asarray(A.sum(0)).ravel(); A = A @ sp.diags(1 / cnt)
MG = np.asarray(sub @ A).astype(np.float32); mg_names = np.array([id2sym.get(g, g) for g in genes])
# CIMP: promoter probes mostly unmethylated across all rows of this cohort (label-free island stand-in)
pr_idx = np.array([loc[int(p)] for p in prom.cg.map(pos).unique()]); low = pr_idx[np.median(sub[:, pr_idx], 0) < 0.2]
cimp = sub[:, low].mean(1)
# genes of interest probes
g = cmap[cmap.symbol.isin(GOI)].drop_duplicates(['cg', 'symbol'])
goi_beta = sub[:, g.cg.map(pos).map(loc).to_numpy()]
extra = {}
if name == 'lgg':  # probe level G3 vs G2 (descriptive, all rows)
    lab = np.unique(y); a, b = sub[y == lab[0]], sub[y == lab[1]]
    allp = cmap.drop_duplicates('cg'); allp = allp[allp.cg.isin(pcols)]
    # restrict to probes already loaded (promoter or GOI); body-only probes are skipped to keep memory small
    pass
np.savez_compressed(OUT / f'{name}.npz', y=y, ids=z['ids'].astype(str), mrna=E, mrna_names=mn, mrna_entrez=ent, meth_gene=MG, meth_names=mg_names, meth_entrez=genes,
                    mirna=Mi, mirna_names=np.asarray(z['mirna_cols']).astype(str), cimp=cimp, goi_cg=g.cg.to_numpy(), goi_gene=g.symbol.to_numpy(), goi_prom=g.promoter.to_numpy(), goi_beta=goi_beta,
                    n_cimp_probes=len(low), n_prom_probes=len(pr_idx))
print(name, n, 'mrna', E.shape, 'meth genes', MG.shape, 'mirna', Mi.shape, 'cimp probes', len(low), flush=True)
