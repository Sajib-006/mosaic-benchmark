#!/usr/bin/env python3
"""v215 DoseSplit library (docs/PLAN_v215_new_method.md section 3). Label-free feature code: nothing in this file takes labels except `fit_predict`,
and `make_features` has no label argument. Gene map: Ensembl GRCh37 (HGNC symbol, chromosome, start, end) and UCSC hg19 cytoBand (arms).
Deviation from the plan text (no setting changed): the plan names the Xena hugo probe map or GENCODE v19, both keyed by symbol; the EB++ matrix is keyed by entrez id
while the set columns are symbols, so the Ensembl GRCh37 BioMart table (same hg19 coordinates, keyed by entrez id) is used."""
from pathlib import Path
import numpy as np, pandas as pd, numba
from numba import njit, prange

ROOT = Path(__file__).resolve().parent.parent; DR = ROOT / 'data/raw/dose_v215'
SETTINGS = {'F': 3.0, 'K_grid': [0, 5, 15], 'c_grid': [1.0, 3.0], 'factor_grid': [0.5, 1.0, 2.0, 8.0], 'k_grid': [500, 1000, 2000], 'bins': (15, 50), 'burden_thr': 0.3, 'use_meth_mirna': True}


@njit(cache=True)
def tv1d(y, lam):
    """Exact 1D total-variation denoising (Condat 2013): argmin 0.5*sum (x-y)^2 + lam*sum |x[i+1]-x[i]|."""
    n = len(y); out = np.empty(n)
    if n == 0: return out
    if n == 1 or lam <= 0: out[:] = y; return out
    k = 0; k0 = 0; umin = lam; umax = -lam; vmin = y[0] - lam; vmax = y[0] + lam; kplus = 0; kminus = 0; twolam = 2.0 * lam; minlam = -lam
    while True:
        while k == n - 1:
            if umin < 0.0:
                while True:
                    out[k0] = vmin; k0 += 1
                    if k0 > kminus: break
                kminus = k0; k = k0; vmin = y[k0]; umin = lam; umax = vmin + umin - vmax
            elif umax > 0.0:
                while True:
                    out[k0] = vmax; k0 += 1
                    if k0 > kplus: break
                kplus = k0; k = k0; vmax = y[k0]; umax = minlam; umin = vmax + umax - vmin
            else:
                vmin += umin / (k - k0 + 1)
                while True:
                    out[k0] = vmin; k0 += 1
                    if k0 > k: break
                return out
        umin += y[k + 1] - vmin
        if umin < minlam:
            while True:
                out[k0] = vmin; k0 += 1
                if k0 > kminus: break
            kplus = k0; kminus = k0; k = k0; vmin = y[k0]; vmax = vmin + twolam; umin = lam; umax = minlam
        else:
            umax += y[k + 1] - vmax
            if umax > lam:
                while True:
                    out[k0] = vmax; k0 += 1
                    if k0 > kplus: break
                kplus = k0; kminus = k0; k = k0; vmax = y[k0]; vmin = vmax - twolam; umin = lam; umax = minlam
            else:
                k += 1
                if umin >= lam:
                    kminus = k; vmin += (umin - lam) / (kminus - k0 + 1); umin = lam
                if umax <= minlam:
                    kplus = k; vmax += (umax + lam) / (kplus - k0 + 1); umax = minlam


@njit(parallel=True, cache=True)
def tv_rows(R, seg_start, seg_end, lam):
    """R: n x g residuals in genome order; segments (arms) [seg_start[j], seg_end[j]); lam: per row."""
    n = R.shape[0]; out = np.empty_like(R)
    for i in prange(n):
        for j in range(len(seg_start)):
            a = seg_start[j]; b = seg_end[j]
            out[i, a:b] = tv1d(R[i, a:b].astype(np.float64), lam[i])
    return out


def gene_table():
    bm = pd.read_csv(DR / 'biomart_grch37_genes.tsv', sep='\t'); bm.columns = ['entrez', 'sym', 'chr', 'start', 'end']
    bm = bm.dropna(subset=['entrez']); bm = bm[bm.chr.isin([str(i) for i in range(1, 23)])].copy()
    bm['entrez'] = bm.entrez.astype(int).astype(str); bm['chr'] = bm.chr.astype(int); bm['mid'] = (bm.start + bm.end) / 2
    bm = bm.dropna(subset=['sym']).sort_values(['sym', 'start']).drop_duplicates('sym').set_index('sym')   # the mRNA columns of the sets are HGNC symbols
    cb = pd.read_csv(DR / 'cytoBand.txt.gz', sep='\t', header=None, names=['chr', 's', 'e', 'name', 'stain']); cb['chr'] = cb.chr.str.replace('chr', '')
    pend = cb[cb.name.str.startswith('p')].groupby('chr').e.max()
    bm['arm'] = [f'{c}p' if m <= pend[str(c)] else f'{c}q' for c, m in zip(bm.chr, bm.mid)]
    bm['sym'] = bm.index; return bm[['sym', 'chr', 'start', 'end', 'mid', 'arm']]


class Layout:
    """Genome layout of the mRNA columns (entrez ids). `shuffle_seed` permutes the (chr, mid, arm) assignment over all positioned genes (control)."""
    def __init__(self, cols, shuffle_seed=None):
        gt = gene_table(); cols = np.asarray(cols).astype(str); loc = gt.index.get_indexer(cols); has = loc >= 0
        self.pos_idx = np.where(has)[0]; g = gt.iloc[loc[has]]
        chrom, mid, arm = g.chr.values.copy(), g.mid.values.copy(), g.arm.values.copy()
        if shuffle_seed is not None:
            p = np.random.default_rng(shuffle_seed).permutation(len(chrom)); chrom, mid, arm = chrom[p], mid[p], arm[p]
        self.chr, self.mid, self.arm = chrom, mid, arm; self.ncol = len(cols)


def _ranks(vals):
    u, inv = np.unique(vals, return_inverse=True); return inv


def make_features(Xm, tr, layout, K, c, cfg=SETTINGS, svd=None):
    """Label-free. Xm: n x G mRNA (log2, prefiltered columns, NaN-filled by training medians). tr: outer-training row indices.
    Returns dict D (n x dd), D_names, P (n x G program part), PC (n x K), arm_cols (index list), meta."""
    n, G = Xm.shape; Xm = Xm.astype(np.float32)
    med = np.median(Xm[tr], 0); mu = Xm[tr].mean(0); sd = Xm[tr].std(0); sd = np.where(sd < 1e-6, 1.0, sd); Z = (Xm - mu) / sd
    if svd is None:
        U, S, Vt = np.linalg.svd(Z[tr], full_matrices=False); svd = Vt[:15].T.astype(np.float32)      # G x 15
    V = svd[:, :K]; S_all = Z @ V if K > 0 else np.zeros((n, 0), np.float32)
    keep = np.zeros(G, bool); keep[layout.pos_idx] = (med[layout.pos_idx] >= cfg['F'])
    gi_all = layout.pos_idx; sel = keep[gi_all]; gi = gi_all[sel]; ch, md, ar = layout.chr[sel], layout.mid[sel], layout.arm[sel]
    order = np.lexsort((md, ch * 10 + (np.array([a[-1] == 'q' for a in ar]) if len(ar) else 0)))
    gi, ch, md, ar = gi[order], ch[order], md[order], ar[order]
    R = Z[:, gi] - (S_all @ V[gi].T if K > 0 else 0)
    arm_id = _ranks(ar) if False else np.array([hash(a) for a in ar]); brk = np.r_[0, np.where(arm_id[1:] != arm_id[:-1])[0] + 1, len(gi)]
    s0, s1 = brk[:-1].astype(np.int64), brk[1:].astype(np.int64)
    dif = np.abs(np.diff(R, axis=1)); inside = np.ones(len(gi) - 1, bool); inside[brk[1:-1] - 1] = False
    sig = np.median(dif[:, inside], axis=1) / 0.6745 / np.sqrt(2) + 1e-6
    d = tv_rows(np.ascontiguousarray(R, dtype=np.float64), s0, s1, (c * sig).astype(np.float64)).astype(np.float32)
    feats, names = [], []
    for b in cfg['bins']:
        for a_, e_ in zip(s0, s1):
            m = e_ - a_
            if m < 5: continue
            cuts = list(range(0, m, b))
            if len(cuts) > 1 and m - cuts[-1] < b / 2: cuts = cuts[:-1]
            cuts.append(m)
            for u, v in zip(cuts[:-1], cuts[1:]):
                feats.append(d[:, a_ + u:a_ + v].mean(1)); names.append(('bin%d' % b, int(ch[a_]), float(md[a_ + u]), float(md[a_ + v - 1]), str(ar[a_])))
    arm_means = []
    for a_, e_ in zip(s0, s1):
        if e_ - a_ < 20: continue
        arm_means.append(d[:, a_:e_].mean(1)); feats.append(arm_means[-1]); names.append(('arm', int(ch[a_]), float(md[a_]), float(md[e_ - 1]), str(ar[a_])))
    AM = np.stack(arm_means, 1) if arm_means else np.zeros((n, 1), np.float32)
    feats.append(np.abs(AM).mean(1)); names.append(('burden_mean', 0, 0.0, 0.0, 'all')); feats.append((np.abs(AM) > cfg['burden_thr']).mean(1)); names.append(('burden_share', 0, 0.0, 0.0, 'all'))
    D = np.stack(feats, 1).astype(np.float32)
    P = Z.copy(); P[:, gi] = Z[:, gi] - d
    return {'D': D, 'D_names': names, 'P': P, 'PC': S_all, 'svd': svd}
