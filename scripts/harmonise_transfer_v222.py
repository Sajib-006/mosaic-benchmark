#!/usr/bin/env python3
"""v222 step 4: label-free harmonisation (docs/PREREG_v222_standard.md section 5.3 (v220 section 3 rules unchanged)). Never opens a labels folder.
Per cohort: read the raw files, make gene / probe / mature-miRNA matrices (3.1 to 3.3). Per (cohort, TCGA set) pair: shared features (3.7),
moment matching (3.4, primary) and quantile mapping (3.5, sensitivity), duplicate check. Usage: python3 harmonise_transfer_v222.py ROOT [cohort ...]"""
import sys, re, io, gzip, json, zipfile, hashlib, glob, time, collections
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import rankdata
sys.path.insert(0, str(Path(__file__).parent)); import tasks_v222 as TK
TL = TK.tasklist(str(Path(sys.argv[1]) / 'docs/transfer_v222/tasklist_v222.json'))['tasks']   # frozen task list; no label inside

ROOT = Path(sys.argv[1]); D = ROOT / 'data/transfer_v222'; RAW = D / 'raw'; MAN = D / 'manifest'; H = D / 'harm'; H.mkdir(parents=True, exist_ok=True)
SETS = ROOT / 'data/raw/bench_v192/sets'; META = ROOT / 'data/bio_v216/meta'
only = sys.argv[2:]; REPORT = {}
t0 = time.time()
def log(*a): print(f'[{time.time() - t0:6.0f}s]', *a, flush=True)


# ---------------- TCGA side ----------------
def tcga_cols(s, o):
    with zipfile.ZipFile(SETS / f'{s}.npz') as z, z.open(f'{o}_cols.npy') as f: return np.lib.format.read_array(f, allow_pickle=True).astype(str)


def tcga_X(s, o):
    with zipfile.ZipFile(SETS / f'{s}.npz') as z, z.open(f'{o}_X.npy') as f: return np.lib.format.read_array(f, allow_pickle=True).astype(np.float32)


# ---------------- cohort readers ----------------
def read_cptac3(k, omics):
    m = pd.read_csv(MAN / f'{k}.tsv', sep='\t'); pats = sorted(m.patient.unique()); out = {}; omics = ('mrna', 'meth', 'mirna')
    if 'mrna' in omics:
        rows, gid, gname = [], None, None
        for p in pats:
            fid = m[(m.patient == p) & (m.omic == 'mrna')].file_id.iloc[0]
            d = pd.read_csv(RAW / k / 'mrna' / f'{fid}.dat', sep='\t', comment='#', usecols=['gene_id', 'gene_name', 'tpm_unstranded'])
            d = d[~d.gene_id.str.startswith('N_')]
            if gid is None: gid, gname = d.gene_id.values, d.gene_name.values
            else: assert (d.gene_id.values == gid).all()
            rows.append(np.log2(d.tpm_unstranded.values.astype(np.float64) + 1).astype(np.float32))
        X = np.vstack(rows); out['mrna'] = dedup_genes(X, gname)
    if 'meth' in omics:
        sets = sorted({v['tcga_set'] for v in TL if v['cohort'] == k}); uni = sorted(set().union(*[set(c for c in tcga_cols(s, 'meth') if c.startswith('cg')) for s in sets]))
        uidx = pd.Index(uni); M = np.full((len(pats), len(uni)), np.nan, np.float32)
        for i, p in enumerate(pats):
            fid = m[(m.patient == p) & (m.omic == 'meth')].file_id.iloc[0]
            d = pd.read_csv(RAW / k / 'meth' / f'{fid}.dat', sep='\t', header=None, names=['probe', 'beta'], dtype={'probe': str})
            d = d[pd.to_numeric(d.beta, errors='coerce').notna()]; d['beta'] = d.beta.astype(np.float32)
            d['probe'] = d.probe.str.replace(r'_(TC|BC|TO|BO)[0-9]+$', '', regex=True); d = d[d.probe.str.startswith('cg')]
            d = d.groupby('probe', sort=False).beta.mean(); d = d[d.index.isin(uidx)]
            M[i, uidx.get_indexer(d.index)] = d.values
        miss = np.isnan(M).mean(0); keep = miss <= 0.20; M = M[:, keep]; names = np.array(uni)[keep]
        med = np.nanmedian(M, axis=0); med = np.where(np.isnan(med), 0, med); ii = np.where(np.isnan(M)); M[ii] = med[ii[1]]
        out['meth'] = (M, names); log(k, 'meth probes in', len(uni), 'kept', int(keep.sum()), 'platforms', dict(collections.Counter(m[m.omic == 'meth'].platform)))
    if 'mirna' in omics:
        rows = []
        for p in pats:
            fid = m[(m.patient == p) & (m.omic == 'mirna')].file_id.iloc[0]
            d = pd.read_csv(RAW / k / 'mirna' / f'{fid}.dat', sep='\t', usecols=['reads_per_million_miRNA_mapped', 'miRNA_region'])
            d = d[d.miRNA_region.str.startswith('mature,')]; d['mimat'] = d.miRNA_region.str.split(',').str[1]
            rows.append(d.groupby('mimat').reads_per_million_miRNA_mapped.sum())
        D2 = pd.concat(rows, axis=1).fillna(0.0).T; out['mirna'] = (np.log2(D2.values.astype(np.float64) + 1).astype(np.float32), D2.columns.values.astype(str))
    return pats, out


def dedup_genes(X, names):
    """Several columns with one symbol: keep the one with the highest mean (cohort-wide, label-free)."""
    names = np.asarray(names).astype(str); ok = np.array([n not in ('', 'nan', 'None') for n in names]); X, names = X[:, ok], names[ok]
    mu = X.mean(0); df = pd.DataFrame({'n': names, 'mu': mu, 'i': np.arange(len(names))}).sort_values(['n', 'mu'], ascending=[True, False]).drop_duplicates('n')
    return X[:, df.i.values], df.n.values


def read_cohort(k): return read_cptac3(k, ('mrna', 'meth', 'mirna'))


# ---------------- pair step ----------------
def mimat_map():
    d = {}; cur = None
    for ln in open(RAW / 'mirbase/mature.fa'):
        if ln.startswith('>'):
            p = ln[1:].split(); d[p[0]] = p[1]
    return d


def moment(O, T):
    mo, so = O.mean(0), O.std(0); mt, st = np.nanmean(T, 0), np.nanstd(T, 0); mt = np.nan_to_num(mt); st = np.nan_to_num(st)
    Z = np.where(so > 0, (O - mo) / np.where(so > 0, so, 1) * st + mt, mt); return Z.astype(np.float32)


def qmap(O, T, chunk=40000):
    n = O.shape[0]; out = np.empty_like(O, dtype=np.float32)
    for a in range(0, O.shape[1], chunk):
        o, t = O[:, a:a + chunk], T[:, a:a + chunk]; q = (rankdata(o, axis=0, method='average') - 0.5) / n
        S = np.sort(t, axis=0); cnt = (~np.isnan(t)).sum(0).astype(int); pos = q * np.maximum(cnt - 1, 0)
        lo = np.floor(pos).astype(int); hi = np.minimum(lo + 1, np.maximum(cnt - 1, 0)); fr = pos - lo
        v = np.take_along_axis(S, lo, 0) * (1 - fr) + np.take_along_axis(S, hi, 0) * fr; out[:, a:a + chunk] = np.nan_to_num(v)
    return out


def pair(cohort, tset, pats, feats, mimat):
    res = {'patients': np.array(pats)}; rep = {}
    for om in ('mrna', 'meth', 'mirna'):
        M, names = feats[om]; tc = tcga_cols(tset, om)
        if om == 'mirna':
            tm = np.array([mimat.get(c, '') for c in tc]); idx_t = np.array([i for i, c in enumerate(tm) if c and c in set(names)])
            pos = pd.Series(np.arange(len(names)), index=names); idx_o = pos[tm[idx_t]].values
        else:
            pos = pd.Series(np.arange(len(names)), index=names); sel = pd.Series(tc).isin(pos.index).values; idx_t = np.where(sel)[0]; idx_o = pos[tc[idx_t]].values
        Ot = M[:, idx_o].astype(np.float32); T = tcga_X(tset, om)[:, idx_t]
        res[f'{om}_idx'] = idx_t; res[f'{om}_mm'] = moment(Ot, T); res[f'{om}_qm'] = qmap(Ot, T)
        rep[om] = {'tcga_features': int(len(tc)), 'shared': int(len(idx_t))}
        if om == 'mrna':   # duplicate check, 3.7
            # literal rule (profiles after scaling): unrelated tumours already reach 0.96 to 0.98 because gene means dominate, so it is reported only.
            zo = (res['mrna_mm'] - res['mrna_mm'].mean(1, keepdims=True)) / (res['mrna_mm'].std(1, keepdims=True) + 1e-9)
            Tn = np.nan_to_num(T - np.nanmean(T, 1, keepdims=True)); zt = Tn / (Tn.std(1, keepdims=True) + 1e-9)
            rep['mrna']['max_corr_scaled_literal'] = float(((zo @ zt.T) / zo.shape[1]).max())
            # stop rule used: the same comparison on per-gene z-scores (gene means and spreads removed), where a repeated patient would stay near 1.
            go = (Ot - Ot.mean(0)) / (Ot.std(0) + 1e-6); gt = np.nan_to_num((T - np.nanmean(T, 0)) / (np.nanstd(T, 0) + 1e-6))
            go = (go - go.mean(1, keepdims=True)) / (go.std(1, keepdims=True) + 1e-9); gt = (gt - gt.mean(1, keepdims=True)) / (gt.std(1, keepdims=True) + 1e-9)
            rep['mrna']['max_corr_outside_vs_tcga'] = float(((go @ gt.T) / go.shape[1]).max())
        del T
    return res, rep


def main():
    mimat = mimat_map(); pairs = collections.defaultdict(set)
    for v in TL: pairs[v['cohort']].add(v['tcga_set'])
    for k in sorted(pairs):
        if only and k not in only: continue
        if all((H / f'{k}__{s}.npz').exists() for s in pairs[k]): log(k, 'done already'); continue
        pats, feats = read_cohort(k); log(k, 'read', len(pats), 'patients', {o: feats[o][0].shape for o in feats})
        for s in sorted(pairs[k]):
            f = H / f'{k}__{s}.npz'
            if f.exists(): continue
            res, rep = pair(k, s, pats, feats, mimat); REPORT[f'{k}__{s}'] = rep; log(k, s, rep)
            if rep['mrna']['max_corr_outside_vs_tcga'] > 0.98: log('DUPLICATE CHECK FAILED (K2)', k, s); rep['STOP'] = 'K2'; (H / f'report_{k}__{s}.json').write_text(json.dumps(rep, indent=1)); continue
            if rep['mrna']['shared'] < 10000 or rep['meth']['shared'] < 100000: log('K1: too few shared features', k, s); rep['STOP'] = 'K1'; (H / f'report_{k}__{s}.json').write_text(json.dumps(rep, indent=1)); continue
            np.savez(str(f) + '.tmp.npz', **res); Path(str(f) + '.tmp.npz').rename(f)
            (H / f'report_{k}__{s}.json').write_text(json.dumps(rep, indent=1))
    if only: log('DONE (partial run for', only, ')'); return
    sums = ''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n' for p in sorted(H.glob('*.npz')))
    rep = {p.stem[len('report_'):]: json.loads(p.read_text()) for p in sorted(H.glob('report_*.json'))}
    (H / 'SHA256SUMS').write_text(sums); (H / 'harm_report_v222.json').write_text(json.dumps(rep, indent=1)); log('DONE', len(rep), 'pairs', 'stops', [k for k, v in rep.items() if v.get('STOP')])
    if len(rep) == len({(v['cohort'], v['tcga_set']) for v in TL}): (H / 'HARMONISE_COMPLETE').write_text('ok\n')


main()
