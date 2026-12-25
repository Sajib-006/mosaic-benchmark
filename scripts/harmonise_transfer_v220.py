#!/usr/bin/env python3
"""v220 step 4: label-free harmonisation (docs/PREREG_v220_transfer.md section 3). Never opens a labels folder.
Per cohort: read the raw files, make gene / probe / mature-miRNA matrices (3.1 to 3.3). Per (cohort, TCGA set) pair: shared features (3.7),
moment matching (3.4, primary) and quantile mapping (3.5, sensitivity), duplicate check. Usage: python3 harmonise_transfer_v220.py ROOT [cohort ...]"""
import sys, re, io, gzip, json, zipfile, hashlib, glob, time, collections
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import rankdata
sys.path.insert(0, str(Path(__file__).parent)); import tasks_v220 as TK

ROOT = Path(sys.argv[1]); D = ROOT / 'data/transfer_v220'; RAW = D / 'raw'; MAN = D / 'manifest'; H = D / 'harm'; H.mkdir(parents=True, exist_ok=True)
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
    m = pd.read_csv(MAN / f'{k}.tsv', sep='\t'); pats = sorted(m.patient.unique()); out = {}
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
        sets = [v['tcga'] for v in TK.T.values() if v['cohort'] == k]; uni = sorted(set().union(*[set(c for c in tcga_cols(s, 'meth') if c.startswith('cg')) for s in sets]))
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


def read_cptac2():
    m = pd.read_csv(MAN / 'cptac2_colon.tsv', sep='\t'); pats = sorted(m.patient.unique()); rows, gid, gname = [], None, None
    for p in pats:
        fid = m[(m.patient == p) & (m.omic == 'mrna')].file_id.iloc[0]
        d = pd.read_csv(RAW / 'cptac2_colon' / 'mrna' / f'{fid}.dat', sep='\t', comment='#', usecols=['gene_id', 'gene_name', 'tpm_unstranded']); d = d[~d.gene_id.str.startswith('N_')]
        if gid is None: gid, gname = d.gene_id.values, d.gene_name.values
        rows.append(np.log2(d.tpm_unstranded.values.astype(np.float64) + 1).astype(np.float32))
    return pats, {'mrna': dedup_genes(np.vstack(rows), gname)}
# note: the CPTAC-2 files are fetched into RAW/cptac2_colon by the download script (manifest cptac2_colon.tsv)


def geo_matrix(acc, tumour_key):
    f = [x for x in glob.glob(str(META / f'*{acc}*series_matrix*'))][0]
    op = gzip.open if f.endswith('.gz') else open; src = gsm = None; start = None
    with op(f, 'rt', errors='replace') as fh:
        for i, ln in enumerate(fh):
            if ln.startswith('!Sample_geo_accession'): gsm = [x.strip('"') for x in ln.rstrip('\n').split('\t')[1:]]
            if ln.startswith('!Sample_source_name_ch1'): src = [x.strip('"') for x in ln.rstrip('\n').split('\t')[1:]]
            if ln.startswith('!series_matrix_table_begin'): start = i + 1; break
    X = pd.read_csv(f, sep='\t', skiprows=start, index_col=0, compression='gzip' if f.endswith('.gz') else None, comment='!', low_memory=False)
    X = X[[g for g in gsm if g in X.columns]]; tum = [tumour_key in s.lower() for g, s in zip(gsm, src) if g in X.columns]
    return X.loc[:, tum]


def read_gpl570_annot():
    f = glob.glob(str(META / '*GPL570*'))[0]; op = gzip.open if f.endswith('.gz') else open; skip = 0
    with op(f, 'rt', errors='replace') as fh:
        for i, ln in enumerate(fh):
            if ln.startswith('!platform_table_begin'): skip = i + 1; break
    d = pd.read_csv(f, sep='\t', skiprows=skip, low_memory=False, compression='gzip' if f.endswith('.gz') else None, comment=None)
    d = d[~d.iloc[:, 0].astype(str).str.startswith('!')]
    col = [c for c in d.columns if c.lower().replace(' ', '') in ('genesymbol', 'gene_symbol')][0]
    return d.set_index(d.columns[0])[col].astype(str)


def read_array(acc, tumour_key):
    X = geo_matrix(acc, tumour_key); ann = read_gpl570_annot().reindex(X.index)
    V = X.values.astype(np.float64)
    if np.nanmax(V) > 100: V = np.log2(V + 1)
    ok = ann.notna() & (ann != 'nan') & (ann != '') & ~ann.str.contains('///', na=False)
    V = V[ok.values].T.astype(np.float32); names = ann[ok].values
    return list(X.columns), {'mrna': dedup_genes(V, names)}


def read_metabric():
    d = pd.read_csv(RAW / 'metabric/data_mrna_illumina_microarray.txt', sep='\t', low_memory=False)
    names = d['Hugo_Symbol'].values; cols = [c for c in d.columns if c not in ('Hugo_Symbol', 'Entrez_Gene_Id')]
    V = d[cols].values.astype(np.float64).T
    if np.nanmax(V) > 100: V = np.log2(V + 1)
    ok = ~np.isnan(V).any(0)    # gene with a missing value in any sample is left out (label-free)
    return list(cols), {'mrna': dedup_genes(V[:, ok].astype(np.float32), names[ok])}


def read_cgga():
    ids = set(pd.read_csv(MAN / 'cgga_ids.tsv', sep='\t').cgga_id); mats = []
    for n in (693, 325):
        with zipfile.ZipFile(RAW / f'cgga/mRNAseq_{n}.zip') as z:
            nm = [x for x in z.namelist() if x.endswith('.txt') and '__MACOSX' not in x][0]
            d = pd.read_csv(io.BytesIO(z.read(nm)), sep='\t', index_col=0); d = d[[c for c in d.columns if c in ids]]; mats.append(d)
    g = mats[0].index.intersection(mats[1].index); D2 = pd.concat([m.loc[g] for m in mats], axis=1); D2 = D2.loc[:, ~D2.columns.duplicated()]
    V = D2.values.astype(np.float64).T
    if np.nanmax(V) > 100: V = np.log2(V + 1)
    ok = ~np.isnan(V).any(0)
    return list(D2.columns), {'mrna': dedup_genes(V[:, ok].astype(np.float32), np.array(g)[ok])}


def read_cohort(k):
    if k.startswith('cptac3'): return read_cptac3(k, TK.COHORT[k]['omics'])
    if k == 'cptac2_colon': return read_cptac2()
    if k == 'gse39582': return read_array('GSE39582', 'denocarcinoma')
    if k == 'acrg': return read_array('GSE62254', 'tumor')
    if k == 'metabric': return read_metabric()
    if k == 'cgga': return read_cgga()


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
    for om in TK.COHORT[cohort]['omics']:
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
    mimat = mimat_map() if (RAW / 'mirbase/mature.fa').exists() else {}
    pairs = collections.defaultdict(set)
    for t, v in TK.T.items(): pairs[v['cohort']].add(v['tcga'])
    for k in sorted(pairs):
        if only and k not in only: continue
        if all((H / f'{k}__{s}.npz').exists() for s in pairs[k]): log(k, 'done already'); continue
        if not only and not all((H / f'{k}__{s}.npz').exists() for s in pairs[k]): log(k, 'MISSING, run it by name first'); continue
        pats, feats = read_cohort(k); log(k, 'read', len(pats), 'patients', {o: feats[o][0].shape for o in feats})
        for s in sorted(pairs[k]):
            f = H / f'{k}__{s}.npz'
            if f.exists(): continue
            res, rep = pair(k, s, pats, feats, mimat); REPORT[f'{k}__{s}'] = rep; log(k, s, rep)
            if rep['mrna']['max_corr_outside_vs_tcga'] > 0.98: log('DUPLICATE CHECK FAILED', k, s); REPORT[f'{k}__{s}']['STOP'] = True; continue
            np.savez(str(f) + '.tmp.npz', **res); Path(str(f) + '.tmp.npz').rename(f)
            (H / f'report_{k}__{s}.json').write_text(json.dumps(rep, indent=1))
    if only: log('DONE (partial run for', only, ')'); return
    sums = ''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n' for p in sorted(H.glob('*.npz')))
    rep = {p.stem[len('report_'):]: json.loads(p.read_text()) for p in sorted(H.glob('report_*.json'))}
    (H / 'SHA256SUMS').write_text(sums); (H / 'harm_report_v220.json').write_text(json.dumps(rep, indent=1)); log('DONE', len(rep), 'pairs')
    if len(rep) == len({(v["cohort"], v["tcga"]) for v in TK.T.values()}): (H / 'HARMONISE_COMPLETE').write_text('ok\n')


main()
