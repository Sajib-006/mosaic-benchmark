#!/usr/bin/env python3
"""v227 step 0 item 5: pooled TCGA cache (mRNA, methylation, miRNA, RPPA, cancer type) for the patients of docs/v227/patients_v227.json.
Rows follow the order of the patient list (sorted ids). One .npy per layer (float32, patients x features, NaN for missing) plus names and a manifest with sizes and sha256.
Reads values only to store them. No label is read. Usage: build_cache_v227.py ROOT"""
import sys, json, gzip, hashlib, subprocess, time
from pathlib import Path
import numpy as np, pandas as pd
R = Path(sys.argv[1]); XD = R / 'data/raw/bench_v192/xena'; TD = R / 'data/raw/v223/tcga'; OUT = R / 'data/processed/v227'; OUT.mkdir(parents=True, exist_ok=True)
P = json.loads((R / 'docs/v227/patients_v227.json').read_text())['patients']; pats = sorted(P); n = len(pats); t0 = time.time()
def hdr(p): return gzip.open(p, 'rt').readline().rstrip('\n').split('\t')
def pick(cols):  # patient -> first sorted sample id of type 01
    d = {}
    for s in sorted(c for c in cols if c[13:15] == '01'): d.setdefault(s[:12], s)
    return d
def xena(fn, name, nrows=None):
    f = XD / fn; cols = hdr(f); m = pick(cols[1:]); sel = [m[p] for p in pats]
    if nrows is None: nrows = int(subprocess.check_output(f'zcat {f} | wc -l', shell=True).split()[0]) - 1
    X = np.lib.format.open_memmap(OUT / f'{name}.tmp.npy', mode='w+', dtype=np.float32, shape=(n, nrows)); names = []; r = 0
    for ch in pd.read_csv(f, sep='\t', index_col=0, usecols=['sample'] + sel, chunksize=20000, dtype={c: np.float32 for c in sel}, low_memory=False):
        ch = ch[sel]; X[:, r:r + len(ch)] = ch.to_numpy(np.float32).T; names += list(ch.index.astype(str)); r += len(ch)
        print(name, r, f'{time.time() - t0:.0f}s', flush=True)
    assert r == nrows, (r, nrows); X.flush(); del X; (OUT / f'{name}.tmp.npy').rename(OUT / f'{name}.npy'); np.save(OUT / f'{name}_features.npy', np.array(names)); return nrows
sizes = {}
sizes['mrna'] = xena('EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz', 'mrna', 20531)
sizes['mirna'] = xena('pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena.gz', 'mirna', 743)
rp = pd.read_csv(TD / 'TCGA-RPPA-pancan-clean.txt', sep='\t'); m = pick(rp.SampleID); rp = rp.set_index('SampleID').drop(columns=['TumorType']).loc[[m[p] for p in pats]]
np.save(OUT / 'rppa.npy', rp.to_numpy(np.float32)); np.save(OUT / 'rppa_features.npy', np.array(rp.columns.astype(str))); sizes['rppa'] = rp.shape[1]
np.save(OUT / 'patients.npy', np.array(pats)); np.save(OUT / 'cancer.npy', np.array([P[p] for p in pats]))
sizes['meth'] = xena('pancan_meth450.xena.gz', 'meth')
man = {'n_patients': n, 'features': sizes, 'files': {}}
for f in sorted(OUT.glob('*.npy')): man['files'][f.name] = {'bytes': f.stat().st_size, 'sha256': hashlib.sha256(f.read_bytes()).hexdigest()} if f.stat().st_size < 3e9 else {'bytes': f.stat().st_size, 'sha256': subprocess.check_output(['sha256sum', str(f)]).split()[0].decode()}
(R / 'docs/v227/cache_manifest_v227.json').write_text(json.dumps(man, indent=1)); print('done', f'{time.time() - t0:.0f}s', flush=True)
