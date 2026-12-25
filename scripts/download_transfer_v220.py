#!/usr/bin/env python3
"""v220 step 2: downloads on the ARC login node (resumable, md5 checked, 4 threads, backoff). Needs only the manifests (patient and file ids,
no label). Usage: python3 download_transfer_v220.py ROOT   (ROOT contains data/transfer_v220/manifest, raw goes to data/transfer_v220/raw)"""
import sys, hashlib, time, urllib.request, urllib.error, os, shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
ROOT = Path(sys.argv[1]); D = ROOT / 'data/transfer_v220'; RAW = D / 'raw'; MAN = D / 'manifest'


def fetch(url, dest, md5=None, size=None, tries=6):
    dest = Path(dest)
    if dest.exists() and (size is None or dest.stat().st_size == size):
        if md5 is None or hashlib.md5(dest.read_bytes()).hexdigest() == md5: return 'have'
    dest.parent.mkdir(parents=True, exist_ok=True); tmp = dest.with_suffix(dest.suffix + '.part')
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=300) as r, open(tmp, 'wb') as f: shutil.copyfileobj(r, f, 1 << 20)
            if size is not None and tmp.stat().st_size != size: raise IOError('size')
            if md5 is not None:
                h = hashlib.md5()
                with open(tmp, 'rb') as f:
                    for b in iter(lambda: f.read(1 << 20), b''): h.update(b)
                if h.hexdigest() != md5: raise IOError('md5')
            tmp.rename(dest); return 'ok'
        except Exception as e:
            time.sleep(5 * (i + 1) ** 2)
    return 'FAIL ' + url


def job(a): return fetch(*a)


jobs = []
for m in sorted(MAN.glob('cptac*.tsv')):
    df = pd.read_csv(m, sep='\t')
    for _, r in df.iterrows():
        jobs.append((f'https://api.gdc.cancer.gov/data/{r.file_id}', RAW / m.stem / r.omic / f'{r.file_id}.dat', r.md5, int(r['size'])))
print('gdc files', len(jobs), 'GB', sum(j[3] for j in jobs) / 1e9, flush=True)
extra = [('https://www.mirbase.org/download/mature.fa', RAW / 'mirbase/mature.fa', None, None),
         ('http://www.cgga.org.cn/download?file=download/20200506/CGGA.mRNAseq_693.RSEM-genes.20200506.txt.zip&type=mRNAseq_693&time=20200506', RAW / 'cgga/mRNAseq_693.zip', None, None),
         ('http://www.cgga.org.cn/download?file=download/20200506/CGGA.mRNAseq_325.RSEM-genes.20200506.txt.zip&type=mRNAseq_325&time=20200506', RAW / 'cgga/mRNAseq_325.zip', None, None),
         ('https://datahub.assets.cbioportal.org/brca_metabric.tar.gz', RAW / 'metabric/brca_metabric.tar.gz', None, 510321901)]
res = {}
for j in extra:
    res[j[1].name] = fetch(*j); print(j[1].name, res[j[1].name], flush=True)
import tarfile
mb = RAW / 'metabric/data_mrna_illumina_microarray.txt'
if not mb.exists() and (RAW / 'metabric/brca_metabric.tar.gz').exists():
    with tarfile.open(RAW / 'metabric/brca_metabric.tar.gz') as t:
        for m in t:
            if m.name.endswith('data_mrna_illumina_microarray.txt'): mb.write_bytes(t.extractfile(m).read()); break
print('metabric file', mb.exists(), flush=True)
n = {'ok': 0, 'have': 0, 'fail': 0}
with ThreadPoolExecutor(4) as ex:
    for i, r in enumerate(ex.map(job, jobs)):
        n['fail' if r.startswith('FAIL') else r] += 1
        if r.startswith('FAIL'): print(r, flush=True)
        if i % 100 == 0: print(i, n, time.strftime('%H:%M:%S'), flush=True)
print('DONE', n, flush=True)
if n['fail'] == 0: (D / 'raw/DOWNLOAD_COMPLETE').write_text(time.strftime('%F %T') + '\n')
