#!/usr/bin/env python3
"""v222 analysis 4 step 4 (E53): downloads on the ARC login node (resumable, md5 checked, 4 threads, backoff) for the cohorts named on the command line.
Needs only the manifests (patient and file ids, no label). Cohorts that v220 already downloaded are linked, not fetched again (see arc_step_v222.sh).
Usage: python3 download_transfer_v222.py ROOT cohort [cohort ...]   (manifests in ROOT/data/transfer_v222/manifest, raw in ROOT/data/transfer_v222/raw)"""
import sys, hashlib, time, urllib.request, shutil
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import pandas as pd
ROOT = Path(sys.argv[1]); D = ROOT / 'data/transfer_v222'; RAW = D / 'raw'; MAN = D / 'manifest'; COH = sys.argv[2:]


def fetch(url, dest, md5=None, size=None, tries=6):
    dest = Path(dest)
    if dest.exists() and (size is None or dest.stat().st_size == size): return 'have'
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
for c in COH:
    df = pd.read_csv(MAN / f'{c}.tsv', sep='\t')
    for _, r in df.iterrows(): jobs.append((f'https://api.gdc.cancer.gov/data/{r.file_id}', RAW / c / r.omic / f'{r.file_id}.dat', r.md5, int(r['size'])))
print('gdc files', len(jobs), 'GB', sum(j[3] for j in jobs) / 1e9, flush=True)
n = {'ok': 0, 'have': 0, 'fail': 0}
with ThreadPoolExecutor(4) as ex:
    for i, r in enumerate(ex.map(job, jobs)):
        n['fail' if r.startswith('FAIL') else r] += 1
        if r.startswith('FAIL'): print(r, flush=True)
        if i % 100 == 0: print(i, n, time.strftime('%H:%M:%S'), flush=True)
print('DONE', n, flush=True)
if n['fail'] == 0:
    for c in COH: (RAW / f'{c}.COMPLETE').write_text(time.strftime('%F %T') + '\n')
