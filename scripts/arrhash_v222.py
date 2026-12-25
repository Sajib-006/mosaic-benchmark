#!/usr/bin/env python3
"""v222: per-array sha256 of the new TCGA sets (bytes of each array, independent of zip order and compression). Usage: arrhash_v222.py ROOT write OUT.json | arrhash_v222.py ROOT compare REF.json
Reads docs/transfer_v222/tasklist_v222.json under ROOT. No label is compared with anything."""
import sys, json, hashlib, zipfile
from pathlib import Path
import numpy as np
R = Path(sys.argv[1]); mode = sys.argv[2]; TL = json.loads((R / 'docs/transfer_v222/tasklist_v222.json').read_text())['tasks']
def h(s):
    z = zipfile.ZipFile(R / f'data/raw/bench_v192/sets/{s}.npz'); out = {}
    for n in z.namelist():
        a = np.lib.format.read_array(z.open(n), allow_pickle=True); out[n] = hashlib.sha256(np.ascontiguousarray(a.astype(str) if a.dtype.kind in 'OUS' else a).tobytes()).hexdigest()
    return out
if mode == 'write':
    res = {t['tcga_set']: h(t['tcga_set']) for t in TL}; Path(sys.argv[3]).write_text(json.dumps(res, indent=0)); print('wrote', len(res))
else:
    ref = json.loads(Path(sys.argv[3]).read_text()); ok = 0
    for t in TL:
        s = t['tcga_set']
        try: m = h(s) == ref[s]
        except Exception as e: m = False
        print(s, 'MATCH' if m else 'DIFFER or missing', flush=True); ok += m
    print('MATCHING_SETS', ok, 'of', len(TL))
