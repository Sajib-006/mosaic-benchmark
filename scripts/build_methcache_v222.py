#!/usr/bin/env python3
"""v222: meth_cache npz files for the studies of the new TCGA sets, same code as the cache step of build_pretrain_v198.py (cBioPortal PanCan Atlas 450K text files).
Usage: build_methcache_v222.py ROOT study [study ...]"""
import sys
from pathlib import Path
import numpy as np, pandas as pd
R = Path(sys.argv[1]); cache = R / 'data/pretrain_v198/meth_cache'; cache.mkdir(parents=True, exist_ok=True)
for s in sys.argv[2:]:
    f = R / f'data/raw/bench_v192/meth/{s}_hm450.txt'
    if (cache / f'{s}.npz').exists(): print('have', s); continue
    assert sum(1 for _ in open(f)) >= 390000, s
    df = pd.read_csv(f, sep='\t', index_col=0, low_memory=False).drop(columns=['NAME', 'DESCRIPTION', 'TRANSCRIPT_ID'], errors='ignore')
    df = df.loc[:, df.columns.str[13:15] == '01']; df.columns = df.columns.str[:12]; df = df.loc[:, ~df.columns.duplicated()]
    np.savez(str(cache / f'{s}.tmp.npz'), X=df.to_numpy(np.float32).T, probes=np.asarray(df.index.astype(str)), ids=np.asarray(df.columns.astype(str))); (cache / f'{s}.tmp.npz').rename(cache / f'{s}.npz'); print('cache', s, df.shape, flush=True)
