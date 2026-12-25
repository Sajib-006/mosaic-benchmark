#!/usr/bin/env python3
"""v220 smoke: FAKE predictions and RANDOM labels in a temp folder, to run score_transfer_v220.py end to end (no real outside label or prediction).
Usage: python3 fake_smoke_v220.py TMPDIR  then  V220_ART=TMPDIR/art V220_LAB=TMPDIR/lab python3 score_transfer_v220.py --tasks all --no-guard --out TMPDIR/out"""
import sys, zipfile, numpy as np, pandas as pd
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent)); import tasks_v220 as TK
tmp = Path(sys.argv[1]); rng = np.random.default_rng(5); SETS = Path('/mnt/disk/sajibacharjeedip/projects/MOSAIC/data/raw/bench_v192/sets')
(tmp / 'lab').mkdir(parents=True, exist_ok=True)
for t, sp in TK.T.items():
    z = zipfile.ZipFile(SETS / f"{sp['tcga']}.npz"); y = np.lib.format.read_array(z.open('y.npy'), allow_pickle=True).astype(str); cl = sorted(set(y)); n = 90
    pats = [f'p{i}' for i in range(n)]; labs = rng.choice(list(sp['lab'].values()), n)
    pd.DataFrame({'patient': pats, 'label': labs}).to_csv(tmp / 'lab' / f'{t}.tsv', sep='\t', index=False)
    for r in (TK.ROWS + ['svm_rbf', 'late_stack', 'best_simple'] if sp['tier'] == 'T3' else ['mrna_only_lr']):
        d = tmp / 'art' / t; d.mkdir(parents=True, exist_ok=True); P = rng.dirichlet(np.ones(len(cl)), n)
        np.savez(d / f'{r}.npz', patients=np.array(pats), proba_mm=P, proba_qm=P, classes=np.array(cl), inner=0.5)
pd.DataFrame({'patient': [f'p{i}' for i in range(90)], 'label': rng.choice(['MSI', 'MSS'], 90)}).to_csv(tmp / 'lab' / 's5_ucec_msi.tsv', sep='\t', index=False)
print('fake ok')
