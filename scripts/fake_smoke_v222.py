#!/usr/bin/env python3
"""v222 smoke: fake predictions and random labels for the frozen task list, then the scoring script and the figure script end to end. Reads no real label.
Usage: python3 fake_smoke_v222.py SCRATCH_DIR   (SCRATCH_DIR must be empty or new; repo docs/transfer_v222/tasklist_v222.json is copied in)"""
import sys, json, shutil, subprocess, os
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); import tasks_v222 as TK
S = Path(sys.argv[1]); S.mkdir(parents=True, exist_ok=True); repo = Path(__file__).parent.parent
(S / 'docs/transfer_v222').mkdir(parents=True, exist_ok=True); shutil.copy(repo / 'docs/transfer_v222/tasklist_v222.json', S / 'docs/transfer_v222/')
TL = TK.tasklist(str(S / 'docs/transfer_v222/tasklist_v222.json'))['tasks']; rng = np.random.default_rng(7); lab = S / 'data/transfer_v222/labels'; lab.mkdir(parents=True, exist_ok=True)
for sp in TL:
    t = sp['task']; cl = sp['classes_scored']; n = sp['n_out']; pats = [f'P{i:04d}' for i in range(n)]; y = rng.choice(cl, n, p=np.array(list(sp['out_classes'].values())) / n)
    pd.DataFrame({'patient': pats, 'label': y}).to_csv(lab / f'{t}.tsv', sep='\t', index=False); (S / f'artifacts/transfer_v222/{t}').mkdir(parents=True, exist_ok=True)
    allc = sorted(set(cl) | set(sp['tcga_classes']))
    for r in TK.ROWS + ['svm_rbf', 'late_stack', 'best_simple']:
        P = rng.dirichlet(np.ones(len(allc)), n); np.savez(S / f'artifacts/transfer_v222/{t}/{r}.npz', patients=np.array(pats), proba_mm=P, proba_qm=P[rng.permutation(n)], classes=np.array(allc), inner=rng.random())
    d = S / f"artifacts/bench_v193/simple/{sp['tcga_set']}"; d.mkdir(parents=True, exist_ok=True)
    pd.DataFrame([{'fold': f, 'method': m, 'f1_macro': rng.random()} for f in range(10) for m in TK.ROWS + ['svm_rbf', 'late_stack', 'best_simple']]).to_csv(d / 'folds.csv', index=False)
    d = S / f"artifacts/bench_v204/mrna_only_lr/{sp['tcga_set']}"; d.mkdir(parents=True, exist_ok=True); pd.DataFrame([{'fold': f, 'f1_macro': rng.random()} for f in range(10)]).to_csv(d / 'folds.csv', index=False)
env = dict(os.environ, V222_ROOT=str(S)); (S / 'docs').mkdir(exist_ok=True)
r = subprocess.run([sys.executable, str(Path(__file__).parent / 'score_transfer_v222.py'), '--tasks', 'all', '--no-guard', '--out', 'scored'], env=env, capture_output=True, text=True); print(r.stdout[-1800:], r.stderr[-1500:])
if r.returncode == 0: print(subprocess.run([sys.executable, str(Path(__file__).parent / 'fig_v222.py'), str(S / 'scored/scored_v222.json'), str(S / 'fig')], capture_output=True, text=True))
