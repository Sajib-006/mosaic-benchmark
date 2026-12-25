#!/usr/bin/env python3
"""v220 step 7: writes docs/FREEZE_v220.md (task list with counts, label and harmonised-file hashes, shared-feature counts, reproduction result, script hashes).
Run in the repo root. Reads only counts, hashes, reports and reproduction json. No outside label is compared with any prediction.
Usage: python3 scripts/freeze_v220.py"""
import json, hashlib, time
from pathlib import Path
import sys; sys.path.insert(0, 'scripts'); import tasks_v220 as TK
D = Path('docs/transfer_v220'); cnt = json.loads((D / 'counts_v220.json').read_text()); sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
L = [f'# FREEZE v220 ({time.strftime("%Y-%m-%d")})', '',
     'Fixed before any transfer fit and before any outside label is compared with any prediction. Prereg: docs/PREREG_v220_transfer.md (commit 78ece9c).', '',
     '## Final task list', '', 'T3 (primary, 10 tasks): ' + ', '.join(f'{t} ({cnt[t]["n"]})' for t in TK.tasks('T3')) + '. Classes: driver 4, epigenetic 2, expression 4.',
     'T1 (mRNA only, descriptive): ' + ', '.join(f'{t} ({cnt[t]["n"]})' for t in TK.tasks('T1')) + '.', '',
     'Map (FREEZE_v217, unchanged): driver ENET, epigenetic L2C, expression MRNA. Rows: LE, ENET, XGB, MRNA, L2C; reported not in the set: svm_rbf, late_stack, best_simple.',
     'Statistic: mean regret of the named row over T3 tasks; exact class-shuffle test (3,150 shuffles for 4, 2, 4); one-sided; bar p below 0.05; testable with at least 6 tasks and 2 classes with 2 tasks. Metric: macro-F1. Scaling: moment matching (primary), quantile mapping (S6 only). Device: cuda on falcon A30 for XGB. Seed 2026. No change after this commit (PREREG 5.5).', '',
     '## Label tables (sha256, written before any harmonised file existed)', '', '```', (D / 'labels' / 'SHA256SUMS').read_text().strip(), '```', '']
H = D / 'harm'
if (H / 'SHA256SUMS').exists():
    L += ['## Harmonised files (sha256)', '', '```', (H / 'SHA256SUMS').read_text().strip(), '```', '']
    rep = json.loads((H / 'harm_report_v220.json').read_text()); L += ['## Shared features per (cohort, TCGA set) and duplicate check (largest outside-vs-TCGA mRNA correlation)', '', '| pair | mRNA shared | meth shared | miRNA shared | max corr |', '|---|---|---|---|---|']
    for k, v in sorted(rep.items()): L.append(f"| {k} | {v['mrna']['shared']} | {v.get('meth', {}).get('shared', '-')} | {v.get('mirna', {}).get('shared', '-')} | {v['mrna']['max_corr_outside_vs_tcga']:.3f} |")
    L.append('')
rp = D / 'repro'
if rp.exists():
    L += ['## Reproduction check on TCGA fold 0 (CPU rows within 1e-6, XGB within 0.01 of the stored score)', '', '| task | pass | largest CPU-row difference | XGB difference |', '|---|---|---|---|']
    for f in sorted(rp.glob('*.json')):
        j = json.loads(f.read_text()); d = j['diff_full_vs_stored']; L.append(f"| {j['task']} | {j['pass']} | {max(abs(v) for k, v in d.items() if k != 'xgboost'):.2e} | {abs(d['xgboost']):.4f} |")
    L.append('')
L += ['## Reproduction misses accepted (PREREG A8)', '', 'x_paad_cdkn2a XGB differs from the stored fold 0 by 0.077; a CPU rerun gives exactly the stored value (docs/transfer_v220/repro_cpu), so it is a device effect. x_hnsc_grade ENET differs by 0.0072; a CPU rerun reproduces ENET exactly, so it is a device effect too. All other rows of all 10 sets reproduce exactly. XGB stays on cuda for all transfer fits. No seed or solver change.', '']
S = ['tasks_v220.py', 'labels_transfer_v220.py', 'download_transfer_v220.py', 'harmonise_transfer_v220.py', 'transfer_fit_v220.py', 'score_transfer_v220.py', 'fig_v220.py', 'report_v220.py', 'fake_smoke_v220.py', 'power_v220.py',
     'arc_harm_v220.slurm', 'arc_repro_v220.slurm', 'arc_transfer_v220.slurm', 'arc_t1_v220.slurm']
L += ['## Script sha256', ''] + [f'- {sha("scripts/" + s)}  scripts/{s}' for s in S if Path('scripts/' + s).exists()] + ['', 'Freeze commit hash: recorded in the ledger (E37) and in docs/FREEZE_v220.hash.']
Path('docs/FREEZE_v220.md').write_text('\n'.join(L) + '\n'); Path('docs/FREEZE_v220.hash').write_text(sha('docs/FREEZE_v220.md') + '  docs/FREEZE_v220.md\n'); print('wrote docs/FREEZE_v220.md', sha('docs/FREEZE_v220.md'))
