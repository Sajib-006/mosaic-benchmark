#!/usr/bin/env python3
"""v222 analysis 4, step 6 (E55): writes docs/FREEZE_v222_outside.md (task list with counts, label and harmonised-file hashes, shared-feature counts, reproduction result, script hashes).
Run in the repo root. Reads only counts, hashes, reports and reproduction json. No outside label is compared with any prediction. Usage: python3 scripts/freeze_v222.py"""
import json, hashlib, time
from pathlib import Path
D = Path('docs/transfer_v222'); TL = json.loads((D / 'tasklist_v222.json').read_text()); sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
L = [f'# FREEZE v222 analysis 4, outside-TCGA equivalence test ({time.strftime("%Y-%m-%d")})', '',
     'Fixed before any transfer fit, any TCGA score of a new task beyond the fold-0 reproduction check, and any comparison of an outside label with a prediction. Plan: docs/PREREG_v222_standard.md (commit 0200494). Task list commit: b7400a6. Code commit: 891e107.', '',
     f'## Final task list ({TL["n_tasks"]} tasks, {TL["n_cohorts"]} cohorts; K0 met: {TL["testable_K0"]})', '', '| task | cohort | label | TCGA n | outside n | classes scored (outside counts) |', '|---|---|---|---|---|---|']
for t in TL['tasks']: L.append(f"| {t['task']} | {t['cohort']} | {t['kind']} {t['gene'] or ''} | {t['n_tcga']} | {t['n_out']} | {t['out_classes']} |")
dropped = TL.get('dropped_at_freeze', [])
L += ['', 'Primary: y_t = log(MRNA outside macro-F1 / LE outside macro-F1), zero set to 0.01, mean over tasks, CR2 cluster standard error by cohort, df = cohorts - 1, TOST margin log(1/0.95), each side alpha 0.05; bar: TOST p below 0.05.',
      'Rows: LE, ENET, XGB (cuda on falcon A30), MRNA, L2C; reported: svm_rbf, late_stack, best_simple. Scaling: moment matching (primary), quantile mapping (S4). Metric: macro-F1 over the outside classes kept. Seed 2026. No change after this commit (PREREG 5.9).', '',
      'Interpretations made while building the list (all label-count rules, fixed before any omic file was read): kidney outside cases are GDC primary_diagnosis "Renal cell carcinoma, NOS" (the CPTAC-3 clear cell cohort; GDC has no clear-cell term), brain would be "Glioblastoma"; a class below its count limit is dropped and the task needs at least 2 classes left on each side, classes scored are those that pass on both sides; label taken from the manifest sample when the outside study lists it, else the first sorted sample; GBM, SKCM and LAML failed the TCGA complete-case rule (139 or fewer patients with 450K).', '',
      '## Label tables (sha256)', '', 'Outside:', '```', (D / 'labels' / 'SHA256SUMS').read_text().strip(), '```', 'TCGA side:', '```', (D / 'tcga_labels' / 'SHA256SUMS').read_text().strip(), '```', '']
H = D / 'harm'
if (H / 'SHA256SUMS').exists():
    L += ['## Harmonised files (sha256)', '', '```', (H / 'SHA256SUMS').read_text().strip(), '```', '']
    rep = json.loads((H / 'harm_report_v222.json').read_text()); L += ['## Shared features per (cohort, TCGA set) and duplicate check (largest outside-vs-TCGA mRNA correlation, per-gene z-scores)', '', '| pair | mRNA shared | meth shared | miRNA shared | max corr | stop |', '|---|---|---|---|---|---|']
    for k, v in sorted(rep.items()): L.append(f"| {k} | {v['mrna']['shared']} | {v.get('meth', {}).get('shared', '-')} | {v.get('mirna', {}).get('shared', '-')} | {v['mrna']['max_corr_outside_vs_tcga']:.3f} | {v.get('STOP', '')} |")
    L.append('')
rp = D / 'repro'
if rp.exists():
    L += ['## Reproduction check on TCGA fold 0 (second run on the same card: CPU rows within 1e-6, ENET and XGB within 0.01)', '', '| task | pass | largest CPU-row difference | ENET difference | XGB difference |', '|---|---|---|---|---|']
    for f in sorted(rp.glob('*.json')):
        j = json.loads(f.read_text()); d = j['diff_run2_vs_run1']; L.append(f"| {j['task']} | {j['pass']} | {max(abs(v) for k, v in d.items() if k not in ('xgboost', 'enet_concat')):.2e} | {abs(d['enet_concat']):.4f} | {abs(d['xgboost']):.4f} |")
    L.append('')
miss = [(j['task'], j['diff_run2_vs_run1']['enet_concat']) for j in (json.loads(f.read_text()) for f in sorted((D / 'repro').glob('*.json'))) if not j['pass']] if (D / 'repro').exists() else []
L += ['## Reproduction misses accepted (same rule as PREREG A8 of v220; lead decision 2026-11-25)', '', f'{len(miss)} of 30 tasks miss the plan tolerance, all on ENET only: ' + ', '.join(f'{t} ({abs(d):.4f})' for t, d in miss) + '. Largest: z_hnsc_notch1.',
      'Cause: the ENET row uses saga without a random_state, so two runs of the same code on the same card differ (as in v220 A8). LE, XGB (cuda), MRNA and L2C are exactly equal in run 1 and run 2 on all 30 tasks. No row code, seed or setting was changed. The primary test uses only MRNA and LE. In the result, the run-to-run spread of ENET is reported next to every secondary result that uses ENET (S2), and no ENET difference smaller than that spread is read as real.', '',
      '## TCGA sets rebuilt on ARC and checked by hash', '', 'The 30 TCGA sets were built on Deepmed2 (build_tcga_sets_v222.py, reproduction of prad and hnsc passed). The Mac link to Deepmed2 was too slow to stage them (about 0.3 MB/s), so they were rebuilt on ARC with the same code (paths patched by sed in scripts/v222build) from the same public sources: Xena mRNA and miRNA (pancanatlas.xenahubs.net, the older S3 address now returns 403) and cBioPortal datahub 450K files. md5 of all 10 source files equals the Deepmed2 copies (docs/transfer_v222/srcmd5_v222.txt, arcbuild/v222_srcmd5_check.log). ARC job 8975306 (26 minutes): every array of every set equals the Deepmed2 array by sha256 (set_hashes_v222.json, arcbuild/v222_build_arc_compare.log: MATCHING_SETS 30 of 30) and the 30 fold files equal the Deepmed2 fold files by sha256 (foldsha_v222.txt, arcbuild/v222_build_arc_foldcheck.log). Harmonisation, reproduction and all fits use the ARC sets.', '']
S = ['tasks_v222.py', 'labels_tcga_v222.py', 'labels_transfer_v222.py', 'make_tasklist_v222.py', 'build_tcga_sets_v222.py', 'download_transfer_v222.py', 'harmonise_transfer_v222.py', 'transfer_fit_v222.py', 'score_transfer_v222.py', 'power_v222.py',
     'arc_harm_v222.slurm', 'arc_repro_v222.slurm', 'arc_transfer_v222.slurm', 'arc_tcga10_v222.slurm', 'arc_build_v222.slurm', 'build_methcache_v222.py', 'dl_public_v222.sh', 'arrhash_v222.py']
L += ['## Script sha256', ''] + [f'- {sha("scripts/" + s)}  scripts/{s}' for s in S if Path('scripts/' + s).exists()] + ['', 'Freeze commit hash: recorded in the ledger (E55) and in docs/FREEZE_v222_outside.hash.']
Path('docs/FREEZE_v222_outside.md').write_text('\n'.join(L) + '\n'); Path('docs/FREEZE_v222_outside.hash').write_text(sha('docs/FREEZE_v222_outside.md') + '  docs/FREEZE_v222_outside.md\n'); print('wrote docs/FREEZE_v222_outside.md', sha('docs/FREEZE_v222_outside.md'))
