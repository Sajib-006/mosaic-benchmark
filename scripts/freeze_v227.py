#!/usr/bin/env python3
"""v227 Freeze 1 (pilot) (docs/PREREG_v227.md section 11 and 15). Run once, after the A1 rebuild, the unit tests and the A30 timing, and before any pilot statistic exists.
Writes docs/FREEZE_v227_pilot.md and docs/FREEZE_v227_pilot.hash. Reads hashes and counts only. Usage: freeze_v227.py ROOT"""
import sys, json, hashlib, glob, subprocess
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
R = Path(sys.argv[1]); D = R / 'docs'; V = D / 'v227'; SC = Path(__file__).parent
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest()
J = lambda p: json.loads(Path(p).read_text())
codes = sorted(Path(p).name for p in glob.glob(str(SC / '*v227*')) if not p.endswith('.pyc'))
code = '\n'.join(f'| scripts/{c} | {sha(SC / c)} |' for c in codes)
T = J(V / 'tasklist_v227.json'); cnt = J(V / 'counts_v227.json'); k6t = J(V / 'k6_tcga_v227.json')['summary']; k6c = J(V / 'k6_cptac_v227.json')['summary']; cmp_ = J(V / 'compute_v227.json'); fh = J(V / 'fold_hashes_v227.json')
pt = J(V / 'planted_tcga_v227.json'); pc = J(V / 'planted_cptac_v227.json')
data_files = ['SHA256SUMS_v227.txt', 'cache_manifest_v227.json', 'cptac_cache_manifest_v227.json', 'patients_v227.json', 'tasklist_v227.json', 'counts_v227.json', 'cptac_recount_v227.json', 'fold_hashes_v227.json',
              'planted_tcga_v227.json', 'planted_cptac_v227.json', 'permutation_hashes_v227.json', 'k6_tcga_v227.json', 'k6_cptac_v227.json', 'compute_v227.json']
dh = '\n'.join(f'- docs/v227/{f}: {sha(V / f)}' for f in data_files)
arrays = '\n'.join(f'- data/processed/v227/{f}: {sha(R / "data/processed/v227" / f)}' for f in ('planted_tcga.npz', 'planted_cptac.npz', 'permutations_v227.npz'))
rows = '\n'.join(f"| {t['label']} | {t['n']} | {t['pos']} | {t['share']:.3f} | {len(t['cells'])} |" for t in T['tasks'])
try: commit = subprocess.run(['git', '-C', str(SC.parent), 'rev-parse', '--short', 'HEAD'], capture_output=True, text=True).stdout.strip()
except Exception: commit = ''
g = {k: J(f) for k, f in (('4000', V / 'timing_gpu/tcga_4000.json'),)} if (V / 'timing_gpu/tcga_4000.json').exists() else {}
from fit_v227 import units, PILOT_MODES
uc = {m: len(units(m)) for m in PILOT_MODES}
md = f"""# Freeze 1 of v227: pilot (code, data, tasks, rules)

Date: 2026-12-16. Plan: docs/PREREG_v227.md with amendment A1 (section 18). Step 0: docs/STEP0_v227.md (commit ae91cb5). Ledger row E88.
Written before any pilot statistic exists. After this file no rule below changes (plan section 11: no rescue after Freeze 2, and the pilot rules are fixed here).
No pilot fit has been run. No planted or real label has been scored. The only fits so far are the timing probes of step 0 and of the A30, and the K6 check of planted directions.

## 1. Rules fixed here that the plan left open

1. **A1.** The K6 fix of PREREG_v227.md section 18 is part of the plan. The planted labels of the single-cancer arm were rebuilt with a ridge fit inside each cancer. Old files are in docs/v227/pre_A1.
   K6 after the fix, TCGA: mean R2 {k6t['mean_r2']:.3f}, largest {k6t['max_r2']:.3f}, fires {k6t['K6_fires']}. CPTAC: mean {k6c['mean_r2']:.3f}, largest {k6c['max_r2']:.3f}, fires {k6c['K6_fires']}. Thresholds were not changed (mean above 0.10 or largest above 0.20).
2. **Fit units.** One file per job, size, draw, fold and row group. Pilot units: p1 {uc['p1']}, p2s {uc['p2s']}, p2p {uc['p2p']}, p3s {uc['p3s']}, p3p {uc['p3p']}. The job lists are fixed by scripts/fit_v227.py (function jobs) from the task list and the planted label list:
   - p1: the 8 pilot labels of the task list ({', '.join(T['pilot_labels'])}), sizes 250 (draws 0 and 1), 1000 (draws 0 and 1), 4000 (draw 0), 5 folds. Groups M (real layers) and Fs (fused rows on shuffled layers, NC1, permutations in data/processed/v227/permutations_v227.npz keys P1__label).
   - p2s: single-cancer planted labels with u = 0 (2 per cancer) or u = 0.5 and draw 0 (6 per cancer), 7 cancers, sizes 100 and 240, 5 folds, groups M, F, O.
   - p2p: pooled TCGA planted labels of arm "pooled" with u of 0, 0.5 or 1 (14 labels), sizes 250 and 4000, folds 0 and 1, groups M, F, O.
   - p3s: for each of the 7 cancers, the u = 0 methylation label (draw 0) with its label permuted 5 times, size 240, 5 folds. p3p: 3 permutations of the first pilot label, pooled, size 1000, folds 0 and 1. The permuted label uses the fold and order files of the unpermuted label.
3. **Rows and devices.** Rows as plan section 5.3. The XGB rows (XGB_M, XGB) run on cuda (falcon A30), all others on CPU with 16 cores per job. Oracle rows: balanced logistic regression (default C, max_iter 2000) on the true mRNA direction z_M, and on z_M and z_R, plus the cancer-type block in pooled arms. At u = 0 the extra oracle column is the stored z_R of that label (a random layer-only direction: draw 0 uses methylation, draw 1 uses RPPA). Inner CV seed is 2026 plus the fold number. Subsample = the first n rows of the stored order, sorted. ENET random_state 2026.
4. **Scores.** s = macro-F1 of the out-of-fold calls (argmax of the probability) of the patients of one cell, pooled over the folds of the unit, mean over draws, a zero becomes 0.01. A cell is a cancer type where each class has at least 20 scored patients (the scored patients are the test folds present). In the single-cancer arm the cell is the cancer of the label. INT and INT_M are picked inside each fold by the best inner score, ties to the first row in the pool order. y_A = log(s_MRNA / s_LE), y_B = log(s_INT_M / s_INT). Gain = minus y. Oracle gain = log(s_ORACLE_F / s_ORACLE_M). delta = log(1 / 0.95).
5. **K1.** From P1 only. Cell SD of y at 4,000 patients and the cancer-type SD (method of moments, scripts/scorelib_v227.py variance_components). Slope per cell over the three sizes 250, 1000, 4000, with its own cell and cancer SD. Power of the tie test at 4,000 (true ratio 1.0) and of the flat test (true slope 0) from scripts/power_k1_v227.py with the real cell counts of the full label list ({cnt['K0']['cells']} cells in {cnt['K0']['cancer_types']} cancer types). K1 fires if, for pair A, either power is below 0.80. The pilot has 2 draws at 250 and 1,000, so the slope SD includes more draw noise than the full study will. The top-up (6, 6, 4, 1, 1 draws) is decided in Freeze 2 from the printed numbers. Pair B decides only whether it gets a verdict word. H1b power uses the unit SD of the pair B gain at u = 0.5 in P2 (6 labels per cancer and layer, 7 cancers, true gain 0.005). Below 0.80 makes H1b descriptive.
6. **K2.** G1 per arm and size on the u = 0 units: oracle at most 0.10 of units with a gain above delta. Pair A and pair B at most 0.20 of units, and the upper end of the 90 percent interval (CR2 by cancer type, t with clusters minus 1 df) of the mean gain below delta. G2 per arm and size on the u = 0.5 units: per layer the lower end of the 90 percent interval of the mean oracle gain above delta. Over the three layers at least 0.80 of the units above delta. A layer passes only if both hold, so if the pooled share fails, every layer fails (reading fixed here). K2 fires if G1 fails in any arm and size or if G2 fails for two or more layers in any arm and size.
7. **K3.** At 4,000 patients, pooled arm, u = 1: K3 fires only if no layer has the lower end of the 90 percent interval of the gain above delta in pair B and no layer has it in pair A (reading fixed here: both pairs must fail).
8. **K4.** Plan section 8.3. Single arm: per row, per cancer and permutation, D is macro-F1 minus c(p, q). SE is the SD of the five permutation means over sqrt(5). Band max(0.02, 4.6 SE). Pooled arm: macro-F1 over all scored patients of the label (no split by cancer), mean over 3 permutations, fixed band 0.03. All eleven rows including INT_M and INT.
9. **K5.** Pilot CPU node-hours = sum of fit seconds of the CPU files divided by 3,600 (cap 110). Pilot GPU hours = sum of fit seconds of the XGB files divided by 3,600 (cap 80). This counts every worker as one card, so it is an upper bound when workers share a card.
10. **Verdict.** GO only if none of K0 to K6 fires. K0 and K6 are settled (K0 in step 0, K6 in A1). Applied once. A failed fit is run again with the same settings and never removed.
11. **Readings of plan section 13 kept as step 0 made them** (A1 item 2): whitelist rule, mean-fill variance ranking, u = 0 oracle layer, sample ids, call sets, extra kind.
12. **Tests.** scripts/test_v227.py must print ALL PASSED. The fit scripts print no metric. Only scripts/score_pilot_v227.py and scripts/score_v227.py (with scripts/scorelib_v227.py, imported by them only) compute a score. `fit_v227.py` refuses without this file, its hash file, and the hashes of fit_v227.py and v227_lib.py inside this file.
13. **Compute plan.** Measured in step 0 (CPU) and on the A30 (docs/v227/timing_gpu): see section 5. GPU queue check: logs/gpu_queue_checks.md (pick: falcon a30_normal_q, account prudenlab).

## 2. Code hashes (sha256)

| File | sha256 |
|---|---|
{code}

Repo commit before this freeze: {commit}.

## 3. Data hashes

- Raw and cache hashes: docs/v227/SHA256SUMS_v227.txt and the cache manifests below.
{dh}
{arrays}
- Smallest class count in any subsample (all fold files): {fh['min_patients_per_class_in_any_subsample']}. Fold and order files: {len(fh['hashes'])} files, hashes in fold_hashes_v227.json.
- Planted labels: {pt['checks']['n_labels']} TCGA labels (single-cancer ridge penalties and R2 in planted_tcga_v227.json, key ridge.single_cancer_ridge) and {pc['checks']['n_labels']} CPTAC labels. One y hash per label inside the two JSON files.

## 4. Task list ({len(T['tasks'])} labels, {cnt['K0']['cells']} cells in {cnt['K0']['cancer_types']} cancer types)

| Label | Patients | Positive | Share | Cells |
|---|---|---|---|---|
{rows}

## 5. Compute (measured)

{json.dumps({k: cmp_.get(k) for k in ('pilot_total_h', 'main_total_h', 'full_total_h', 'topup_k1_h', 'tabpfn_S10', 'gpu_full_with_tabpfn_h', 'gpu_topup_total_h', 'gpu_missing', 'K5_cpu_fires', 'K5_gpu_fires')}, indent=1)}

"xgb" is the measured A30 seconds of one fold with one worker on the card. CPU is node-hours of one 16-core job.

## 6. Pilot launch (not submitted by this file)

See the final report of the implementer for the exact commands. Order: p1, p2s, p2p, p3s, p3p on tinkercliffs CPU (16 cores, one process per job with 16 inner workers), the matching --xgb runs on falcon A30, then `python3 scripts/score_pilot_v227.py`.
"""
(D / 'FREEZE_v227_pilot.md').write_text(md); (D / 'FREEZE_v227_pilot.hash').write_text(sha(D / 'FREEZE_v227_pilot.md') + '  FREEZE_v227_pilot.md\n'); print('freeze written', sha(D / 'FREEZE_v227_pilot.md'))
