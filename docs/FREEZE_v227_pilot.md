# Freeze 1 of v227: pilot (code, data, tasks, rules)

Date: 2026-12-16. Plan: docs/PREREG_v227.md with amendment A1 (section 18). Step 0: docs/STEP0_v227.md (commit ae91cb5). Ledger row E88.
Written before any pilot statistic exists. After this file no rule below changes (plan section 11: no rescue after Freeze 2, and the pilot rules are fixed here).
No pilot fit has been run. No planted or real label has been scored. The only fits so far are the timing probes of step 0 and of the A30, and the K6 check of planted directions.

## 1. Rules fixed here that the plan left open

1. **A1.** The K6 fix of PREREG_v227.md section 18 is part of the plan. The planted labels of the single-cancer arm were rebuilt with a ridge fit inside each cancer. Old files are in docs/v227/pre_A1.
   K6 after the fix, TCGA: mean R2 -0.176, largest 0.147, fires False. CPTAC: mean -0.084, largest -0.018, fires False. Thresholds were not changed (mean above 0.10 or largest above 0.20).
2. **Fit units.** One file per job, size, draw, fold and row group. Pilot units: p1 200, p2s 560, p2p 56, p3s 175, p3p 6. The job lists are fixed by scripts/fit_v227.py (function jobs) from the task list and the planted label list:
   - p1: the 8 pilot labels of the task list (TP53_mut, PIK3CA_mut, CDKN2A_del, KRAS_mut, PTEN_mut, MYC_amp, ARID1A_mut, KMT2D_mut), sizes 250 (draws 0 and 1), 1000 (draws 0 and 1), 4000 (draw 0), 5 folds. Groups M (real layers) and Fs (fused rows on shuffled layers, NC1, permutations in data/processed/v227/permutations_v227.npz keys P1__label).
   - p2s: single-cancer planted labels with u = 0 (2 per cancer) or u = 0.5 and draw 0 (6 per cancer), 7 cancers, sizes 100 and 240, 5 folds, groups M, F, O.
   - p2p: pooled TCGA planted labels of arm "pooled" with u of 0, 0.5 or 1 (14 labels), sizes 250 and 4000, folds 0 and 1, groups M, F, O.
   - p3s: for each of the 7 cancers, the u = 0 methylation label (draw 0) with its label permuted 5 times, size 240, 5 folds. p3p: 3 permutations of the first pilot label, pooled, size 1000, folds 0 and 1. The permuted label uses the fold and order files of the unpermuted label.
3. **Rows and devices.** Rows as plan section 5.3. The XGB rows (XGB_M, XGB) run on cuda (falcon A30), all others on CPU with 16 cores per job. Oracle rows: balanced logistic regression (default C, max_iter 2000) on the true mRNA direction z_M, and on z_M and z_R, plus the cancer-type block in pooled arms. At u = 0 the extra oracle column is the stored z_R of that label (a random layer-only direction: draw 0 uses methylation, draw 1 uses RPPA). Inner CV seed is 2026 plus the fold number. Subsample = the first n rows of the stored order, sorted. ENET random_state 2026.
4. **Scores.** s = macro-F1 of the out-of-fold calls (argmax of the probability) of the patients of one cell, pooled over the folds of the unit, mean over draws, a zero becomes 0.01. A cell is a cancer type where each class has at least 20 scored patients (the scored patients are the test folds present). In the single-cancer arm the cell is the cancer of the label. INT and INT_M are picked inside each fold by the best inner score, ties to the first row in the pool order. y_A = log(s_MRNA / s_LE), y_B = log(s_INT_M / s_INT). Gain = minus y. Oracle gain = log(s_ORACLE_F / s_ORACLE_M). delta = log(1 / 0.95).
5. **K1.** From P1 only. Cell SD of y at 4,000 patients and the cancer-type SD (method of moments, scripts/scorelib_v227.py variance_components). Slope per cell over the three sizes 250, 1000, 4000, with its own cell and cancer SD. Power of the tie test at 4,000 (true ratio 1.0) and of the flat test (true slope 0) from scripts/power_k1_v227.py with the real cell counts of the full label list (114 cells in 21 cancer types). K1 fires if, for pair A, either power is below 0.80. The pilot has 2 draws at 250 and 1,000, so the slope SD includes more draw noise than the full study will. The top-up (6, 6, 4, 1, 1 draws) is decided in Freeze 2 from the printed numbers. Pair B decides only whether it gets a verdict word. H1b power uses the unit SD of the pair B gain at u = 0.5 in P2 (6 labels per cancer and layer, 7 cancers, true gain 0.005). Below 0.80 makes H1b descriptive.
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
| scripts/arc_a1_v227.slurm | 47954785f18b5f5dae7c2efaea6c2fda5a94275a44822532b4ab4a1e8273c28d |
| scripts/arc_cache_v227.slurm | 5d949d05cde331f605698f3685b4f9ab76ca06c76511180f154656dea4c4475b |
| scripts/arc_dl_v227.sh | 629b824df3b9e798e3018e3dcfff96057146c4a0a06d97bb568fb81c45641816 |
| scripts/arc_folds_a1_v227.slurm | 8e495e1a6fcc994c82dbb3e57cca593fa276548208172dc0d1ba8b777ac367cb |
| scripts/arc_hash_v227.slurm | 7fff06618af1af67cb33f348bcda237a879c903c5592640bf3466e2a1e27c0b0 |
| scripts/arc_pilot_cpu_v227.slurm | 36ef8b3d1a9d8f1667fd6709895650cfcab755fb5911302405ab5865a97483ce |
| scripts/arc_pilot_xgb_v227.slurm | 975bb45ac03b5a4ca1a5f0245110e431ff24aef043145afac0c1f21c9138b9c6 |
| scripts/arc_planted_v227.slurm | 81bfdaf8793ab3c47f4f36840ac3dc239700017fa7f89554b31fa387e8c72c45 |
| scripts/arc_probe_gpu_v227.slurm | 8b74e33d63d76814fd1ffe59abed05dfb4a23af9e9e93f4e29545670aa1289d5 |
| scripts/arc_probe_v227.slurm | c06830e0793f5bd0394a839eadabcbfbb7beb363433eee5662ecb262aea9f497 |
| scripts/arc_smoke_v227.slurm | 679b90ff0ced988ccc1c40b6740ed79d4f6d92c223ecba881b49fe754480385f |
| scripts/arc_test_v227.slurm | 81de388b93e0fc8f197aaacdc75890ba8f24b7e22a5e6bcfe015aeec25054e28 |
| scripts/build_cache_cptac_v227.py | 4453cf546f5a26b0630bcdbc73849ce1389bdc053239621e316ee146d19f9dd0 |
| scripts/build_cache_v227.py | 5c3602c72a6876190545c975065f8a22fe7e148e004d5c90da8820c9854c8f98 |
| scripts/compute_v227.py | 372aa1cdabe49398e6f97f766834a5ea2f41a10696a2e4a76e9c1707557c9ac0 |
| scripts/cptac_recount_v227.py | 06f77780769edbdcba0b1b8c66e62832de8c82273c1724eed1a7b1e26e1e3a6d |
| scripts/fit_v227.py | 08a97b2e440c5572f3d5e82684598bfaebab11576b3f04f42f42f7eda1ad9655 |
| scripts/folds_v227.py | 6793cddcfa08d3037685687a8319b598034d6d030924edc0cb107689e8ee5afa |
| scripts/freeze_v227.py | 443dd25630ed23433da3042da4af69172764d1fc460bfc4969ec67bb83ed9f73 |
| scripts/hash_v227.sh | 2228ab8fa96dd403f3c3c7ba911f4279a56fb216dbc34a5879e527f1988a6a44 |
| scripts/k6_v227.py | 21ad0f499e9e3c0a98bbae95026ea125c9a9e7709d7106fd2c6621293faec69e |
| scripts/labels_v227.py | 9c1d30b303e2b6556914a445392cf527ca40cb9927e6b22869d72f6e7667ebf2 |
| scripts/launch_pilot_v227.sh | 030e0067c946ef9babc8127fcd8e46ebb06434c8726cc5834c35220202b44157 |
| scripts/perms_v227.py | 6062b2ecb766a7251ee186ca0bc9a6e893190fefa9b547601ba527c422aad3f2 |
| scripts/planted_v227.py | 6b6b6441a6bba8d4b868c613b383c767610608708cdd83733ae97ffc1ae03b24 |
| scripts/power_k1_v227.py | 656aecf2976437b6d7f1b15f97acecf50003884a4ec0a639031664620bbcd894 |
| scripts/power_v227_plan.py | 30c64aaf0c82d32168b32891e51af9fbcfde2449e491a6335ba65da016d00c05 |
| scripts/probe_gpu_v227.py | 836b21c838dc996ab7c12477beefee8fd013bc45d34a2a55168f823ab109d1eb |
| scripts/probe_v227.py | 8133433f359d00099408480caf24007721e96681d86afebf4d7a8c986be1456d |
| scripts/score_pilot_v227.py | 49b0b8f59c592008dd99effb3ab1a9df251f7439f5bc3532f5488200033f7b6d |
| scripts/score_v227.py | 16457ef274b6aae46a2699cd6fb8b63538472536a485d589368e3f837a362f2c |
| scripts/scorelib_v227.py | bd542c80f25e5f0d08454752f1aa8aba5fff9380ad0569f10d898e2f1557f0d8 |
| scripts/test_v227.py | 22cca8d79b6bad1f268ce675a8b61fcd09e86b157c4e01e6ce62010d64ed85ff |
| scripts/v227_lib.py | 9b639603aca9a2e577ed5ad5b43bac1ecc3ad1ba6e4301c6ffac33eb11dbf048 |

Repo commit before this freeze: .

## 3. Data hashes

- Raw and cache hashes: docs/v227/SHA256SUMS_v227.txt and the cache manifests below.
- docs/v227/SHA256SUMS_v227.txt: 5e0aa6b68a900d6341c7cd7b0e84da94d15103a18dd12d7ce4e3e30977020ae8
- docs/v227/cache_manifest_v227.json: ecb065e9a2c6d35011ad67d9362bb3da6aa34e8743e912357e2cdcba1d02b0aa
- docs/v227/cptac_cache_manifest_v227.json: 2ff8a759547f882a3eb9b7fd2a459b2935b0365cab5e26b49893ce707f13fa47
- docs/v227/patients_v227.json: 894c4aa0438bdd3ed56fb6efef3a73e48bb04223c4d515f1891e48ed8bc890b6
- docs/v227/tasklist_v227.json: 262201e5b0acef08a030c6c953d004107b95b08faa18344e5209a5725ebaca68
- docs/v227/counts_v227.json: e49c88c2bbd83fe55e43d049bc71799827718f58adc8f5a7693f3266eed179a3
- docs/v227/cptac_recount_v227.json: ec188493531c7910d4cc0ca5a96f140a239d81bebfcad26cb49758305e1dff30
- docs/v227/fold_hashes_v227.json: 9938059d00cec2e34daeb389dbf25f33c75501f1b6aa2d254af9f407dba7e26d
- docs/v227/planted_tcga_v227.json: f99d853dc216f3b945ee842463601c182914e7fa881e65e990a9561d3e0cbf24
- docs/v227/planted_cptac_v227.json: d4752b6c409e4984b02bfa464f80708e3050c8341760b085e4df049f73d76904
- docs/v227/permutation_hashes_v227.json: 72d2122bfdd6d1e490acccab83dfb382b62d3b90882992266dc1fe4be5b4a029
- docs/v227/k6_tcga_v227.json: 08aa74359031b07104473f1e7cf2ddccd03604ed1c0b42ba166574354634e90e
- docs/v227/k6_cptac_v227.json: e01c75d029c1e0c7cb9dbe17b201124ef96145e6a2f597e4d6ff4b90fb458b43
- docs/v227/compute_v227.json: 661e7f3aa6eb13485e56aa96c8c62d9aff556392add95f8929c460b81244cfc7
- data/processed/v227/planted_tcga.npz: 3009cee6c684f94823038f4a55a80b375dae243eb294f3380d6b6d76d085d9e1
- data/processed/v227/planted_cptac.npz: 5618270b596a48e1b11293cb1410b2fed2ab314ab82b4df0a8382c34350341c9
- data/processed/v227/permutations_v227.npz: 3b8277f4a1374625db83964323e824c3b7b6918c26de0ad9574f65f731f6ea2d
- Smallest class count in any subsample (all fold files): 9. Fold and order files: 257 files, hashes in fold_hashes_v227.json.
- Planted labels: 214 TCGA labels (single-cancer ridge penalties and R2 in planted_tcga_v227.json, key ridge.single_cancer_ridge) and 18 CPTAC labels. One y hash per label inside the two JSON files.

## 4. Task list (17 labels, 114 cells in 21 cancer types)

| Label | Patients | Positive | Share | Cells |
|---|---|---|---|---|
| TP53_mut | 5377 | 1948 | 0.362 | 14 |
| PIK3CA_mut | 5377 | 756 | 0.141 | 9 |
| CDKN2A_del | 5470 | 588 | 0.107 | 11 |
| KRAS_mut | 5377 | 423 | 0.079 | 6 |
| PTEN_mut | 5377 | 402 | 0.075 | 3 |
| MYC_amp | 5470 | 383 | 0.070 | 7 |
| ARID1A_mut | 5377 | 470 | 0.087 | 6 |
| KMT2D_mut | 5377 | 540 | 0.100 | 8 |
| CCND1_amp | 5470 | 326 | 0.060 | 6 |
| KMT2C_mut | 5377 | 474 | 0.088 | 8 |
| NF1_mut | 5377 | 293 | 0.054 | 6 |
| FAT1_mut | 5377 | 356 | 0.066 | 7 |
| APC_mut | 5377 | 413 | 0.077 | 4 |
| FBXW7_mut | 5377 | 236 | 0.044 | 6 |
| ATRX_mut | 5377 | 390 | 0.073 | 4 |
| SOX2_amp | 5470 | 261 | 0.048 | 5 |
| BRAF_mut | 5377 | 381 | 0.071 | 4 |

## 5. Compute (measured)

{
 "pilot_total_h": {
  "cpu": 24.6,
  "xgb": 21.8
 },
 "main_total_h": {
  "cpu": 87.3,
  "xgb": 74.8
 },
 "full_total_h": {
  "cpu": 111.9,
  "xgb": 96.6
 },
 "topup_k1_h": {
  "cpu": 18.4,
  "xgb": 15.8
 },
 "tabpfn_S10": {
  "seconds": 159.4,
  "torch_peak_alloc_gb": 11.8,
  "nvidia_smi_peak_mib": 16889,
  "labels": 91,
  "folds": 3,
  "gpu_hours": 12.1
 },
 "gpu_full_with_tabpfn_h": 108.7,
 "gpu_topup_total_h": 124.5,
 "gpu_missing": [],
 "K5_cpu_fires": false,
 "K5_gpu_fires": false
}

"xgb" is the measured A30 seconds of one fold with one worker on the card. CPU is node-hours of one 16-core job.

## 6. Pilot launch (not submitted by this file)

See the final report of the implementer for the exact commands. Order: p1, p2s, p2p, p3s, p3p on tinkercliffs CPU (16 cores, one process per job with 16 inner workers), the matching --xgb runs on falcon A30, then `python3 scripts/score_pilot_v227.py`.
