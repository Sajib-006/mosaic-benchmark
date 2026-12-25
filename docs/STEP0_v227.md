# Step 0 of v227 (readability frontier)

Plan: docs/PREREG_v227.md at commit 876b056. Checklist: docs/STEP0_CHECKLIST_v227.md. Ledger rows E87 and E100 to E102.
Written 2026-12-16. Step 0 read labels, sample ids and counts only. No model was fit on a real label. The only fits were the timing probe and the
checks on planted labels (K6).

## Verdicts

| Rule | Result |
|---|---|
| K0 (counts) | Does not fire. 17 labels, 114 cells, 21 cancer types, 7 cancers with 300 or more patients. The main share rule (4 to 96 percent) was enough, so fallback B was not used |
| K5 (compute), CPU | Does not fire. Pilot about 25 CPU node-hours (cap 110). Full study about 112 (cap 460) |
| K5 (compute), GPU | Not settled. XGB rows were timed on CPU only (no GPU in this step). As an upper bound, all XGB rows on CPU cost about 40 hours for the pilot (cap 80) and 211 for the full study (cap 340). The A30 time is still to measure |
| K6 (planted part must be layer-only) | **Fires for the TCGA planted labels.** The mean out-of-fold R2 is -0.048 (below 0.10), but the largest value is 0.260 (above 0.20). Two single-cancer labels pass 0.20 (BRCA 0.260, BLCA 0.201). Thirteen of 198 pass 0.10. CPTAC passes (mean -0.084, largest -0.018) |

By the checklist, K6 means: stop before Freeze 1 and report. The planting rule was not changed. See section 8 for the cause and the options.

Repo state: commit 876b056 when step 0 started. The Deepmed2 repo has unrelated uncommitted edits from other projects. They were left alone.
Where things ran: files and labels on Deepmed2. Caches, planted labels, K6, folds, tests and the timing probe on ARC (tinkercliffs, 16 cores per job).
Total step 0 compute was about 5 node-hours of 16-core jobs (rough), under the 10 hour budget. No GPU.

## 1. Files and hashes

All hashes are in docs/v227/SHA256SUMS_v227.txt. Raw output is in docs/v227/hashes_deepmed2_v227.txt and hashes_arc_v227.txt.
(The Deepmed2 file lists the new copy-number file while it was still downloading. Ignore that line. The right hash is in SHA256SUMS_v227.txt.)

- mRNA, miRNA, RPPA and MC3 MAF match the stored values on both servers.
- The methylation table (14,176,577,895 bytes) has the same sha256 on both servers: f7561ba9b9f9d2ef7abc4f2dcc4f13304ef5b76659dc9809db81dac2dd32d9f1.
- **Copy number.** The old Deepmed2 file was cut off in the middle of a row (569,424,512 bytes, md5 a534aa34...). It was downloaded again from the GDC
  (file 7d64377f-...) to data/raw/v227/ on Deepmed2. The new file has 588,903,032 bytes and md5 6d983890c5693a556621142eead3d3bb, the GDC value.
  Its sha256 is 2385dbf568458ae943c51b6f29b1e933ebb5b83acb03e783cb89ccaf241abfb1. The old file must not be used.
- ARC now has the MC3 MAF, the copy-number file and the sample whitelist, all downloaded from the GDC and checked by md5 (the MAF sha256 also matches). Labels were built on Deepmed2 and the label files were copied to ARC.
- CPTAC: the 10 caches in data/processed/v225 on ARC match the hashes in docs/FREEZE_v225_pilot.md section 3. docs/v225/tasklist_v225.json has sha256 4088d832ec9e7bb80ff9daff816cf572cd9ca22cc9eac3ebfc01201591b3b002, as expected.

## 2. Patient set

Rule: sample type 01, one sample per patient, not marked Do_not_use, all four layers, cancer type with at least 30 such patients.
Header counts match the plan: mRNA 9,702, miRNA 9,554, methylation 8,281, RPPA 7,480 patients, and 5,773 with all four layers.

| Step | Patients |
|---|---|
| All four layers | 5,773 |
| After the whitelist (157 patients had a sample marked Do_not_use) | 5,616 |
| After dropping 19 patients with no cancer type in the clinical table | 5,597 |
| After the 30-patient rule (uveal melanoma 12 and ovary 9 leave) | **5,576 in 29 cancer types** |

The plan said 5,752 (header count only). The gap of 176 is 157 whitelist drops and 19 with no cancer type, minus nothing else. Per cancer type, the plan and the new count:
BRCA 623/610, LGG 424/418, THCA 370/363, PRAD 347/342, BLCA 338/327, UCEC 328/320, LUAD 316/305, STAD 290/275, KIRC 285/275, LUSC 250/247, COAD 242/224,
SARC 217/211, KIRP 208/207, HNSC 210/198, LIHC 174/170, CESC 170/162, ESCA 123/121, TGCT 118/104, PAAD 115/101, THYM 87/87, SKCM 85/85, PCPG 79/77,
READ 73/70, MESO 63/61, KICH 62/62, UCS 47/46, ACC 45/45, DLBC 33/33, CHOL 30/30.

Cancers with 300 or more patients: BRCA 610, LGG 418, THCA 363, PRAD 342, BLCA 327, UCEC 320, LUAD 305. That is 7. K0 needs 6.
L1 duplicate check (per-gene z-scored mRNA inside each cancer type, row correlation above 0.98): 0 pairs. (A first run had a bug and reported 610 pairs. It did not
standardize each patient row. It was fixed and rerun. The first log is logs/v227_labels_run1_l1bug.log.)
File: docs/v227/patients_v227.json, sha256 894c4aa0438bdd3ed56fb6efef3a73e48bb04223c4d515f1891e48ed8bc890b6.

## 3. Real labels and cells

Script: scripts/labels_v227.py. Counts only, plus the tissue-source-site model of L11. Details in docs/v227/counts_v227.json.

Seventeen labels pass rules 1 to 5, in list order: TP53 mut, PIK3CA mut, CDKN2A del, KRAS mut, PTEN mut, MYC amp, ARID1A mut, KMT2D mut, CCND1 amp, KMT2C mut,
NF1 mut, FAT1 mut, APC mut, FBXW7 mut, ATRX mut, SOX2 amp, BRAF mut. Thirteen others fail (fewer than 3 cancer types with cells, or share below 4 percent).

| Label | Patients | Positive | Share | Cells |
|---|---|---|---|---|
| TP53 mut | 5,377 | 1,948 | 0.362 | 14 |
| PIK3CA mut | 5,377 | 756 | 0.141 | 9 |
| CDKN2A del | 5,470 | 588 | 0.107 | 11 |
| KRAS mut | 5,377 | 423 | 0.079 | 6 |
| PTEN mut | 5,377 | 402 | 0.075 | 3 |
| MYC amp | 5,470 | 383 | 0.070 | 7 |
| ARID1A mut | 5,377 | 470 | 0.087 | 6 |
| KMT2D mut | 5,377 | 540 | 0.100 | 8 |
| CCND1 amp | 5,470 | 326 | 0.060 | 6 |
| KMT2C mut | 5,377 | 474 | 0.088 | 8 |
| NF1 mut | 5,377 | 293 | 0.054 | 6 |
| FAT1 mut | 5,377 | 356 | 0.066 | 7 |
| APC mut | 5,377 | 413 | 0.077 | 4 |
| FBXW7 mut | 5,377 | 236 | 0.044 | 6 |
| ATRX mut | 5,377 | 390 | 0.073 | 4 |
| SOX2 amp | 5,470 | 261 | 0.048 | 5 |
| BRAF mut | 5,377 | 381 | 0.071 | 4 |

The cells per cancer type are in the task list (docs/v227/tasklist_v227.json, one sha256 per label file in docs/v227/labels). Total 114 cells in 21 cancer types.
Cells per cancer type: UCEC 14, BLCA 12, COAD 11, STAD 11, BRCA 10, LUAD 10, LUSC 10, HNSC 7, LGG 5, CESC 5, ESCA 4, PAAD 3, SARC 3, PRAD 2, and one each in KICH, LIHC, MESO, READ, UCS, SKCM, THCA.
Nine cancer types hold only one cell, so those clusters are single cells in the CR2 test.

- **K0 does not fire** (17 of 12 labels needed, 114 of 50 cells, 21 of 12 cancer types, 7 of 6 cancers with 300 patients).
- Sensitivity: with MC3 calls kept only where the FILTER column is PASS (or wga), the result is 17 labels and 112 cells. No label changes.
- **Pilot labels** (the first 8 that pass): TP53 mut, PIK3CA mut, CDKN2A del, KRAS mut, PTEN mut, MYC amp, ARID1A mut, KMT2D mut.
- **L12.** 49 of 114 cells have a label gene with its own RPPA antibody. The map of gene to antibody prefix is in scripts/labels_v227.py and the antibody names are in counts_v227.json.
- **L11.** Ten cells have balanced accuracy of 0.60 or more from tissue source site alone (5 folds): TP53 in LIHC, CDKN2A del in ESCA, KRAS in UCEC, KMT2D in LUSC, CCND1 in ESCA, KMT2C in LUSC, FBXW7 in BLCA, ATRX in UCEC, SOX2 in ESCA, BRAF in THCA. They are marked in counts_v227.json for S14.
- **CPTAC recount** (scripts/cptac_recount_v227.py, docs/v227/cptac_recount_v227.json): 6 events pass (TP53, KRAS, PIK3CA, PTEN, CDKN2A mut, MYC amp), 17 cells in 8 cohorts. The S13 verdict word needs 15 cells in 6 cohorts, which is met by count.

## 4. Folds and subsample orders

Script: scripts/folds_v227.py. 257 hashed files, listed in docs/v227/fold_hashes_v227.json.
- Pooled arms: StratifiedKFold, 5 folds, seed 2026, by cancer type (one fold file for all labels). Single-cancer arm: by label.
- Orders: stratified by cancer type and class, nested, seed 2026 + label index + 1,000 times draw. Real labels have 3 draws. Planted labels 1 draw.
- Checks: every subsample lies inside its training fold, test rows never enter, and the sizes are nested.
- **Smallest class count in any subsample: 9** (FBXW7 mut at 250 patients). The floor is 8, so it holds. Next smallest: NF1 10, SOX2 10, MYC 12, CCND1 13.

## 5. Caches

- Pooled TCGA cache on ARC, data/processed/v227: mRNA 20,531, methylation 396,065, miRNA 743, RPPA 198 features, 5,576 patients, float32 .npy files. Sizes and sha256 in docs/v227/cache_manifest_v227.json. The methylation file has 8,833,833,888 bytes.
- Memory. The timing probe peaked at 15 GB at 4,000 training patients. Any 64 GB CPU node is enough. The 120 GB request was more than needed.
- Pooled CPTAC cache: 1,023 patients, mRNA 60,669, proteome 15,094, phosphoproteome 126,662 features (union over cohorts, NaN where a cohort lacks the feature), with a cohort column. Manifest: docs/v227/cptac_cache_manifest_v227.json.

## 6. Code and unit tests

New files end in _v227: v227_lib.py (started from v225_lib.py), test_v227.py, labels_v227.py, folds_v227.py, planted_v227.py, k6_v227.py, perms_v227.py, probe_v227.py, compute_v227.py,
power_k1_v227.py, build_cache_v227.py, build_cache_cptac_v227.py, cptac_recount_v227.py, and the Slurm files. Code hashes are at the end of this file.

All 15 tests pass (run on ARC, synthetic data): test rows do not change the fit; the prefilter uses training rows only; the mRNA head of LE equals MRNA to 1e-12;
a subsample lies inside its training fold and sizes are nested; the cancer-type block passes through both the head and the concat selector; planting leaves every feature hash unchanged;
z_R is uncorrelated with z_M inside each cancer (about 1e-17); the positive share is 30 percent in every cancer; at u = 0 the layer-only direction has no weight; shuffled layers keep mRNA, labels and cancer type in place;
a zero score becomes 0.01; the INT pick and its tie rule; TOST equals the v222 function; the chance value c(p, q) equals a simulated blind caller; the slope and the CR2 standard error on a toy table.

Not written yet: the fit script (fit_v227.py), score_pilot_v227.py and score_v227.py. The lead's rule that only the two score scripts compute a score therefore has no script to check yet. The oracle row fits (balanced logistic regression on the true directions) are not written either. These come before Freeze 1.

## 7. Planted labels

Script: scripts/planted_v227.py. R is the layer minus its ridge prediction from 5,000 genes, out of fold, 5 folds, seed 2027.
Out-of-fold R2 of the ridge, mean over features: methylation 0.357, miRNA 0.293, RPPA 0.203 (TCGA); proteome 0.216, phosphoproteome 0.137 (CPTAC). The penalty was 10,000 in every case.
Labels: 214 in TCGA (26 pooled, 6 extra kind, 182 single-cancer) and 18 in CPTAC. The positive share is 29.5 to 31.1 percent inside every cancer type or cohort. Hashes: docs/v227/planted_tcga_v227.json and planted_cptac_v227.json (one y hash per label).
(The label arrays are in data/processed/v227/planted_*.npz on ARC. They are not in git.)

## 8. K6 result

Script: scripts/k6_v227.py. For each planted z_R with u above 0, XGB (200 trees, depth 4, learning rate 0.1, 64 bins) predicts z_R from the 5,000 genes, 5 folds. No real label is used.
Pooled arm folds are by cancer type. Single-cancer folds are plain 5-fold.

| Group | Labels | Mean R2 | Largest R2 |
|---|---|---|---|
| Pooled, methylation dense | 4 | 0.034 | 0.071 |
| Pooled, methylation sparse | 4 | -0.017 | -0.012 |
| Pooled, miRNA dense | 4 | 0.023 | 0.147 |
| Pooled, miRNA sparse | 4 | -0.031 | 0.035 |
| Pooled, RPPA dense | 4 | -0.087 | -0.077 |
| Pooled, RPPA sparse | 4 | -0.098 | -0.090 |
| Pooled extra kind (3 layers) | 6 | -0.005 to -0.069 | -0.004 |
| Single cancer, methylation dense | 28 | 0.060 | **0.260** |
| Single cancer, methylation sparse | 28 | -0.029 | 0.154 |
| Single cancer, miRNA dense | 28 | -0.084 | 0.024 |
| Single cancer, miRNA sparse | 28 | -0.045 | 0.046 |
| Single cancer, RPPA dense | 28 | -0.092 | 0.084 |
| Single cancer, RPPA sparse | 28 | -0.115 | 0.024 |
| All TCGA | 198 | **-0.048** | **0.260** |
| CPTAC (all groups) | 16 | -0.084 | -0.018 |

The mean rule (above 0.10) does not fire. The largest-value rule (above 0.20) fires on two labels: single__BRCA__meth_u050_dense_d1 (0.260) and single__BLCA__meth_u050_dense_d2 (0.201).
**K6 fires.** The planting rule was not changed.

Likely cause (not tested): in the single-cancer arm, the ridge that makes R was fit once on all 5,576 patients. Inside one cancer type, part of the methylation signal that
tracks gene expression is still left in R, and the top 10 principal components of R inside that cancer pick it up. XGB can see it in the 5,000 genes. Methylation dense is the group with the highest ridge R2 (0.357), which fits this reading.
Options for the lead, none applied: (a) refit the ridge inside each cancer type for the single-cancer arm; (b) drop single-cancer methylation dense labels; (c) raise the bar to a mean-only rule (needs a plan change before Freeze 1).

## 9. Power

scripts/power_v227_plan.py runs and prints the tables of plan section 7.4. scripts/power_k1_v227.py is the K1 power function with the real cell counts per cancer type. Checked against the planning script on the plan's cell structure (70 cells in 14 cancer types, and 50 in 12): tie at 4,000 (SD 0.093 and 0.03) 0.94 against 0.92 and 0.84 against 0.82; v225 SDs 0.28 against 0.23 and 0.17 against 0.16; flat pair B 0.81 against 0.80 and 0.61 against 0.61.
With the real 114 cells in 21 cancer types: tie at 4,000 with SD 0.055 and 0.0: 1.00; with 0.093 and 0.03: 0.98; with the v225 pair A SDs (0.110 and 0.078): 0.36; flat slope, pair A: 1.00; pair B: 0.96.
These use the stored SDs. K1 itself is read in the pilot.

## 10. Timing probe

One outer fold, one planted u = 0 label, all rows, 16 cores per job on tinkercliffs. Raw files: docs/v227/timing/*.json. Compute totals: docs/v227/compute_v227.json (script compute_v227.py).
The nodes were shared with other jobs, not exclusive. Times may be slightly high. XGB was timed on CPU, because no GPU was allowed.

Seconds for CPU rows (all rows except XGB), and for the XGB rows on CPU:

| Arm and size | CPU rows | XGB rows on CPU |
|---|---|---|
| Pooled TCGA 250 | 56 | 68 |
| Pooled TCGA 500 | 104 | 326 |
| Pooled TCGA 1,000 | 149 | 388 |
| Pooled TCGA 2,000 | 312 | 511 |
| Pooled TCGA 4,000 | 521 | 1,021 |
| Single cancer (BRCA) 100 | 42 | 13 |
| Single cancer (BRCA) 240 | 50 | 64 |
| Pooled CPTAC 100 | 47 | 17 |
| Pooled CPTAC 300 | 53 | 105 |
| Pooled CPTAC 800 | 126 | 409 |

The plan guessed 95, 270, 480, 920 and 1,800 CPU seconds at 250 to 4,000. The measured values are about 2 to 3.5 times lower.

Section 17 redone (node-hours of one 16-core job):

| Block | CPU | XGB rows on CPU (upper bound for GPU-hours) |
|---|---|---|
| Pilot P1 | 10.3 | 21.5 |
| Pilot P2 single | 7.1 | 6.0 |
| Pilot P2 pooled | 4.5 | 8.5 |
| Pilot P3 | 2.7 | 3.8 |
| **Pilot total** | **24.6 (cap 110)** | **39.7 (cap 80)** |
| Real labels pooled TCGA (17 labels), less P1 | 34.3 | 82.4 |
| Planted pooled TCGA, less P2 | 20.2 | 41.7 |
| Planted extra kind | 5.7 | 11.6 |
| Planted single cancer, less P2 | 16.0 | 13.5 |
| Pooled CPTAC | 7.9 | 17.9 |
| M4, oracle, scoring | 3.1 | 4.5 |
| **Main total** | **87.3** | **171.5** |
| **Full study** | **111.9 (cap 460)** | **211.2 (cap 340)** |
| K1 top-up if used | 18.4 | 46.2 |

K5 on CPU does not fire, even with the top-up (about 130). K5 on GPU cannot be settled until the A30 is timed. The XGB column assumes the A30 is no slower than the 16-core CPU run, which is likely but not shown.
The TabPFN-Wide fit at 240 patients and its GPU memory were not run (no GPU). The trim list was not needed.

## 11. Shuffle seeds for the pilot

Script: scripts/perms_v227.py. docs/v227/permutation_hashes_v227.json, array file data/processed/v227/permutations_v227.npz on ARC.
- P1: layer permutations inside cancer type for the 8 pilot labels, seed 2026 + label index (8 hashes).
- P3: 5 label permutations per big cancer for the u = 0 methylation label of the single-cancer arm (35 hashes, seed 2026 + 100 x cancer index + k), and 3 permutations of the first real label (TP53 mut) for the pooled arm (seed 2026 + 500 + k).

## 12. Literature check

Search of PubMed and the web on 2026-12-15 and 2026-12-16. Question: is there a study of how much layer-specific signal multi-omic fusion needs before it beats gene expression alone, against training sample size?
**No close study was found.** None of the papers below varies training size together with a planted or known share of layer-only signal.

1. Crawford 2022, Widespread redundancy in -omics profiles of cancer mutation states, PMID 35761387. Same data. Finds that expression predicts mutation state best and that fusion adds little. No sample size axis and no planted signal. Closest in spirit.
2. Leng 2022, A benchmark study of deep learning-based multi-omics data fusion methods for cancer, PMID 35945544. Compares 16 fusion methods, including simulated data. No sample size axis and no layer-specific share.
3. Rappoport 2018, Multi-omic and multi-view clustering algorithms: review and cancer benchmark, PMID 30295871. Single against multi-omics clustering on TCGA. Clustering, no sample size axis.
4. Fang 2018, Bayesian integrative model for multi-omics data with missingness, PMID 30184058. Simulation shows that when integration helps depends on sample size, but it is about missing samples, not layer-specific signal.
5. Ahmad 2026, Graph-based multi-omics integration improves subtype recovery and survival prediction over classical integration strategies in TCGA-BRCA (preprint 2603.00212, no PubMed id). One cohort of 644 patients. The gain over RNA alone was small, and the authors say larger samples may be needed. They did not vary size.
6. Paudel 2026, Benchmarking machine learning models for multi-omics-based breast cancer prediction (preprint 2607.16250, no PubMed id). Fixed cross-validation, no training size axis.
7. A simulator with user-defined signal structure (SUMO, PMC12630132). Found by search. The page could not be opened, so authors and details are not checked. It sets signal structure but, as described in the search result, has no training size curve. Not added to the references.

Entries 1 to 6 were added to the references of docs/PREREG_v227.md. No venue name is written there.

## 13. Deviations and open readings

Please confirm these before Freeze 1.
1. **Whitelist reading.** A sample is dropped if any aliquot of that sample (first 15 characters) is marked Do_not_use. The plan did not say which aliquot rows count. 157 patients dropped.
2. **Sample ids.** Xena ids have 15 characters (no vial letter), so "first vial by sorted barcode" never picks between samples. At most one type 01 sample per patient exists in each table.
3. **Call sets.** A patient is wild type for a mutation label only if it is in the MC3 MAF (9,718 patients with a type 01 tumor). For copy number the call set is the patients in the thresholded table (10,155). All MC3 rows are used (no FILTER column rule), as in v222. The PASS-only count is given above.
4. **Prefilter.** Columns are ranked by variance with missing values set to the training mean, then the kept columns are median-filled. The plan says median fill before ranking. The exact median of 396,000 methylation columns takes too long per fit.
5. **u = 0 labels.** The plan says the oracle gets a random layer-only direction at u = 0 but not which layer. Draw 0 uses methylation (proteome in CPTAC) and draw 1 uses RPPA (phosphoproteome in CPTAC).
6. **Extra kind.** "Dense with a different direction in each cancer" is built as a different random mix of the same 10 principal components of R in each cancer type.
7. **Ridge grid.** The first grid ended at 10,000, which was also the best value. It was extended to 1,000,000. The best penalty is still 10,000 (now inside the grid).
8. **K6 learner.** The plan names XGB on the 5,000 genes and does not fix the settings. See section 8.
9. **CPTAC recount** uses only the tasks of the frozen v225 task list (all classes at least 20), not a rebuild from the BCM tables.
10. **Timing** was done on shared nodes and on CPU for XGB.
11. **Compute totals** subtract the pilot fits that the plan keeps (P1 mRNA-only rows and all P2 planted fits). The mRNA-only part of P1 is taken as the M group.
12. The old Deepmed2 copy-number file (cut off) was left in place and not deleted. It should be removed or renamed before any label build reads it.

## 14. Still to do before Freeze 1

- Decide the K6 rule (section 8).
- Time the XGB rows and one TabPFN-Wide fit on the A30. Run the gpu-queue-pick check first and log it in logs/gpu_queue_checks.md.
- Write fit_v227.py, score_pilot_v227.py, score_v227.py and the oracle row code, with tests.
- Then write docs/FREEZE_v227_pilot.md and its hash file (ledger row E88).

## Code hashes (sha256)

    5d949d05cde331f605698f3685b4f9ab76ca06c76511180f154656dea4c4475b  arc_cache_v227.slurm
    629b824df3b9e798e3018e3dcfff96057146c4a0a06d97bb568fb81c45641816  arc_dl_v227.sh
    81bfdaf8793ab3c47f4f36840ac3dc239700017fa7f89554b31fa387e8c72c45  arc_planted_v227.slurm
    c06830e0793f5bd0394a839eadabcbfbb7beb363433eee5662ecb262aea9f497  arc_probe_v227.slurm
    4453cf546f5a26b0630bcdbc73849ce1389bdc053239621e316ee146d19f9dd0  build_cache_cptac_v227.py
    5c3602c72a6876190545c975065f8a22fe7e148e004d5c90da8820c9854c8f98  build_cache_v227.py
    d8b28ad85bfc32765cb53dc4e199d3ade7224ce39cce18f68e5f95f01be4b577  compute_v227.py
    06f77780769edbdcba0b1b8c66e62832de8c82273c1724eed1a7b1e26e1e3a6d  cptac_recount_v227.py
    6793cddcfa08d3037685687a8319b598034d6d030924edc0cb107689e8ee5afa  folds_v227.py
    2228ab8fa96dd403f3c3c7ba911f4279a56fb216dbc34a5879e527f1988a6a44  hash_v227.sh
    21ad0f499e9e3c0a98bbae95026ea125c9a9e7709d7106fd2c6621293faec69e  k6_v227.py
    9c1d30b303e2b6556914a445392cf527ca40cb9927e6b22869d72f6e7667ebf2  labels_v227.py
    6062b2ecb766a7251ee186ca0bc9a6e893190fefa9b547601ba527c422aad3f2  perms_v227.py
    472f237b106c6511ce24beb5cbe492d528919c4d38520f96be01b2099ebcd35b  planted_v227.py
    656aecf2976437b6d7f1b15f97acecf50003884a4ec0a639031664620bbcd894  power_k1_v227.py
    30c64aaf0c82d32168b32891e51af9fbcfde2449e491a6335ba65da016d00c05  power_v227_plan.py
    8133433f359d00099408480caf24007721e96681d86afebf4d7a8c986be1456d  probe_v227.py
    633e8710630c495ca27502e5a9f71aeef3a1a02e13c6f558f69538a72801b9f4  test_v227.py
    6d98c0aaf286885f98b6246fa370e5250d72c45a33a00dda3a50868d5730b6a3  v227_lib.py
