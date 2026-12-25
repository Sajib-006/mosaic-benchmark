# Pre-registration v227: readability frontier of fusion against gene expression across cohort sizes

Status: plan, 2026-12-13. Planner only. No model was fit and no job was submitted. No label and no omic value was read.
Short name: readability frontier.

Purpose. The paper says that gene expression alone ties multi-omic fusion (docs/STORY_LOCK_v224.md, claims C1 to C4). The
v225 pilot and the v226 audit showed a gap in that story. At about 100 patients the models could not read layer-only signal
that a reader with the true directions saw in 0.87 to 1.00 of labels. So a tie can mean two things. The other layers hold
little label signal that expression lacks (biology). Or the cohorts are too small for the models to read it (sample size).
This study measures which one it is. It fixes the test before any score exists.

Read for this file (Deepmed2 copies, commit 1441b78): docs/STORY_LOCK_v224.md, RESULT_v222_outside.md, RESULT_v222_curves.md,
RESULT_v222_runtime.md, PREREG_v225.md, STEP0_v225.md, FREEZE_v225_pilot.md, RESULT_v225_pilot.md, STATUS_v225.md,
AUDIT_v226_stack_oracle.md, EXPERIMENT_LEDGER.md (rows E45 to E85), docs/v225/pilot_scores_v225.json, docs/v222_scores/curves.json,
docs/v226/t2_shuffle_summary.csv and t4_oracle.csv, figures/v225_pilot/panel_c_planted_per_label.csv and
panel_a_p1_per_task.csv, scripts/power_v222.py and the function list of scripts/v225_lib.py.

Done for this file, with no label and no omic value read:
- Sample ids were read from the header line of the four pan-cancer tables on Deepmed2 to count patients (section 4.2).
- The stored SDs of v222, v225 and v226 were read from the files above (section 7.4).
- A planning power simulation was run on a laptop from those SDs (scripts/power_v227_plan.py, no data).
- File lists on Deepmed2 and on ARC were read to see which files exist (section 4.3).

Not checked for this file (step 0 must check each one and write the answer down):
- Label counts. Every count of labels and cells in this file is a guess from published mutation rates.
- Fit times above 641 patients. Section 17 scales the v222 timings and the timing probe of step 0 replaces them.
- New papers on this question. No literature search was run for this file.

Writing rules: plain words, short sentences, no em dashes, no journal or conference names, no signed point differences (use
ratios, shares kept or two raw values), titles with no question, comma or semicolon.

---

## 0. Short answer

| Item | Choice |
|---|---|
| Question | Is the tie between gene expression alone and fusion set by biology or by cohort size |
| Main data | TCGA PanCancer Atlas, patients with mRNA, methylation, miRNA and RPPA: 5,773 patients by header count |
| Second data | The 10 cohorts of the CPTAC pan-cancer release pooled (mRNA, proteome, phosphoproteome): 1,023 patients |
| Real labels | Pan-cancer driver labels (mutation and copy number), up to 20, taken by a count rule from a fixed list |
| Planted labels | A known share u of the label signal sits only in one non-mRNA layer. u is 0, 0.25, 0.5, 0.75 or 1 |
| Training sizes | Pooled TCGA: 250, 500, 1,000, 2,000 and 4,000 patients. Single cancers: 100 and 240. Pooled CPTAC: 100, 300 and 800 |
| Unit | A cell: one label in one cancer type. The model is trained on the pool and scored inside the cancer type |
| Rows | MRNA, LE, late_stack, ENET, L2C, XGB, INT and the mRNA-only twins ENET_M, L2C_M, XGB_M and INT_M. TabPFN-Wide on a subset |
| Pairs | Pair A: MRNA against LE. Pair B: INT_M against INT. Cancer type is a feature in both arms of every pooled fit |
| H1 estimand | u*: the smallest planted share u at which fusion beats gene expression by 5 percent, per layer and size |
| H2 estimand | The change of the log ratio per doubling of the training size, and the ratio at 4,000 patients |
| Test | Mean over cells, CR2 cluster standard error by cancer type, TOST with the 5 percent margin of v222 |
| Gates | Oracle gate, false detection at u = 0, shuffled-label band set from the null spread, power of at least 0.80 |
| Kill pilot | About 1 week, about 80 CPU node-hours and 60 GPU-hours. No fused row with real layers is fit on a real label |
| Full study | About 365 CPU node-hours (cap 460) and about 270 GPU-hours on falcon A30 (cap 340), pilot included |
| Order | Rules (this file), step 0, Freeze 1, pilot, Freeze 2, fits, one scoring run |

---

## 1. Known numbers from this project and the gap

| Fact | Number | Source |
|---|---|---|
| Outside TCGA the tie holds | MRNA / LE 1.0114, 90 percent interval 1.0003 to 1.0225, 30 tasks in 7 cohorts | RESULT_v222_outside |
| Inside single cancers the tie holds at half or more of the data | MRNA / LE 1.024, 1.009, 1.014 at 50, 75 and 100 percent. Not settled at 10 and 25 percent (1.031 and 1.026) | RESULT_v222_curves C1 |
| The ratio did not move with size | It fell by 0.0060 per doubling, standard error 0.0033, p 0.106, 18 tasks | curves.json c2 |
| Against the cross-validation pick | MRNA / INT 0.956 at 10 percent and 0.982 at 100 percent. Slope standard error 0.0078 | curves.json c3 |
| The models cannot read protein-only signal at about 100 patients | Detected in 0.13 to 0.33 of planted labels at u of 0.5 and 0.75 | RESULT_v225_pilot K2 |
| A reader with the true directions can | Detected in 0.87 to 1.00 at u of 0.5 and 0.75, and in 0.00 at u = 0 | AUDIT_v226 section 4 |
| Noise heads cost equal-weight fusion at about 100 patients | MRNA / LE with shuffled layers 1.17. Power of pair A 0.478 | RESULT_v225_pilot K1 |
| Shuffled labels sit below 0.5 | late_stack 0.479, SD 0.018 over shuffles of a 10-cohort mean. A random 50/50 caller is expected at 0.476 | AUDIT_v226 section 2 |

The gap. Every tie in the paper comes from cohorts of 100 to 640 patients. The largest training set so far was one TCGA
cancer. No run has asked how much layer-only signal the models could have seen at a given size, and no run has trained on
thousands of patients. So a reader can say that fusion would win with more patients, and the paper has no answer.

The v224 lock names this as the thing that would lift the paper: a measured reason for the tie.

---

## 2. Changes to the planning idea

The lead's idea is kept. Ten weak points were fixed. Each one is a rule of this file.

1. **Pooled labels are scored inside each cancer type.** A pooled driver label is mostly a cancer-type label (APC marks
   colon). Every layer knows the cancer type, so one pooled score would push every ratio to 1 and make "flat" the likely
   answer for a bad reason. The model is trained on the pool with cancer type as a feature. The score is taken inside each
   cancer type. This also gives units (cells) and clusters (cancer types) for the same CR2 test that v222 used.
2. **Planted labels run in the same pool and at the same sizes as the real labels.** The idea planted only inside single
   cancers. Then u* would stop at about 400 patients and H2 would run to 4,000, and the two could not be laid over each
   other. The pooled arm plants at 250 to 4,000. The single-cancer arm stays for the public cohort sizes.
3. **The single-cancer arm uses cancers with at least 300 patients, not 400.** By header count only 2 cancers have 400
   patients with all four layers (breast 623, lower grade glioma 424). Seven have 300. RPPA is the layer that cuts the count.
4. **A slope alone cannot give the claim.** If fusion is behind at 250 patients and equal at 4,000, the ratio falls with
   size and fusion still never wins. The verdict reads the slope and the ratio at 4,000 together (section 9).
5. **u* has a floor near 0.25.** In v226 the reader with the true directions gained 5.2 percent at u = 0.25 (dense) and
   4.0 percent (sparse). So with a 5 percent margin no model can show u* far below 0.25. The best claim this study can make
   is "less than about a quarter of the signal is layer-only". The file says so before any score.
6. **The planted layer-only part is made truly layer-only.** v225 removed only 50 mRNA components. Here the layer is
   regressed on 5,000 genes, fit out of fold, and a second learner checks that mRNA cannot predict the planted part (K6).
   The planted direction is also made uncorrelated with the mRNA direction (in v226 the mean absolute correlation was 0.125).
7. **The shuffled-label band comes from the null spread.** Each row is compared with the chance value for its own share
   of positive calls, with a band set by the measured SD (K4). The fixed band 0.45 to 0.55 is gone.
8. **Pair A decides and pair B is read next to it if it has power.** In v225 one weak pair killed the plan. Here the
   kill rule on power reads pair A, which is the pair in the paper's title. Pair B gets the same test and its own verdict
   word only if its power is at least 0.80. Else it is descriptive. This is fixed now and not after the pilot.
9. **H1 is tested at one fixed share.** "u* is 0.5 or more" is tested as "at u = 0.5 fusion does not gain 5 percent".
   This is one mean with one interval. An interpolated u* is reported next to it.
10. **The second pair is INT_M against INT.** The idea named MRNA / INT. MRNA is one fixed model and INT may pick among
    five, so that ratio mixes more layers with more model choice (PREREG_v225 section 5.1). Pair B gives both sides the
    same choice. MRNA / INT is kept as a secondary reading (S3).

---

## 3. Hypotheses and the claim for each outcome

Let the gain be log(score of the fused row / score of the mRNA-only row). Let delta = log(1 / 0.95) = 0.0513.
u*(layer, size) is the smallest planted share u at which the mean gain reaches delta.

**H1 (readability).**
- H1a. u* falls as the training size rises. Tested per layer in the pooled TCGA arm.
- H1b. At public cohort sizes (100 and 240 patients of one cancer) u* is 0.5 or more for every layer.

**H2 (real labels).** In the pooled TCGA arm the ratios MRNA / LE and INT_M / INT stay flat from 250 to 4,000 training
patients, and at 4,000 patients gene expression alone still ties fusion.

Either outcome gives a claim:

| Outcome | Claim for the paper |
|---|---|
| H2 flat with a tie at 4,000 and u* reached at 4,000 | The tie comes from biology. At 4,000 patients the models could read a layer-only share of u* and fusion still did not win. So the other layers hold less than that share of driver signal that expression lacks |
| H2 rising and fusion ahead at 4,000 | A sample-size rule. Below about n patients gene expression alone is enough. Above it fusion pays. The planted labels say how much layer-only signal that takes |
| H1a holds | Cohort size limits what fusion can read. The frontier u* by size goes in the paper as a planning tool for new cohorts |
| H1a fails | More patients do not help these models read layer-only signal up to 4,000. The limit is the models, not the cohort size |
| H1b holds | At public cohort sizes a benchmark tie is weak evidence. A layer could hold half of the signal and fusion would still not win |
| H1b fails for a layer | At public sizes the benchmark could see a share of 0.5 in that layer. The published ties already bound the layer-only share below 0.5 |

Both H1 answers and both H2 answers can be written up. Only a failed gate gives no claim (sections 11 and 12).

---

## 4. Data (all public and open access)

### 4.1 Sources and accessions

| Layer or label | File | Accession | Role |
|---|---|---|---|
| mRNA | EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz | TCGA PanCancer Atlas page of the GDC (gdc.cancer.gov/about-data/publications/pancanatlas). Xena copy from tcga-pancan-atlas-hub. sha256 a00532ec86af8c07630c618f10f6277f09c484d0a9c17db5901edf95c7714b38 | 20,531 genes, log2(x + 1) |
| miRNA | pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena.gz | Same page. Xena copy. sha256 9708a1d64be61267373077df5bfcb350757e4cd4291fafe04b97a2b4e8fc45c6 | 743 miRNAs |
| Methylation | pancan_meth450.xena.gz (14,176,577,895 bytes) | pancanatlas.xenahubs.net, jhu-usc.edu_PANCAN_HumanMethylation450.betaValue_whitelisted.tsv.synapse_download_5096262.xena | 450K beta values |
| RPPA | TCGA-RPPA-pancan-clean.txt | GDC file fcbb373e-28d4-4818-92f3-601ede3da5e1. sha256 06246573836865589134bd9424189f81b0d9fb436fcbf5e72024225442c400de | 198 antibodies |
| Mutation labels | mc3.v0.2.8.PUBLIC.maf.gz | GDC file 1c8cfe5f-e52d-41ba-94da-f15ea1337efc. sha256 cb0caa0e3a80a24cc4ccaaacc95c690a4032cc87c8ac78519a5b33f3aa3f6b81 | Non-silent calls, the variant classes of v222 section 5.2 |
| Copy-number labels | all_thresholded.by_genes_whitelisted.tsv | GDC file 7d64377f-2cea-4ee3-917f-8fcfbcd999e7, md5 6d983890c5693a556621142eead3d3bb | 2 is an amplification and -2 is a deletion, as v220 and v222 |
| Sample whitelist | merged_sample_quality_annotations.tsv | GDC file 1a7d7be8-675d-4e60-a105-19d4121bdebf | Drops samples marked Do_not_use |
| Cancer type and clinical | TCGA-CDR-SupplementalTableS1.xlsx | GDC file 1b5f413e-a8d1-4d10-92eb-7c4ae739ed81 | Cancer type per patient |
| CPTAC layers and labels | The BCM set of the PDC pan-cancer release (pdc.cancer.gov/pdc/cptac-pancancer), six zips | Hashes in docs/v225/SHA256SUMS_v225.txt. Caches in data/processed/v225 with the hashes of docs/FREEZE_v225_pilot.md | mRNA, proteome, phosphoproteome, mutation, gistic, clinical |

One tumor sample per patient: sample type 01 (primary solid tumor), first vial by sorted barcode. Cancer types with fewer
than 30 patients with all four layers are left out of the pool.

### 4.2 Patient counts read from the table headers (sample ids only)

| Table | Samples | Patients with a primary tumor sample |
|---|---|---|
| mRNA | 11,069 | 9,702 |
| miRNA | 10,824 | 9,554 |
| Methylation 450K | 9,664 | 8,281 |
| RPPA | 7,790 | 7,480 |
| mRNA and methylation and miRNA | | 8,021 |
| All four layers | | 5,773 |

Patients with all four layers by cancer type: breast 623, lower grade glioma 424, thyroid 370, prostate 347, bladder 338,
uterus 328, lung adenocarcinoma 316, stomach 290, kidney clear cell 285, lung squamous 250, colon 242, sarcoma 217, head and
neck 210, kidney papillary 208, liver 174, cervix 170, esophagus 123, testis 118, pancreas 115, thymoma 87, melanoma 85,
pheochromocytoma 79, rectum 73, mesothelioma 63, kidney chromophobe 62, uterine carcinosarcoma 47, adrenocortical 45,
lymphoma 33, bile duct 30, uveal melanoma 12, ovary 9.

So the pool has 5,752 patients in 29 cancer types after the 30-patient rule (uveal melanoma and ovary drop out). Seven
cancers have 300 or more and 19 have 100 or more. A training fold of 5-fold CV holds about 4,600 patients, so 4,000 fits.

CPTAC: 1,023 patients with all three layers in 10 cohorts (docs/STEP0_v225.md section 3). A training fold of 5-fold CV holds
818, so the sizes are 100, 300 and 800. The idea said 900. That would need 10 folds and twice the fits.

### 4.3 Files that step 0 must check as present

| File | Deepmed2 | ARC | To do |
|---|---|---|---|
| mRNA, miRNA, methylation tables | data/raw/bench_v192/xena | data/raw/bench_v192/xena | Hash on both. The methylation table has no stored sha256 |
| RPPA | data/raw/v223/tcga, md5 matches the GDC | data/raw/v223/tcga | Hash on both |
| MC3 MAF | data/raw/v223/tcga, md5 matches | **missing** (only mc3_nonsilentGene.xena.gz) | Copy to ARC or build labels on Deepmed2 |
| Thresholded copy number | data/raw/v223/tcga, **md5 does not match the GDC** (got a534aa34..., expected 6d983890...) and no .done file | **missing** | Download again and check the md5 before any copy-number label is built |
| Sample whitelist | data/raw/v223/tcga | **missing** | Copy to ARC |
| CDR clinical table | data/raw/v223/tcga | data/raw/v223/tcga | Hash on both |
| CPTAC caches (10 npz) | **missing** (only on ARC) | data/processed/v225 | Check against the v225 freeze hashes |
| CPTAC labels and task list | docs/v225/labels, tasklist_v225.json (sha256 4088d832...) | same | Check the hash |

### 4.4 Left out

- Normal tissue, metastatic samples and blood cancers (no RPPA).
- Labels built from mRNA, methylation, miRNA or protein values (expression subtypes, methylation clusters). They are circular.
- Clinical labels in the primary test. Grade and stage are a descriptive reading (S9).

---

## 5. Design

### 5.1 Three arms

| Arm | Patients | Training sizes and draws | Labels | Layers | Role |
|---|---|---|---|---|---|
| Pooled TCGA | 5,752 in 29 cancer types | 250, 500, 1,000, 2,000, 4,000 with 3, 3, 2, 1, 1 draws for real labels and 1 draw for planted labels | Real and planted | mRNA, methylation, miRNA, RPPA | H2 and H1a |
| Single cancer TCGA | The 7 cancers with 300 or more patients, each alone | 100 and 240, 1 draw | Planted only | Same four | H1b |
| Pooled CPTAC | 1,023 in 10 cohorts | 100, 300, 800 with 2, 1, 1 draws | Real and planted | mRNA, proteome, phosphoproteome | Secondary: the same two questions for the layers after mRNA |

### 5.2 Folds and subsamples

- Outer folds: StratifiedKFold with 5 folds, shuffled, seed 2026. Pooled arms stratify by cancer type, so one fold file serves
  every label. The single-cancer arm stratifies by the label inside each cancer.
- Real labels use all 5 folds, so every patient is called once. Planted labels in the pooled TCGA arm use folds 0, 1 and 2.
- Training subsample: inside each outer training fold the patients are put in one random order per label and draw,
  stratified by cancer type and class. The first n patients are the subsample of size n. So the sizes are nested.
- The test fold is always the full held-out fold. So the scoring noise is the same at every training size.
- Seeds: 2026 plus the label index plus 1,000 times the draw. All fold files and orders are hashed in Freeze 1.

### 5.3 Rows

The rows are the benchmark rows (scripts/run_simple_baselines_v193.py, candidates_v204.py, v225_lib.py) with four blocks.

| Row | Definition | Role |
|---|---|---|
| MRNA | mrna_only_lr. It is the mRNA head of LE (unit test: equal to 1e-12) | Pair A, expression side |
| LE | late_equal: the mean of the four head probabilities (mRNA, methylation, miRNA, RPPA) | Pair A, fused side |
| late_stack, ENET, L2C, XGB | The other multi-omic rows on the four blocks | Members of INT |
| INT | The row among LE, late_stack, ENET, L2C and XGB with the best inner-CV macro-F1, picked inside each training subsample | Pair B, fused side |
| ENET_M, L2C_M, XGB_M | ENET, L2C and XGB on the mRNA block alone | Members of INT_M |
| INT_M | The row among MRNA, ENET_M, L2C_M and XGB_M picked the same way | Pair B, expression side |
| LE3 | The mean of the mRNA, methylation and miRNA head probabilities. No new fit | The paper's own late fusion row (S2) |
| TABPFN_M, TABPFN | TabPFN-Wide on mRNA alone and on the four blocks, with the wrapper and settings of v222 analysis 1 | Subset only (S10) |
| Oracle M, oracle F | Balanced logistic regression on the true mRNA direction, and on the true mRNA and layer-only directions | Gate for planted labels |

- Cancer type: in the pooled arms a one-hot block of cancer type is added to every block of every row and to both oracle
  rows. It is not dropped by the variance filter. The single-cancer arm has no such block.
- Prefilter on the training subsample rows only: median fill and the top 20,000 features by variance per block. An RPPA
  antibody is kept if it is measured in at least 70 percent of the training rows. CPTAC rules as v225 section 5.2.
- Tuning as in the benchmark: 20 settings, inner StratifiedKFold with 3 folds, macro-F1. ENET uses random_state 2026.
- Ties in a pick: the first row in the order written above. The inner score of LE and late_stack is the macro-F1 of the
  inner out-of-fold probabilities, as in the v225 freeze.
- XGB rows run on cuda on falcon A30. Every other row runs on CPU. TabPFN-Wide runs on falcon A30.

### 5.4 Metric

For each row, cell and training size: macro-F1 of the out-of-fold calls of the patients in that cancer type, pooled over
the folds, then the mean over draws. This is s. A score of 0 is set to 0.01. Per cell: y_A = log(s_MRNA / s_LE) and
y_B = log(s_INT_M / s_INT). The gain on planted labels is -y.

---

## 6. Labels

### 6.1 Real labels by a rule fixed before any count is read

Candidate list in order (the union of the v222 and v225 lists plus common pan-cancer drivers): TP53 mut, PIK3CA mut, CDKN2A
del, KRAS mut, PTEN mut, MYC amp, ARID1A mut, KMT2D mut, CCND1 amp, KMT2C mut, NF1 mut, EGFR amp, FAT1 mut, APC mut, ERBB2
amp, RB1 mut, FBXW7 mut, PTEN del, CDKN2A mut, ATRX mut, SOX2 amp, BRAF mut, NFE2L2 mut, CCNE1 amp, SMAD4 mut, CTNNB1 mut,
MDM2 amp, EGFR mut, PIK3R1 mut, RB1 del.

Count rules, applied by script on label counts only:
1. A patient is wild type only if it is in the call set of that data type. Else the patient is left out of that label.
2. A cell (label and cancer type) enters if each class has at least 20 patients in that cancer type.
3. A label enters if it has cells in at least 3 cancer types and its positive share in the pool is 4 to 96 percent.
4. At most 20 labels, taken in the list order. No model score and no count beyond rules 2 and 3 decides.
5. The model for a label is trained on all cancer types. Only its cells are scored.

Planning guess from published mutation rates, not from the files: 14 to 20 labels and 60 to 100 cells in 14 to 18 cancer types.

Fallback B, decided in step 0 from counts only: if fewer than 12 labels pass rule 3, the share rule becomes 2 to 98
percent and the smallest size becomes 500. The slope margin then covers three doublings (0.0171 per doubling).

CPTAC: the same rules on the BCM tables of the v225 release, with the gene events of the frozen v225 task list as
candidates, a positive share of 10 to 90 percent in the pool and cells in at least 2 cohorts. Guess: 5 or 6 events and
about 18 cells.

### 6.2 Planted labels

Only labels are planted. No feature value changes (unit test: feature hashes before and after are equal).

Per arm, on all patients of the arm:
1. Scale every feature inside each cancer type to mean 0 and SD 1.
2. `z_M`: a random unit-length mix of the top 10 principal components of the scaled mRNA matrix (top 5,000 genes by variance).
3. Layer-only matrix `R`: each feature of the layer (top 5,000 by variance for methylation and the two protein layers, all
   for miRNA and RPPA) minus its ridge prediction from the 5,000 genes. The ridge is fit out of fold (5 folds, seed 2027)
   with one penalty picked by out-of-fold R2. The pooled fit serves the single-cancer arm too.
4. `z_R` dense: a random unit-length mix of the top 10 principal components of `R`. `z_R` sparse: the mean of 20 random
   columns of `R`. `z_R` is then made uncorrelated with `z_M` inside each cancer type.
5. Planted label: 1 if sqrt(1 - u) * z_M + sqrt(u) * z_R + e is above its 70th percentile inside the cancer type. Both
   scores are scaled to unit variance inside the cancer type. e is normal with mean 0 and SD 0.5, as in v225.
6. In the single-cancer arm steps 2 and 4 use the rows of that cancer only.

u is the planted layer-only share. At u = 0 the label holds mRNA signal only. At u = 1 it holds layer-only signal only.

| Arm | Layers | u | Kinds | Draws | Labels |
|---|---|---|---|---|---|
| Pooled TCGA | methylation, miRNA, RPPA | 0.25, 0.5, 0.75, 1 and 0 | dense, sparse | 1 (2 at u = 0) | 26 |
| Pooled TCGA, extra kind | same | 0.5, 1 | dense with a different direction in each cancer | 1 | 6 |
| Single cancer TCGA | same | 0.5 and 1 and 0 | dense, sparse | 3 at u = 0.5, 1 at u = 1, 2 at u = 0 | 26 per cancer, 182 |
| Pooled CPTAC | proteome, phosphoproteome | 0.5 and 1 and 0 | dense, sparse | 3 at u = 0.5, 1 at u = 1, 2 at u = 0 | 18 |

Seeds: 2027 plus a running index. Label hashes go in Freeze 1. In v225 the planted labels at u = 0 scored 0.742 for MRNA.
The 30 real tasks of v222 scored 0.745 for MRNA in TCGA. So the noise level of v225 is kept.

---

## 7. Estimands and tests and power

All tests use the v222 statistic: the mean over units, the CR2 cluster standard error with cancer type (or cohort) as the
cluster, and t with clusters minus 1 degrees of freedom (formula in PREREG_v222_standard.md section 5.4). A 90 percent
interval is the mean plus and minus t(0.95) times that standard error. delta = 0.0513.

### 7.1 H2 (real labels in the pooled TCGA arm)

- Level: mu_n = the mean of y over cells at training size n, reported as the ratio exp(mu_n) with its interval at every size.
- Slope: for each cell the least-squares slope of y on log2(n) over the five sizes. beta is the mean over cells. It is the
  change of the log ratio per doubling.
- Flat: TOST on beta with margin delta / 4 = 0.0128 per doubling. This is a total change of less than 5 percent from 250
  to 4,000 patients.
- Tie at 4,000: TOST on mu_4000 with margin delta.
- Falls: the upper end of the 90 percent interval of beta is below 0 (fusion gains on expression with size).
- Fusion ahead at 4,000: the upper end of the 90 percent interval of exp(mu_4000) is below 1.0.
- Each one-sided test at alpha 0.05. The tests run for pair A and for pair B.
- Size rule (reported only if the slope falls): the size at which the fitted line of the mean log ratio reaches -delta,
  with a 90 percent interval from 2,000 bootstrap draws of cancer types. A value above 4,000 is marked as extrapolated. A
  value above 16,000 is written as "above 16,000".

### 7.2 H1 (planted labels)

Unit: one planted label in one cancer type where each class has at least 20 scored patients.
- m(layer, n, u) = the mean gain over units, with its 90 percent interval.
- u*(layer, n): the point where m crosses delta, by straight lines between the u values. "Not reached" if m is below
  delta at u = 1. Its 90 percent interval comes from 2,000 bootstrap draws of cancer types. The oracle rows give the
  floor u* of a perfect reader in the same way.
- H1a, per layer, pooled TCGA arm: the slope of the gain at u = 0.5 on log2(n) is above 0 (the lower end of its 90
  percent interval is above 0). Holm step over the three layers.
- H1b, per layer and size, single-cancer arm: the upper end of the 90 percent interval of m(layer, n, 0.5) is below
  delta. Then u* is above 0.5. "Every layer" needs all three layers at both sizes. No alpha is split because all must pass.
- The reverse of H1b for a layer: the lower end of the interval of m(layer, n, 0.5) is above delta. Then u* is below 0.5.
- H1 is read for pair B. Pair A is reported next to it. In v225 the noise heads cost pair A about 6 percent at u = 0.

### 7.3 Joint reading

The biology claim needs three things at once: H2 is flat, the tie holds at 4,000, and u*(layer, 4,000) is reached for at
least one layer. The bound is then given per layer: "less than u*". A layer whose u* is not reached at 4,000 gets the
sentence "the models could not read this layer". It gets no bound.

### 7.4 Power from the stored SDs

K1 fired in v225 because the power was read after the design was fixed. Here the design is sized from the stored SDs first.

| Stored number | Value | Used for |
|---|---|---|
| Task SD of log(MRNA / LE) outside TCGA | 0.031 (standard error 0.0057, 30 tasks) | Level, best case |
| Same in single cancers at full size | about 0.05 (standard error 0.0122, 18 tasks) | Level, likely case |
| Task SD at about 100 patients with shuffled layers | pair A 0.110 with cohort SD 0.078. Pair B 0.093 with cohort SD 0 | Level, worst case |
| Slope SD per task | MRNA / LE about 0.014 (standard error 0.0033, 18 tasks). MRNA / INT about 0.033 (standard error 0.0078) | Slope |
| Gain SD per planted label, models, u = 0.5, about 100 patients | pair B 0.077 inside cohorts and 0.023 between cohort means. Pair A 0.095 and 0.042 | H1b |
| Gain of the oracle at u = 0.5 | mean 0.126 (dense) and 0.144 (sparse), SD 0.073 and 0.055 | Oracle gate |
| Gain of the oracle at u = 0.25 and at u = 0 | 0.051 and 0.039 at u = 0.25. -0.002 with SD 0.016 at u = 0 | Floor of u* and false detection |
| Shuffled-label macro-F1 | unit SD 0.060 at about 100 patients. SD 0.018 to 0.020 for a 10-cohort mean | K4 band |

Power by 20,000 simulations per row (scripts/power_v227_plan.py). "Plan" is 70 cells in 14 cancer types. "Floor" is the K0
floor of 50 cells in 12 cancer types.

| Test | Assumed SDs | True value | Power at plan | Power at floor |
|---|---|---|---|---|
| Tie at 4,000 | cell 0.055, cancer 0 | ratio 1.0 | 1.00 | 1.00 |
| Tie at 4,000 | cell 0.093, cancer 0.03 | ratio 1.0 | 0.92 | 0.82 |
| Tie at 4,000 | cell 0.110, cancer 0.078 (v225 pair A) | ratio 1.0 | 0.23 | 0.16 |
| Flat slope, pair A | cell 0.014, cancer 0.004 | 0 | 1.00 | 1.00 |
| Flat slope, pair A | same | a fall of 0.006 per doubling (the v222 value) | 0.93 | 0.87 |
| Flat slope, pair B | cell 0.033, cancer 0.004 | 0 | 0.80 | 0.61 |
| Call a real fall | cell 0.033, cancer 0.004 | a fall of 0.0128 per doubling | 0.90 | 0.80 |
| H1b, 6 labels per cancer and layer, 7 cancers | unit 0.077, cancer 0.023 | gain 0.005 | 0.87 | |
| H1b, same | unit 0.05, cancer 0.023 | gain 0.005 | 0.97 | |
| H1b with 2 labels per cancer and layer (the pilot) | unit 0.077, cancer 0.023 | gain 0.005 | 0.58 | |
| Oracle gate, 2 labels per cancer and layer | unit 0.073, cancer 0.022 | gain 0.126 | 0.93 | |
| Pooled planted cell, 38 units in 19 cancers | unit 0.08, cancer 0.02 | gain 0.10 detected | 0.96 | |
| Pooled planted cell, same | same | gain 0 called below delta | 0.97 | |
| H1a, 38 units | unit slope 0.025, cancer 0.005 | gain rises by 0.0125 per doubling | 0.89 | |

Readings that set the design:
- The tie at 4,000 has power unless the SDs are as bad as v225 pair A. That SD came from noise heads at 100 patients. The
  pilot measures it at 4,000 before any real fused score (K1).
- The flat test has power for pair A. Pair B is close to 0.80 at the planned count and below it at the floor. So pair B
  does not decide a kill (section 2, change 8).
- H1b needs 6 labels per cancer and layer at u = 0.5. So the single-cancer arm has 3 draws there. The pilot runs 1.
- Real labels use 3 draws at 250 and 500 and 2 at 1,000 because the smallest sizes carry the most training noise.

---

## 8. Controls and gates

### 8.1 Oracle gate (G2)

The oracle rows are fit on every planted label with the same folds, subsamples and metric. For each arm, size and layer:
- the lower end of the 90 percent interval of the mean oracle gain at u = 0.5 is above delta, and
- over the three layers together at least 0.80 of the units have an oracle gain above delta at u = 0.5.
v226 gives 0.87 to 0.97 at about 100 patients. A layer and size that fails is called not measurable and gets no u*.

### 8.2 False detection at u = 0 (G1)

At u = 0 the extra oracle column is a random layer-only direction. For each arm and size:
- oracle: at most 0.10 of the units have a gain above delta (v226: 0.00),
- models, pair A and pair B: at most 0.20 of the units have a gain above delta (v225: 0.10 and 0.07), and the upper end of
  the 90 percent interval of the mean gain is below delta.

### 8.3 Shuffled labels (K4 band from the null spread)

- Chance value of a row in a cell: c(p, q) = 0.5 * [2pq / (p + q) + 2(1 - p)(1 - q) / (2 - p - q)]. p is the share of
  positives in the cell. q is the share of positive calls of that row in that cell. This is the expected macro-F1 of a
  caller that does not see the label. For late_stack in v226 it gives 0.476 against a measured 0.479.
- Run: the single-cancer arm at 240 patients, one planted u = 0 label per cancer with its labels permuted, 5 permutations
  per cancer, all rows, all 5 folds.
- Statistic per row: D = the mean over cancers and permutations of (macro-F1 minus c). Its standard error is the SD of
  the 5 permutation means divided by sqrt(5).
- Band: |D| at most the larger of 0.02 and 4.6 standard errors (the 99 percent t interval with 4 degrees of freedom).
  With the v226 SD of 0.018 this is about 0.037 for a 10-unit mean.
- Pooled TCGA arm: 3 permutations of the first real label at 1,000 patients, folds 0 and 1. Fixed band: |D| at most 0.03.

### 8.4 Shuffled layers (NC1, the noise source of the pilot)

The non-mRNA layers are permuted across patients inside each cancer type (one permutation per label, the same for the
three layers, seed 2026 plus the label index). mRNA, labels and cancer type keep their rows. The fused rows on these
layers give the SD of y with no real fused score in sight.

---

## 9. Outcomes and paper sentences

H2 verdict, checked in this order for pair A. Pair B gets its own word by the same rules if its power passed K1.
r4 = the ratio at 4,000, b = the change per doubling in percent, [a to b] = a 90 percent interval, x = cells, y = cancer types.

| Verdict | Rule | Paper sentence |
|---|---|---|
| SIZE RULE | The slope falls and fusion is ahead at 4,000 | "Fusion gained on gene expression alone as the training set grew (b percent per doubling [a to b], x cells in y cancer types) and was ahead at 4,000 patients (ratio r4 [a to b]). By the fitted line fusion leads by 5 percent from about n patients." |
| FUSION AHEAD FLAT | The flat test passes and fusion is ahead at 4,000 | "Fusion was ahead of gene expression alone by the same share at every size (ratio r4 [a to b] at 4,000, b percent per doubling). The gain does not depend on cohort size." |
| FLAT TIE | The flat test passes, the tie test passes at 4,000, and at least one layer has a u* at 4,000 with its gates passed | "From 250 to 4,000 training patients the ratio of gene expression alone to fusion stayed flat (b percent per doubling [a to b]), and at 4,000 patients the two were equivalent within 5 percent (ratio r4 [a to b], x cells in y cancer types). At that size fusion beat expression on planted labels once a share of u* of the signal sat only in [layer]. So the tie is not a sample-size effect." |
| FLAT TIE UNREAD | The same two tests pass, and no layer has a u* at 4,000 (not reached, or a gate failed) | "From 250 to 4,000 training patients the ratio stayed flat and the two were equivalent at 4,000 (numbers as above). The models could not read planted signal that sits only in another layer at that size. So the tie cannot be put down to biology or to cohort size." |
| CATCH-UP | The slope falls and the tie test passes at 4,000 | "Fusion was behind gene expression alone at 250 patients (ratio r) and matched it at 4,000 (ratio r4 [a to b]). At this rate fusion would lead by 5 percent only from about n patients, which is beyond the data." |
| NOT SETTLED | Anything else | "From 250 to 4,000 patients the ratio moved from r to r4 and the test could not call it flat or falling (b percent per doubling [a to b])." |

H1 sentences, filled per layer:
- H1a holds: "On planted labels fusion beat gene expression by 5 percent only when a share of u1 of the signal sat only in
  [layer] at 250 patients, and u2 at 4,000. A reader that knows the planted directions needs about 0.25."
- H1a fails: "From 250 to 4,000 patients the models did not get better at reading signal that sits only in [layer]."
- H1b holds: "In single cancers of 100 and 240 patients fusion did not gain 5 percent even with half of the signal only in
  the other layer."
- H1b fails for a layer: "In single cancers of n patients fusion gained 5 percent when half of the signal sat only in [layer]."

If pair A and pair B get different words, the sentence gives both words with their numbers. Neither is dropped.

Effect on the story:
- FLAT TIE: new claim C21, "the tie is not a sample-size effect", with the bound per layer. It answers reviewer risk 3 of
  the v224 lock (no measured reason for the tie). The title stays. The abstract gains one sentence.
- SIZE RULE or FUSION AHEAD FLAT: the title keeps its v224 scope and names cohort size. The paper gains a section on when
  fusion pays, led by this result. C4 is rewritten.
- CATCH-UP: C4 is rewritten as "the tie holds from 250 to 4,000 patients" with the extrapolated size as a limit.
- NOT SETTLED or FLAT TIE UNREAD: one row in the table of all pre-registered tests and one Limitations sentence. The
  frontier figure goes in the supplement.
- H1 results go in the paper under any H2 verdict, unless the gates fail.

---

## 10. Secondary endpoints that never change a verdict

- S1. Margin 0.93 for the tie at 4,000, and a margin of 0.93 over the range for the flat test.
- S2. LE3 in place of LE (the three omics of the paper), from stored head probabilities.
- S3. MRNA / INT, the v222 form, for a direct line to RESULT_v222_curves C3.
- S4. AUROC inside each cell in place of macro-F1.
- S5. Late fusion with one head left out (no methylation, no miRNA, no RPPA), from stored head probabilities. It names the
  layer behind any gain.
- S6. Cells that some row predicts: MRNA or LE reaches macro-F1 0.65 at 4,000.
- S7. Leave one cancer type out: the range of the flat p and the tie p.
- S8. Mutation labels and copy-number labels read apart.
- S9. Grade (high against low) and stage (late against early) as two pooled clinical labels. Descriptive.
- S10. TabPFN-Wide. Single-cancer arm at 240 patients, planted labels at u of 0, 0.5 and 1, first draw, folds 0 to 2. The
  gain is log(s_TABPFN / s_TABPFN_M). It says if a tabular foundation model reads layer-only signal that tuned simple
  models miss. Descriptive. It needs up to 21 GB of GPU memory at 641 patients, so it cannot run at the pooled sizes.
- S11. Dense and sparse kinds read apart, and the extra kind with a different direction in each cancer. A pooled model may
  read a shared direction and miss one that differs by cancer. The paper gives both.
- S12. Realized layer-only share: the out-of-fold R2 of each planted z_R from mRNA (see K6).
- S13. Pooled CPTAC arm. Real labels: the same statistics with cohort as the cluster at 100, 300 and 800 patients. A
  verdict word is given only with at least 15 cells in at least 6 cohorts and a passed oracle gate. Planted labels: u* for
  the proteome and the phosphoproteome at the three sizes. Sentence: "With pooled training on n patients fusion with the
  proteome and phosphoproteome [verdict words], and the models could read a protein-only share of u*."
- S14. Per-cell table with all rows, sizes, class counts and patient-bootstrap intervals.
- S15. Real fused rows against their shuffled twins on the 8 pilot labels (from the pilot fits). Descriptive.

---

## 11. Kill pilot of about 1 week

The pilot never fits a fused row with real layers on a real label. It can stop the plan before any such score exists.

| Step | Content | Reads | Rule |
|---|---|---|---|
| P0 | Step 0 (docs/STEP0_CHECKLIST_v227.md): files, hashes, counts, cells, folds, planted labels, timing probe | Labels and ids only | K0, K5, K6 |
| Freeze 1 | Task list, data, code, fold, subsample and planted-label hashes. Every rule of this file | | |
| P1 | Noise of the H2 test. The first 8 real labels of the list, all 5 folds, sizes 250 (2 draws), 1,000 (2 draws) and 4,000 (1 draw). Rows: the mRNA-only rows, and the fused rows on shuffled layers | Real labels, real mRNA, shuffled other layers | K1 |
| P2 | Planted gate. Single-cancer arm: u of 0 and 0.5, both kinds, 1 draw, sizes 100 and 240 (56 labels). Pooled TCGA arm: u of 0, 0.5 and 1, both kinds, folds 0 and 1, sizes 250 and 4,000 (14 labels). Oracle rows on all of them | Planted labels, real layers | K2, K3 |
| P3 | Shuffled labels (section 8.3) | Permuted labels | K4 |
| Freeze 2 | Pilot numbers, go or kill, the number of draws, the status of pair B. No rule change | | |

Kill rules:
- **K0, counts (step 0).** Fewer than 12 labels, 50 cells or 12 cancer types after fallback B. Or fewer than 6 cancers with
  300 patients. Stop before any fit and report to the lead.
- **K1, power.** From P1: the cell SD, the cancer SD and the draw SD of y at each size, and of the slope over the three
  sizes (v225 formulas, Freeze 1 fixes the code). Power by 20,000 simulations with the real cell counts of the full label
  list. K1 fires if, for pair A, the power of the tie test at 4,000 (true ratio 1.0) or of the flat test (true slope 0)
  is below 0.80. One fixed top-up is allowed first: twice the draws at 250, 500 and 1,000 (6, 6, 4, 1, 1). If the power
  is still below 0.80, stop. For pair B the same numbers decide only whether it gets a verdict word.
  Also read here: the power of H1b with 6 labels per cancer and layer, from the P2 unit SD. Below 0.80 makes H1b descriptive.
- **K2, oracle gate and false detection.** Fires if G1 (section 8.2) fails in any arm and size of P2, or if G2 (section
  8.1) fails for two or more of the three layers in any arm and size. One failing layer is dropped and named.
- **K3, empty frontier.** Fires if at 4,000 patients and u = 1 no layer has the lower end of the 90 percent interval of the
  model gain above delta, in pair B and in pair A alike. The models then cannot read any layer even when all the signal
  sits there. The real-label arm is not run, because a tie could not be read. The frontier is written up as a short
  negative note.
- **K4, shuffled labels.** A row lies outside the band of section 8.3. Stop until the cause is found. A code fix needs a
  new freeze.
- **K5, compute.** The pilot passes 110 CPU node-hours or 80 GPU-hours. Or the timing probe says the full study passes the
  caps of section 17 after the trim list. Stop and report.
- **K6, planted part not layer-only.** A second learner (XGB on the 5,000 genes, 5 folds) predicts the planted z_R with a
  mean out-of-fold R2 above 0.10 or a largest value above 0.20. Stop before Freeze 1 and report. The planting needs a new rule.

GO needs none of K0 to K6 to fire. The verdict is applied once.

P1 shows the MRNA and INT_M scores on real labels. It shows no score of a real fused row. The label list is frozen before
P1, so no label can be dropped for its score. The mRNA-only fits of P1 and the planted fits of P2 are kept and used in the
main study. They are not fit again.

No rescue after Freeze 2: no change of labels, cells, rules, rows, settings, seeds, device, metric, statistic, margin or bar.

---

## 12. Kill rules of the main study

- **M1, one scoring run.** `scripts/score_v227.py` refuses to run unless the Freeze 2 hash is in the ledger and every
  prediction file listed in the freeze exists. Nothing is fit again after scoring.
- **M2, oracle gate on the full planted set.** G2 is checked again for every arm, size and layer. A failing layer and size
  gets no u*. If all three layers fail at 4,000, a flat tie is worded as FLAT TIE UNREAD.
- **M3, false detection on the full planted set.** G1 is checked again for every arm and size. A failing arm and size is
  not read. If it fails at 4,000 in the pooled TCGA arm, no u* is given there and a flat tie is worded as FLAT TIE UNREAD.
- **M4, shuffled labels in the main fits.** The run of section 8.3 is repeated with the main code state at 240 patients
  (single cancer), at 250 and 4,000 (pooled TCGA, one permutation each, folds 0 and 1) and at 300 (pooled CPTAC). A row
  outside its band stops the scoring until the cause is found. A code fix needs a new freeze and new fits.
- **M5, missing fits.** A failed fit is run again with the same settings and never removed. If more than 2 percent of the
  cell and size units of a pair still have no score, that pair gets no verdict word.
- **M6, compute.** CPU use passes 460 node-hours or GPU use passes 340 hours. Stop and report before more jobs. Blocks
  are trimmed only in the order of section 17. Real-label fits are never trimmed.
- **M7, no second look.** A verdict of NOT SETTLED stays. No size, label or draw is added after scoring.

---

## 13. Leak checks

| # | Risk | Check |
|---|---|---|
| L1 | One patient twice | One primary tumor sample per patient. Duplicate check on per-gene z-scored mRNA inside each cancer type (threshold 0.98) |
| L2 | Selection outside the training rows | Every filter, fill, scaler and tuning step is fit on the training subsample only. Unit test: changing the test rows does not change the fitted model |
| L3 | Test patients inside a subsample | Assert in code for every fit: the subsample lies inside the outer training fold. The sizes are nested |
| L4 | Planting changes features | Feature hashes before and after planting are equal. The residual step uses no label |
| L5 | The planted part can be read from mRNA | K6. The realized share goes in S12 |
| L6 | Scores seen before the freeze | Fit scripts write calls and print no metric. Only the two score scripts compute a score. `--labels` has no default |
| L7 | More columns look like more signal | Shuffled layers (NC1) and the false-detection gate at u = 0 |
| L8 | A broken row | Shuffled labels (K4, M4). Unit test: the mRNA head of LE equals MRNA to 1e-12 |
| L9 | A test that cannot fail or cannot pass | Oracle gate, K3, and the floor of u* from the oracle |
| L10 | Circular labels | No label is built from an mRNA, methylation, miRNA or protein value. The script refuses any label not in the task list |
| L11 | Batch carries the label | Per cell a model on tissue source site alone (labels and ids only, before Freeze 1). Cells at balanced accuracy 0.60 or more are marked in S14 |
| L12 | A label and its own gene | TP53 and PTEN labels have their own protein on the RPPA array, and copy-number labels move the mRNA of the gene. Both are real biology and stay in. S14 marks these cells and S5 shows if RPPA drives a gain |
| L13 | Earlier looks | These patients and driver labels were used in v192 to v222 inside single cancers with three omics, and the MRNA / LE ratio there is known (1.002 on 41 tasks). TCGA RPPA was read in v223 for another measure. No pooled pan-cancer fused row was ever fit. This goes in Methods |

---

## 14. Figure and claim that the study adds to the paper

New main figure. Title: **Fusion needs a large layer-only share to beat gene expression and cohort size does not change the tie**
(the second half is replaced by "and pays off in large cohorts" under SIZE RULE).

| Panel | Content | Source |
|---|---|---|
| a | Design: a planted label mixes an mRNA direction and a layer-only direction with share u. Three arms and their sizes | sketch |
| b | Mean gain of fusion against u at each training size, one small plot per layer, with the 5 percent line and the oracle curve | planted labels, pooled TCGA arm |
| c | The frontier: u* against training size for methylation, miRNA and RPPA, with intervals, the oracle floor, and the single-cancer points at 100 and 240 | H1 |
| d | Real labels: MRNA / LE and INT_M / INT against training size from 250 to 4,000, with 90 percent intervals and the band 0.95 to 1.053 | H2 |
| e | The slope of each cell, grouped by cancer type | H2 |
| f | The same two readings for the proteome and phosphoproteome in pooled CPTAC at 100, 300 and 800 patients | S13 |

Each panel gets one CSV next to the figure. Supplement: the per-cell table (S14), the kinds read apart (S11), TabPFN-Wide (S10).

New claim for the claims table of the story lock:

| # | Claim | Strength if it passes | Scope |
|---|---|---|---|
| C21 | The tie between gene expression and fusion does not depend on cohort size from 250 to 4,000 patients, at sizes where the models can read a layer-only share of u* (or: fusion pays above n patients) | strong (confirmatory, scored once, with a gate that shows what the test could see) | TCGA pooled, driver labels |
| C22 | At public cohort sizes fusion needs at least half of the label signal to sit only in the other layer before it wins | moderate (planted labels) | TCGA single cancers and CPTAC |

C4 of the lock (the tie at small training sizes is not settled) is replaced or rewritten by C21.

---

## 15. Order of work with commit points and ledger rows

| Step | Content | Commit |
|---|---|---|
| 1 | This file, the step 0 checklist and the power script | "v227 pre-registration: readability frontier" |
| 2 | Step 0. `docs/STEP0_v227.md` | step 0 commit |
| 3 | Freeze 1. `docs/FREEZE_v227_pilot.md` and its .hash file | Freeze 1 commit, hash in the ledger |
| 4 | P1, P2, P3. `docs/RESULT_v227_pilot.md` with K1 to K4 | pilot commit |
| 5 | Freeze 2. `docs/FREEZE_v227.md`: go or kill, draws, status of pair B | Freeze 2 commit, hash in the ledger |
| 6 | Fits on tinkercliffs CPU and falcon A30. Run the gpu-queue-pick check first and log it. Prediction files only | |
| 7 | One scoring run. `docs/RESULT_v227.md`, the figure and its CSVs | result commit |

Ledger rows (the last used row on the server is E85):

| E | Content | Status |
|---|---|---|
| E86 | v227 pre-registration commit | this commit |
| E87 | v227 step 0: files, hashes, counts, cells, folds, planted labels, timing probe | planned |
| E88 | v227 Freeze 1 (pilot) | planned |
| E89 | v227 pilot P1: noise under shuffled layers and power | planned |
| E90 | v227 pilot P2: planted gate, oracle, empty-frontier check | planned |
| E91 | v227 pilot P3: shuffled-label band | planned |
| E92 | v227 Freeze 2, go or kill | planned |
| E93 | v227 fits, CPU rows (tinkercliffs) | planned |
| E94 | v227 fits, XGB rows (falcon A30) | planned |
| E95 | v227 TabPFN-Wide subset (falcon A30) | planned |
| E96 | v227 pooled CPTAC arm | planned |
| E97 | v227 one scoring run and result | planned |
| E98, E99 | reserved for crash-fix reruns with unchanged settings | reserved |

Rows E77 to E80 (the v225 main test) stay "planned" and will not run. v225 was killed.

---

## 16. Limits of this round

- The planted signal is linear, and in the main kinds it points the same way in every cancer. Real layer-only signal may
  be harder to read. So u* is a best case and a bound from it is fair only for signal of this kind. S11 shows the other kind.
- u* depends on the noise level of the planted label (SD 0.5) and on the 5 percent margin. With this margin the floor is about 0.25.
- The real labels are driver labels. Nothing here speaks to labels defined on methylation data, which need methylation.
- RPPA holds about 200 proteins. The mass-spectrometry layers exist only in the pooled CPTAC arm, up to 800 patients.
- Pooled training mixes cancer types. A single cancer with 4,000 patients and four layers does not exist in public data.
- Simple models and one tabular foundation model on a subset. No deep fusion row at the pooled sizes.
- All fused rows see four layers. A model built for one layer pair could read more.

---

## 17. Compute

Seconds per fit are scaled from the v222 timings on exclusive nodes (RESULT_v222_runtime.md: at 641 patients LE 29 s, MRNA
37 s, ENET 129 s, L2C 34 s, XGB on cuda 127 s) with time growing in step with the number of patients above that size. These
are guesses. The timing probe of step 0 replaces them before Freeze 1.

| Size | 100 | 240 to 300 | 500 | 1,000 | 2,000 | 4,000 |
|---|---|---|---|---|---|---|
| CPU seconds, all rows of one label and fold (16 cores) | 95 | 135 to 165 | 270 | 480 | 920 | 1,800 |
| GPU seconds, XGB and XGB_M | 140 | 150 to 160 | 180 | 270 | 480 | 900 |

| Block | CPU node-hours | GPU-hours (falcon A30) |
|---|---|---|
| **Pilot** | | |
| P0: step 0, residual step, oracle code, timing probe | 5 | 1 |
| P1: 8 labels, 5 folds, sizes 250, 1,000 and 4,000 | 34 | 19 |
| P2: planted gate, single-cancer arm (56 labels, 5 folds, 2 sizes) | 18 | 23 |
| P2: planted gate, pooled TCGA arm (14 labels, 2 folds, 2 sizes) | 15 | 8 |
| P3: shuffled labels | 8 | 9 |
| **Pilot total** | **about 80 (cap 110)** | **about 60 (cap 80)** |
| **Main study** | | |
| Real labels, pooled TCGA (20 labels, 5 folds, 5 sizes, draws 3, 3, 2, 1, 1), less the pilot fits | 127 | 75 |
| Planted labels, pooled TCGA (26 labels, 3 folds, 5 sizes), less the pilot fits | 64 | 35 |
| Planted labels, extra kind (6 labels, 3 folds, 5 sizes) | 18 | 10 |
| Planted labels, single-cancer arm (182 labels, 5 folds, 2 sizes), less the pilot fits | 40 | 53 |
| TabPFN-Wide subset (91 labels, 3 folds, 2 rows) | 1 | 15 |
| Pooled CPTAC arm (about 6 real and 18 planted labels, 5 folds, 3 sizes) | 24 | 21 |
| Shuffled labels of M4, oracle rows, bootstrap, scoring | 11 | 3 |
| **Main total** | **about 285** | **about 210** |
| **Full study, pilot included** | **about 365 (cap 460)** | **about 270 (cap 340)** |
| Top-up of K1 if used (twice the draws at 250, 500 and 1,000) | 63 more | 43 more |

With the top-up the full study is about 430 CPU node-hours and 315 GPU-hours, still under the caps.

- XGB makes about four fifths of the GPU-hours. The rows are the benchmark rows and are not cut down to save time.
- Trim list if the probe says the caps will be passed, in this order and before Freeze 1: (1) TabPFN-Wide, (2) the extra
  planted kind, (3) planted labels of the pooled CPTAC arm, (4) fold 2 of the planted pooled TCGA labels, (5) sizes 500
  and 2,000 of the planted pooled TCGA labels. Real-label fits are never trimmed.
- Memory: the pooled methylation table is about 9 GB as float32 (5,752 patients by about 395,000 probes). XGB after the
  prefilter needs under 3 GB of GPU memory. TabPFN-Wide needs up to 21 GB and runs only at 240 patients.
- Disk: about 12 GB for the pooled cache. Predictions are small.
- Long jobs run in named tmux sessions or as Slurm jobs with one result file per label, fold, size and draw. A finished
  file is skipped on restart. No other project's job is touched.

---

## References

First author, year, title and PubMed id. No venue is named. The entry was checked for docs/PREREG_v225.md on 2026-12-03.

- [R1] Crawford 2022. Widespread redundancy in -omics profiles of cancer mutation states. PMID 35761387.

Added in step 0 (2026-12-16). Checked on PubMed or the preprint page. None of them studies layer-specific signal against training size.

- [R2] Leng 2022. A benchmark study of deep learning-based multi-omics data fusion methods for cancer. PMID 35945544.
- [R3] Rappoport 2018. Multi-omic and multi-view clustering algorithms: review and cancer benchmark. PMID 30295871.
- [R4] Fang 2018. Bayesian integrative model for multi-omics data with missingness. PMID 30184058.
- [R5] Ahmad 2026. Graph-based multi-omics integration improves subtype recovery and survival prediction over classical integration strategies in TCGA-BRCA. Preprint 2603.00212, no PubMed id.
- [R6] Paudel 2026. Benchmarking machine learning models for multi-omics-based breast cancer prediction. Preprint 2607.16250, no PubMed id.


---

## 18. Amendment A1 (2026-12-16, before any pilot statistic)

Written by the implementer on the lead's decision. It changes how the single-cancer planted labels are built. No pilot fit exists. No planted or real label has been scored.

**Reason.** K6 fired in step 0 for the TCGA planted labels. The mean out-of-fold R2 of z_R from the 5,000 genes was -0.048 (bar 0.10) and the largest was 0.260 (bar 0.20), from two single-cancer methylation dense labels (BRCA 0.260, BLCA 0.201). The pooled ridge that makes R was fit once on all 5,576 patients (section 6.2 step 3, last sentence). Inside one cancer type, mRNA signal that the pooled ridge does not remove is left in R, and the top principal components of R pick it up.

**Choices.**
1. Single-cancer arm. The ridge that builds R is refit inside each cancer, on that cancer's patients only (7 cancers with 300 or more patients). Same rule as before: 5 folds, seed 2027, out of fold, one penalty by mean out-of-fold R2. The penalty grid is 1 to 10,000,000 (the pooled grid, 10 to 1,000,000, is narrow for 300 to 600 patients). The fit uses the dual form of ridge, which gives the same answer as the primal form (unit test against sklearn Ridge). The best penalty of each fit lies inside the grid (values [1000, 10000]). The out-of-fold R2 of the refit, mean over features, is 0.175 to 0.420 over the 21 fits.
2. Leak rule. The ridge is not refit inside each training fold. A planted label is a label. No feature value changes (L4 holds, unit test). The residual of a patient never uses that patient's own row in the fit (out of fold). Rules L2 and L3 govern the fitted rows of section 5.3, which still see training rows only. Section 6.2 defines planting on all patients of the arm, and step 6 says the single-cancer arm uses the rows of one cancer.
3. Pooled arm and CPTAC. The pooled ridge stays. A cancer-type covariate was considered. Step 1 of section 6.2 already scales every gene and every layer feature to mean 0 inside each cancer type, so a cancer-type indicator has no effect on the ridge. Nothing is added. Pooled and CPTAC labels are unchanged (same seeds, same hashes of the pooled labels).
4. K6 thresholds are unchanged (mean above 0.10 or largest above 0.20). Learner and folds are unchanged.
5. Files that depend on the single-cancer labels were rebuilt: planted_tcga, the fold and order files of those labels, and the permutations of P3. The old files are in docs/v227/pre_A1.

**Result of the rerun.** TCGA: mean out-of-fold R2 -0.176, largest 0.147, K6 fires: False. CPTAC: mean -0.084, largest -0.018, K6 fires: False.

| Group | Mean R2 (largest) |
|---|---|
| pooled_extra_meth_dense_per_cancer | -0.006 (largest -0.004) |
| pooled_extra_mirna_dense_per_cancer | -0.055 (largest -0.047) |
| pooled_extra_rppa_dense_per_cancer | -0.069 (largest -0.062) |
| pooled_meth_dense | 0.034 (largest 0.071) |
| pooled_meth_sparse | -0.017 (largest -0.012) |
| pooled_mirna_dense | 0.023 (largest 0.147) |
| pooled_mirna_sparse | -0.031 (largest 0.035) |
| pooled_rppa_dense | -0.087 (largest -0.077) |
| pooled_rppa_sparse | -0.098 (largest -0.090) |
| single_meth_dense | -0.219 (largest 0.094) |
| single_meth_sparse | -0.179 (largest -0.076) |
| single_mirna_dense | -0.244 (largest 0.004) |
| single_mirna_sparse | -0.227 (largest -0.076) |
| single_rppa_dense | -0.156 (largest -0.023) |
| single_rppa_sparse | -0.182 (largest -0.053) |

**Open readings of section 13 of docs/STEP0_v227.md, kept as step 0 made them.** Each is now a stated choice of this plan.
- Whitelist. A patient is dropped if any aliquot of its sample (first 15 characters of the barcode) is marked Do_not_use. This drops 157 patients. A looser reading (only the aliquot that was used) can only keep more patients, so every count that K0 reads would be at least as large. K0 clears by a wide margin (17 of 12 labels, 114 of 50 cells, 21 of 12 cancer types, 7 of 6 cancers with 300 patients), so the plan does not depend on this reading.
- Prefilter. Columns are ranked by the variance of the column with missing values set to the training mean, then the kept columns are median-filled. This differs from the wording of section 5.3 (median fill before ranking) only for columns with missing values (RPPA, methylation, CPTAC layers). The exact median of 396,000 columns is too slow per fit. The rule is applied to the training rows only and is the same in every row of every fit, so it cannot favor fusion or mRNA alone.
- Oracle layer at u = 0. The random layer-only direction of the oracle at u = 0 is the stored z_R of the label: draw 0 uses methylation (proteome in CPTAC), draw 1 uses RPPA (phosphoproteome in CPTAC).
- Sample ids, call sets (MC3 with all rows, copy number as in v222) and the extra kind (a different random mix of the same 10 components in each cancer) are as in step 0.
No reading changes a result that the plan depends on.

