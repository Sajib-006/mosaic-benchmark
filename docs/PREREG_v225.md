# Pre-registration v225: gene expression against the proteome and phosphoproteome in ten proteogenomic cohorts

Status: plan, 2026-12-03. Planner only. No model was fit. No label and no protein value was read for this file.
Short name: protein layer test.

Purpose: answer the three open reviewer risks of docs/STORY_LOCK_v224.md with one test. The paper shows that gene expression
alone matches late fusion with methylation and miRNA. Those two layers sit before mRNA. The layers after mRNA (protein and
phosphoprotein) are the ones most readers expect to add signal, and the paper has no test of them. This file fixes that test
before any score exists.

Read for this file (local copies): docs/STORY_LOCK_v224.md, RESULT_v223_pilot.md, STEP0_v223.md, RESULT_bio_v216.md and
PREREG_v222_standard.md sections 0, 1 and 5 in full. HYPOTHESES_PLAN_v223.md sections 0 to 5. The verdict, main tables and
checks of RESULT_v222_outside.md, RESULT_v222_curves.md, RESULT_v222_missing.md, RESULT_v222_diablo.md,
RESULT_v217_mechanism_panel.md, RESULT_v219.md, RESULT_v221_A4b.md, RESULT_v220_transfer.md and RESULT_stats_v218.md. The
local copy of EXPERIMENT_LEDGER.md (section list, v160 to v191 entries and rows E18 to E70). The paper PDF was not opened.
Its state is taken from the v224 lock.

Not checked for this file (step 0 must check each one and write the answer down):
- The exact file names, sizes and sample counts of the harmonised pan-cancer tables. The counts in section 3 come from the
  papers, not from the files.
- Which cohorts outside the harmonised release have open mRNA and protein tables for the same patients (section 9, S11).
- Nothing else. The server ledger was checked at commit e73e447: its last row is E70, the same as the local copy.

Writing rules: plain words, short sentences, no em dashes, no journal or conference names, no signed point differences (use
ratios, shares kept or two raw values), titles with no question, comma or semicolon.

---

## 0. Short answer

| Item | Choice |
|---|---|
| Question | Do the proteome and phosphoproteome add label signal to gene expression in tumors |
| Cohorts | The 10 cohorts of the harmonised CPTAC pan-cancer release (breast, kidney clear cell, colon, glioblastoma, head and neck, lung squamous, lung adenocarcinoma, ovary, pancreas, uterus) |
| Layers | mRNA (gene level), proteome (gene level), phosphoproteome (site level) |
| Tasks | Up to 6 driver labels and up to 2 clinical labels per cohort, taken by a count rule. Expected 35 to 50 tasks |
| Rows | Two like-for-like pairs. Pair A: MRNA against equal-weight late fusion of the three layers (LE3). Pair B: the best expression-only row picked by inner cross-validation (INT_M) against the best three-layer row picked the same way (INT) |
| Folds | Inside each cohort, 5 repeats of 5 folds, seed 2026 |
| Metric | Macro-F1 of the pooled out-of-fold calls, mean over the 5 repeats |
| Primary test | TOST on the mean log ratio of each pair, margin 0.95 to 1.053, CR2 cluster standard error by cohort, alpha 0.05, needed for both pairs |
| Negative control | The same fused rows with the protein and phosphoprotein rows shuffled across patients |
| Positive control | Planted labels that hold a known share of protein-only signal (a gate before any real score) |
| Kill pilot | Under 1 week, about 50 CPU node-hours and 20 GPU-hours: label counts, the noise of the test under shuffled layers, and the planted gate |
| Compute | About 290 CPU node-hours (cap 400) and about 95 GPU-hours (cap 130) |
| Order | Rules (this file), then label counts, then Freeze 1, then the pilot, then Freeze 2, then fits, then one scoring run |

Why this test and not another one: section 12.

---

## 1. What is known and what is new

Known (every paper below was checked to exist on 2026-12-03, by PubMed id or preprint page):

| Topic | Paper | What it showed | What it did not do |
|---|---|---|---|
| mRNA is enough for mutation labels | Crawford 2022 [R1] | TCGA, six read-outs with antibody arrays (about 200 proteins) as one of them. Expression is the best single read-out and stacking adds little | No mass-spectrometry proteome. No phosphoproteome. No test with a fixed margin. No cohort outside TCGA |
| Protein in cell lines | Goncalves 2022 [R2] | 949 cell lines. Protein predicts drug response and dependency about as well as mRNA and has markers not seen at transcript level | Cell lines, not tumors. No test of what protein adds on top of mRNA with a margin |
| Protein and gene function | Wang 2017 [R3] | Protein co-expression predicts gene function better than mRNA co-expression in three tumor cohorts | Gene function, not patient labels |
| Protein cannot be read from mRNA | Yang 2020 [R4]; Upadhya 2022 [R5] | Protein levels are only partly predicted from mRNA. Part of the gap is measurement noise | Targets are proteins, not patient labels |
| Drivers change proteins | Li 2023b [R7] | Links driver mutations to protein and phosphoprotein changes in the 10 cohorts | Association maps. No test of whether these layers help to predict a label beyond mRNA |
| Protein-based tumor classes | Chen 2019 [R8]; Zhang 2022 [R9] | Protein-based pan-cancer classes. Some match mRNA classes and some do not | Classes are defined on protein data, so they cannot test what protein adds |
| A protein predictor with clinical stakes | Chowdhury 2023 [R10] | A 64-protein signature for platinum-refractory ovarian cancer in 242 tumors, checked in two cohorts | The search found no matched mRNA model under the same folds |

Searches run on 2026-12-03 (PubMed and web): proteomics and transcriptomics with prediction, benchmark and CPTAC; "added
value" of proteomics over transcriptomics for tumor phenotype; protein against mRNA for mutation or subtype classifiers in
proteogenomic cohorts; protein against mRNA for survival or therapy response in patients.

Not found in any of them: a study that trains mRNA-only, protein-only and fused models under the same folds in tumor
proteogenomic cohorts and tests, with a margin fixed in advance, whether the proteome or phosphoproteome adds to mRNA for
patient labels. One preprint compares protein and mRNA models of drug response in cell lines (bioRxiv
10.1101/2024.12.04.626700, not read in full). This is a search result, not proof that no such study exists. Step 0 repeats
the search and adds any new paper here.

What would be new if the test passes: the "expression is enough" result would cover the layers after mRNA as well as the
layers before it, shown by the same kind of test, in cohorts and layers where most readers expect the other answer.
What would be new if it fails: a first exception that is not true by construction, with a named layer and a size.

---

## 2. Hypotheses

**H1 (primary).** For driver and clinical labels in tumors, a classifier on gene expression alone is not worse than a fused
classifier on gene expression, proteome and phosphoproteome by more than 5 percent of macro-F1. This must hold for two
like-for-like pairs: the same model on one layer against three layers (pair A), and the best model on one layer against the
best model on three layers, both picked by inner cross-validation (pair B).

**H2 (secondary, the hard cases).** The tie also holds for labels whose first effect is after transcription:
- Stability set. The altered gene acts on the level of a protein, not on its own transcript: TP53 mutation, KEAP1 mutation,
  NFE2L2 mutation, VHL mutation, FBXW7 mutation, BAP1 mutation.
- Signalling set. The altered gene acts through kinase signalling: KRAS, EGFR, BRAF, PIK3CA, PTEN, NF1 and STK11 mutation,
  EGFR, PIK3CA, PDGFRA and ERBB2 amplification.

The reason to expect H2 to hold: a change in a protein or in signalling changes what the cell transcribes, so the event
leaves a mark in many transcripts. The reason it may fail: the protein or the phosphosite is the nearest read-out of the
event. Either answer goes in the paper.

**H3 (secondary, the layers do hold signal).** Proteome alone and phosphoproteome alone predict the labels above chance, and
a fused row with real layers scores at least as high as the same row with shuffled layers. If H3 fails the layers are too
noisy to test and a tie means little.

---

## 3. Data (all public and open access)

### 3.1 Primary cohorts

The harmonised CPTAC pan-cancer release described in Li 2023a [R6]: 10 cancer types, 1,072 patients after the paper's own
exclusions. Planning counts per cohort from the first papers (to be replaced by file counts in step 0): breast 122, kidney
clear cell 110, colon 110, glioblastoma 99, head and neck 110, lung squamous 108, lung adenocarcinoma 110, ovary 83,
pancreas 140, uterus 95.

| Layer or label | Source | Note |
|---|---|---|
| Proteome (gene level) and phosphoproteome (site level) | Proteomic Data Commons, pan-cancer page: pdc.cancer.gov/pdc/cptac-pancancer | Harmonised tables. If two pipelines are offered, use the one whose mRNA table comes from the same group. Record the choice in step 0 before any value is read |
| mRNA (gene level) | The harmonised RNA table of the same release. If it is not served: GDC open-access STAR counts (already on ARC for six of the cohorts from v220 and v222) | One source for all 10 cohorts. log2 scale |
| Mutation labels | cBioPortal studies `luad_cptac_gdc`, `lusc_cptac_gdc`, `rcc_cptac_gdc`, `brain_cptac_gdc`, `uec_cptac_gdc`, `ohnca_cptac_gdc`, `pancreas_cptac_gdc`, `breast_cptac_gdc`, `coad_cptac_gdc`, `ovary_cptac_gdc` (seen to exist in the v222 check) | Gene-level non-silent call, the same variant classes as v222 section 5.2 |
| Copy-number labels | The same cBioPortal studies, GDC discrete calls | -2 is a deletion, 2 is an amplification, as v220 and v222 |
| Clinical labels | GDC clinical fields `tumor_grade`, `ajcc_pathologic_stage` (or the stage field the cohort has), `ajcc_pathologic_n` | See 4.2 |
| TMT plex of each sample | The sample sheet of each PDC study | Needed for leak check L3 |
| Back-up access | The `cptac` Python package (Lindgren 2021 [R11]) | Only if a PDC table cannot be fetched. Record which |

Step 0 writes file names, sizes and sha256 to `docs/v225/SHA256SUMS_v225.txt` and raw files to `data/raw/v225/<source>/`.

### 3.2 What is left out of the primary

- Normal tissue samples.
- Labels built from mRNA, protein or phosphoprotein values (expression subtypes, protein clusters, immune scores). They are
  circular for one side of the test.
- Methylation and miRNA. They were tested in v222.
- TCGA. It has antibody arrays only.

---

## 4. Task list rule frozen before any label count is read

### 4.1 Driver candidates in priority order inside each cohort

| Cohort | Candidates (in order) |
|---|---|
| Lung adenocarcinoma | TP53 mut, KRAS mut, EGFR mut, STK11 mut, KEAP1 mut, CDKN2A del, NKX2-1 amp |
| Lung squamous | CDKN2A del, SOX2 amp, NFE2L2 mut, KMT2D mut, PIK3CA amp, TP53 mut |
| Kidney, clear cell | VHL mut, PBRM1 mut, SETD2 mut, BAP1 mut, KDM5C mut, CDKN2A del |
| Glioblastoma | EGFR amp, CDKN2A del, PTEN mut, TP53 mut, NF1 mut, PDGFRA amp |
| Uterus | PTEN mut, TP53 mut, CTNNB1 mut, ARID1A mut, PIK3CA mut, KRAS mut |
| Head and neck | TP53 mut, FAT1 mut, PIK3CA mut, NOTCH1 mut, CDKN2A mut, CCND1 amp, CDKN2A del |
| Pancreas | TP53 mut, SMAD4 mut, KRAS mut, CDKN2A mut, CDKN2A del |
| Breast | TP53 mut, PIK3CA mut, GATA3 mut, CDH1 mut, ERBB2 amp, CCND1 amp, MYC amp |
| Colon | APC mut, TP53 mut, KRAS mut, PIK3CA mut, BRAF mut, FBXW7 mut, SMAD4 mut |
| Ovary | CCNE1 amp, MYC amp, NF1 mut, RB1 mut, CDK12 mut, BRCA1 mut |

The lists for lung, kidney, glioblastoma, uterus, head and neck and pancreas are the v222 lists with VHL added for kidney and
two copy-number events added for head and neck and pancreas. The lists for breast, colon and ovary are new.

### 4.2 Clinical candidates in the same order for every cohort

1. Grade: low (G1 and G2) against high (G3 and G4), where the cohort records a grade.
2. Stage: early (I and II) against late (III and IV).
3. Nodal status: N0 against N1 or higher.

### 4.3 Count rules applied by script on label counts only

1. One tumor sample per patient, picked by the v220 A3 rule. A patient must have all three layers.
2. A cohort enters only if at least 80 patients have all three layers.
3. A task enters only if each class has at least 20 patients.
4. At most 6 driver tasks and at most 2 clinical tasks per cohort, taken in the order above.
5. Classes are binary. No other merges.
6. Kidney: clear cell only. Glioblastoma: IDH wild type and mutant are both kept (no split).
7. No task is dropped or added for any reason other than rules 1 to 5.

The script `scripts/labels_v225.py` prints counts only and writes `docs/v225/tasklist_v225.json` with a sha256 per label file.

Expected after the rules: 28 to 38 driver tasks and 8 to 14 clinical tasks in 9 or 10 cohorts **[estimate from mutation
rates in the first papers, not from the files]**.

Disclosure for the paper. Six of the ten cohorts were test cohorts in v220 or v222 with mRNA, methylation and miRNA and with
models trained on TCGA. Earlier project phases (ledger entries v85 to v191) used CPTAC protein in other pipelines. None of
those runs used these rows on these layers inside a cohort, and none used this task rule.

---

## 5. Rows and folds and metric

### 5.1 Rows from existing code with blocks renamed

| Row | What it is | Role |
|---|---|---|
| MRNA | `mrna_only_lr` (scripts/candidates_v204.py) | Pair A, expression side |
| LE3 | `late_equal` with heads for mRNA, proteome and phosphoproteome | Pair A, fused side, as in v222 |
| late_stack, ENET, L2C, XGB | The other multi-omic rows of scripts/run_simple_baselines_v193.py on the three blocks | Members of INT |
| INT | The row among LE3, late_stack, ENET, L2C and XGB with the best inner-CV macro-F1, picked inside each outer training fold | Pair B, fused side: the model a careful user would pick |
| ENET_M, L2C_M, XGB_M | ENET, L2C and XGB refit on the mRNA block alone (the refit path of v222 analysis 2a) | Members of INT_M |
| INT_M | The row among MRNA, ENET_M, L2C_M and XGB_M with the best inner-CV macro-F1, picked inside each outer training fold | Pair B, expression side |
| PROT, PHOS | The MRNA pipeline with the block swapped | H3 |
| LE2 | Late fusion of mRNA and proteome only | Secondary |
| LE3_shuf, INT_shuf | LE3 and INT with the proteome and phosphoproteome rows permuted across patients of the cohort. One permutation per task, seed 2026 plus the task index, drawn before the fold split | Negative control |

XGB runs on cuda on falcon A30, as in v217, v220 and v222. Every other row runs on CPU.

Why pair B is built this way. In v222 (RESULT_v222_curves C3) MRNA kept 0.956 and 0.960 of the score of INT at 10 and 25
percent of the training data, and the tie was not shown there. Those sizes are close to the cohort sizes here. But MRNA is
one fixed model and INT may pick among five, so that gap mixes two things: more layers and more model choice. Pair B gives
both sides the same choice of models, so only the layers differ.

### 5.2 Folds and tuning

- RepeatedStratifiedKFold, 5 folds, 5 repeats, seed 2026, inside each cohort. All 25 folds are used because the cohorts are
  small.
- Prefilter on the outer training rows only, as `bench_data_v193.prefilter`: median fill and top 20,000 features by variance
  per block.
- Missing values in the two protein layers: a protein is kept if it is measured in at least 70 percent of the outer training
  rows, a phosphosite if in at least 50 percent. The rule and the median fill use training rows only.
- Tuning as in the benchmark: RandomizedSearchCV, 20 settings, inner StratifiedKFold(3, shuffle, seed 2026 plus fold),
  scoring macro-F1.

### 5.3 Metric

For each row and task: pool the out-of-fold calls of one repeat (each patient is called once), take macro-F1, and average
over the 5 repeats. This is `s`. A score of 0 is set to 0.01. The mean of the 25 per-fold values is reported as a secondary
reading (S8). The pooled form is the primary because a test fold holds about 20 patients and can hold 4 of the smaller class.

---

## 6. Primary endpoint and bar (the only one that decides)

- Units: the tasks that pass section 4.3.
- Per task t: y_t(A) = log(s_MRNA(t) / s_LE3(t)) and y_t(B) = log(s_INT_M(t) / s_INT(t)).
- Estimate: mu = mean of y_t over tasks for each pair, each task weight 1. Reported as the ratio exp(mu).
- Standard error: CR2 cluster standard error with cohort as cluster, df = number of cohorts minus 1. The formula is the one
  in PREREG_v222_standard.md section 5.4.
- Test: TOST with delta = log(1 / 0.95) = 0.0513. Low side H0: mu at or below -delta. High side H0: mu at or above +delta.
  Each one-sided test at alpha 0.05.
- **The claim needs both pairs.** A verdict word is given only if its rule holds for pair A and for pair B. No alpha is
  split, because both must pass.
- Testable only if at least 30 tasks in at least 8 cohorts pass the count rules. Else the result is DESCRIPTIVE.

The margin 0.95 is the v222 margin and its reasons are in PREREG_v222_standard.md section 5.4. It is not set again here.
The margin 0.93 is a pre-set secondary reading (S1).

**Planning power (rough, from the formula, replaced by the pilot).** With 45 tasks in 10 cohorts, a task SD of the log ratio
of 0.07 and a cohort SD of 0.03, the standard error is about 0.014 and the low-side test has power of about 0.9 when the true
ratio is 1.0. With a task SD of 0.10 and a cohort SD of 0.04 the power is about 0.75. In v222 the outside task SD was about
0.03, but there the models were trained on several hundred TCGA patients. Here a model sees about 80 patients, so a larger
SD is expected **[assumption]**. One measured point exists: at 25 percent of the TCGA training data (v222 curves, 18 tasks in
9 cancers) the 90 percent interval of MRNA / LE was 0.995 to 1.058 and the low-side p was at or below 0.0013. So the low
side is likely to be testable here, and the high side may not be if two extra heads cost LE3 some score.

---

## 7. Controls

### 7.1 Negative controls

- NC1, shuffled layers. LE3_shuf and INT_shuf on every task. The ratio of a real fused row to its shuffled twin says whether
  the real layers add anything that reaches the fused model (S2).
- NC2, shuffled labels. One run per cohort with labels permuted inside the cohort, repeat 0 only. Every row must have a mean
  macro-F1 between 0.45 and 0.55 (kill rule K4).

### 7.2 Planted labels as a gate in the pilot

Only labels are planted. No feature value is changed, so the v219 fault (moved zeros) cannot happen.

For each cohort, on the patients with all three layers:
1. `z_M`: a random unit-length mix of the top 10 principal components of the scaled mRNA matrix.
2. Protein residual `r`: each protein minus its ridge prediction from the top 50 mRNA components, fit out of fold (5 folds).
3. `z_R` dense: a random unit-length mix of the top 10 principal components of `r`. `z_R` sparse: the mean of 20 random
   scaled columns of `r`.
4. Planted label: 1 if sqrt(1 - u) * z_M + sqrt(u) * z_R + e is above its 70th percentile, with e drawn from a normal
   distribution with mean 0 and SD 0.5, and both scores scaled to unit variance. u is the planted protein-only share: 0, 0.25, 0.5 and 0.75.
5. Three draws per cohort, share and kind (dense, sparse). Seeds 2026 plus a running index.

Rows MRNA, LE3, INT_M and INT. Folds of repeat 0. The gates read pair B.

- Gate G1 (no false alarm): at u = 0, at most 0.20 of the planted labels have INT_M / INT below 0.95.
- Gate G2 (can see the signal): at u = 0.5 with the dense kind, at least 0.80 of the planted labels have INT_M / INT below 0.95.
- The same two shares for pair A (MRNA / LE3) are reported next to them and are not gates.
- Reported, not a gate: the smallest u at which 0.80 of the planted labels are detected, for the dense and the sparse kind.
  This number goes in the paper as the size of protein-only signal the test could have seen. The v223 pilot found that
  linear rows miss few-gene signal, so the sparse kind is expected to be detected later than the dense kind, or not at all.
  The paper says so either way.

### 7.3 Natural positive control (descriptive)

Where a cohort's clinical table holds a published protein-based class label, the same rows are run on it and the ratio
INT_M / INT is reported. These labels are defined on protein data. They are a boundary of the claim, like the
methylation-defined labels of C6 and C7, and they are not part of the primary.

---

## 8. Outcomes and paper sentences checked in this order

x = tasks, y = cohorts, r = ratio, a to b = 90 percent interval. Each sentence gives the numbers for both pairs.

| Outcome | Rule (must hold for pair A and for pair B, unless stated) | Paper sentence |
|---|---|---|
| EQUIVALENT | TOST p below 0.05 | "On x tasks in y proteogenomic cohorts, gene expression alone matched fusion with the proteome and phosphoproteome within a 5 percent margin (same model: ratio r, 90 percent interval a to b; models picked by cross-validation: ratio r, interval a to b)." |
| NOT WORSE | Low-side p below 0.05 for both. High side not met for at least one | "On x tasks in y proteogenomic cohorts, gene expression alone was not worse than fusion with the proteome and phosphoproteome by more than 5 percent, and in [pair] it scored higher (ratio r, 90 percent interval a to b)." |
| PROTEIN ADDS | For at least one pair the upper end of the 90 percent interval is below 1.0 | "Fusion with the proteome and phosphoproteome scored above gene expression alone (ratio r, 90 percent interval a to b, x tasks in y cohorts). The layers after mRNA are the first exception that is not set by how the label is defined." |
| NOT SHOWN | Anything else | "With the proteome and phosphoproteome the tie could not be shown within a 5 percent margin (ratio r, 90 percent interval a to b, x tasks; the test could detect a protein-only share of u or more)." |
| DESCRIPTIVE | Fewer than 30 tasks or 8 cohorts | "On x tasks the ratio of gene expression alone to fusion with the proteome and phosphoproteome was r (interval a to b). Too few tasks passed the count rule for the pre-set test." |

Small cost reading. If the outcome is EQUIVALENT or NOT WORSE and, for one pair, the upper end of the 90 percent interval is below 1.0,
the sentence ends with "gene expression alone kept r of the fused score". This is the case seen in TCGA against the
cross-validation pick (0.982). It does not change the verdict word.

Effect on the story:
- EQUIVALENT or NOT WORSE: the title claim widens from "multi-omic late fusion" to the layers before and after mRNA. The
  abstract gains one sentence. The discussion may say that the tie covers five layers, with the labels and cohorts named.
- PROTEIN ADDS: the title keeps its v224 scope. The paper gains a section on where expression is not enough, led by this
  result, and the methylation exception moves behind it.
- NOT SHOWN or DESCRIPTIVE: one row in the table of all pre-registered tests and one Limitations sentence. The v224 story
  stays as it is.

Pilot outcomes (section 10) have their own sentences:
- Kill by K1: "A test of the proteome and phosphoproteome was planned and stopped before any score, because cohorts of about
  100 patients gave too little power for the pre-set margin."
- Kill by K2: "A test of the proteome and phosphoproteome was planned and stopped before any score, because a check with
  planted labels showed that the models could not detect protein-only signal at this cohort size."

---

## 9. Secondary endpoints that never change the verdict

- S1. Margin 0.93 reading of the primary.
- S2. Real against shuffled layers: mean log ratio LE3 / LE3_shuf and INT / INT_shuf, CR2 by cohort. H3 holds for a row if the
  lower end of the 90 percent interval is at or above 1.0. Also MRNA / LE3_shuf and INT_M / INT_shuf, which show what two
  blocks of noise cost each fused row.
- S2b. MRNA / INT, the v222 form of the second contrast, for a direct line to RESULT_v222_outside S7 and RESULT_v222_curves C3.
- S3. Single layers: PROT / MRNA and PHOS / MRNA, with intervals. Share of tasks where PROT or PHOS is above 0.55 macro-F1.
- S4. H2. The ratios of pair A and pair B in the stability set and in the signalling set, CR2 by cohort. A set is read only if it has at
  least 6 tasks in at least 4 cohorts. It is called an exception if the upper end of the 90 percent interval is below 1.0
  for pair B.
  Else the sentence is "no exception was shown for labels that act on protein stability (or on kinase signalling)".
- S5. By label kind: driver tasks alone and clinical tasks alone.
- S6. Tasks that some single layer predicts: tasks where MRNA or PROT reaches macro-F1 0.65. The filter uses one row from each
  side, so it does not favour either.
- S7. Leave-one-cohort-out range of the low-side p and the TOST p.
- S8. AUROC in place of macro-F1, and the mean of per-fold macro-F1 in place of the pooled form.
- S9. LE2 (mRNA and proteome only) as the fused side of pair A.
- S10. Large training size. For each label that passes rule 3 in at least 3 cohorts, train on all other cohorts that have the
  label and score on the cohort left out. Each layer is z-scored inside each cohort with no label, and only features present
  in every cohort are used. Same rows, same TOST, the cohort left out is the cluster. This answers the point that 100
  patients may be too few to learn from protein. Word "also holds with pooled training" only if the low-side p is below 0.05
  for both pairs with at least 20 units in at least 6 cohorts.
- S11. Cohorts outside the harmonised release. Candidates in order: uterus second cohort (Dou 2023 [R12]), lung
  adenocarcinoma from a second program (Soltis 2022 [R13]), lung adenocarcinoma from an East Asian cohort (Xu 2020 [R14]),
  liver (Gao 2019 [R15]), paediatric brain (Petralia 2020 [R16]), ovary with platinum response as the label (Chowdhury 2023
  [R10]). A cohort enters if open mRNA and proteome tables exist for at least 80 shared patients. The same task rule, rows
  and test apply. Their list is frozen in an addendum (Freeze 3) after the primary scoring run and they are scored once.
  Word "replicates" only if the low-side p is below 0.05 for both pairs with at least 12 tasks in at least 4 cohorts.
  Else descriptive. The ovary platinum label is reported on its own because it is the one label with a direct treatment
  stake.
- S12. Single-task exceptions. A task is flagged if INT_M / INT is below 0.95 and the 95 percent patient-bootstrap interval
  (10,000 resamples, seed 2026) is below 1.0 after a Holm step over all tasks. A flagged task is named in the paper as a
  protein exception only if the same label and cancer also has a ratio below 1.0 in S10 or S11. Else it is listed in the
  supplement as not checked.
- S13. Survival, descriptive. In cohorts with at least 30 deaths: ridge Cox on MRNA against late fusion of the three risk
  scores, same folds, C-index as two raw values. No verdict word.
- S14. Per-task table with all rows, patient-bootstrap intervals, class counts, cohort and label kind.

---

## 10. Kill pilot of under 1 week

The pilot takes about 50 CPU node-hours and 20 GPU-hours. It never fits a row with real protein layers on a real label. It can stop the plan before any such score exists.

| Step | What | Reads | Stop rule |
|---|---|---|---|
| P0 (2 days) | Downloads, sha256, sample overlap, label counts by section 4.3, TMT plex table, repeat of the literature search | Labels and sample sheets only | K0, K3, K6 |
| Freeze 1 | Task list, data hashes, code hashes, fold files, permutation seeds | | |
| P1 (2 days) | Noise of the test. MRNA, INT_M, LE3_shuf and INT_shuf on every task, repeats 0 and 1. Gives the task SD and cohort SD of y for both pairs under shuffled layers. Power from a copy of `scripts/power_v222.py` with the v225 task and cohort counts | Real labels, real mRNA, shuffled protein layers | K1 |
| P2 (2 days) | Planted gate of section 7.2. Shuffled-label check NC2 | Planted labels, real layers | K2, K4 |
| Freeze 2 | Pilot numbers, go or kill, no rule change | | |

- K0: fewer than 30 tasks or fewer than 8 cohorts pass the count rules. The primary would be DESCRIPTIVE. Stop and report to
  the lead before any fit.
- K1: the power of the low-side test at a true ratio of 1.0, margin 0.95, with the measured task SD and cohort SD, is below
  0.70 for either pair. Stop. No fused row with real layers is fit.
- K2: gate G1 or gate G2 of section 7.2 fails. Stop. A tie could not be told apart from a test that cannot see protein.
- K3: a cohort has fewer than 5,000 proteins that pass the 70 percent rule on all its patients, or has no phosphoproteome
  table. The cohort is dropped before Freeze 1 and logged. K0 is then checked again.
- K4: under shuffled labels a row has a mean macro-F1 outside 0.45 to 0.55. Stop until the cause is found. A code fix needs a
  new freeze.
- K5: CPU use passes 400 node-hours or GPU use passes 130 GPU-hours. Stop and report before more jobs.
- K6: plex leak (see L3). If a model on plex identity alone reaches balanced accuracy 0.60 for more than a quarter of the
  tasks, the folds of every task are rebuilt as plex-grouped folds before Freeze 1. This uses labels and plex ids only.

P1 shows the MRNA and INT_M scores on real labels. It does not show any score of a real fused row, so the contrast under
test stays unseen. The task list is frozen before P1, so no task can be dropped for its MRNA score.

No rescue after Freeze 2: no change of tasks, labels, rules, rows, settings, seeds, device, metric, statistic, margin or bar.
A failed fit is rerun with the same settings and never removed.

---

## 11. Leak checks

| # | Risk | Check |
|---|---|---|
| L1 | One patient in two folds | One tumor sample per patient. Duplicate check on per-gene z-scored mRNA inside each cohort (A1 rule, threshold 0.98) |
| L2 | Selection outside the fold | Every filter, fill, scaler and tuning step is fit on outer training rows only. Unit test: changing the test rows does not change the fitted model |
| L3 | TMT plex carries the label | Samples of one plex share a batch. Per task, a model on plex identity alone is scored (labels and plex ids only, before Freeze 1). Tasks at or above balanced accuracy 0.60 are marked. K6 sets when folds are grouped by plex. A plex-grouped run of the primary is always reported as a sensitivity reading |
| L4 | Circular labels | No label built from mRNA, protein or phosphoprotein values. The script refuses any label file not listed in `tasklist_v225.json` |
| L5 | Labels inside the feature tables | The harmonised tables were made with no label of this plan. Step 0 notes any step of the release that used a clinical field |
| L6 | Scores seen before the freeze | Fit scripts write out-of-fold calls and print no metric. Only `scripts/score_v225.py` computes a score. It refuses to run unless the Freeze 2 hash is in the ledger and every prediction file listed in the freeze exists. `--tasks` has no default |
| L7 | More columns look like more signal | LE3_shuf and INT_shuf (NC1) |
| L8 | A broken row | Shuffled labels (NC2). Unit test: LE3 with the two protein heads removed must equal MRNA exactly |
| L9 | A test that cannot fail | Planted gate, G1 and G2 |
| L10 | The same patient in two cohorts | For S10 and S11: duplicate check between every pair of cohorts of one cancer type |
| L11 | Missing values carry the label | Share of missing protein values per patient against the label, per task (labels and missing counts only). Tasks with AUROC at or above 0.65 are marked in S14 |
| L12 | Earlier looks at these cohorts | The disclosure of section 4.3 goes in Methods |

---

## 12. Why this test and what comes next if it stops

The three reviewer risks of the v224 lock and what this test does for each:
1. "This is known." For methylation and miRNA it is close to known. For the mass-spectrometry proteome and phosphoproteome in
   tumors the search found no such test, and the common view is that these layers add.
2. "The outside test is narrow." This adds 4 cohorts that v222 did not have, clinical labels by rule, two new layers and a
   fused model picked by cross-validation as part of the primary.
3. "The exception is circular and there is no mechanism." H2 names the labels where protein should win if it wins anywhere.
   A pass says that events after transcription are still read from transcripts. A fail gives an exception that is not true
   by construction.

It is not a repeat of v223. That pilot tried to measure a unique part for each label and found the per-label number does not
repeat. This test asks one pooled question with the v222 statistic, which was stable on 30 tasks.

Limits that will stay after any outcome:
- About 100 patients per cohort. S10 is the only reading with a large training set.
- One consortium for the primary. S11 is the only reading outside it.
- Bulk tissue. Nothing here speaks to single cells.
- Simple models. No deep fusion row is in the primary.

Ranked next steps if this plan stops at K0, K1 or K2 (each needs its own pre-registration):
1. The pooled-training design of S10 as its own primary test.
2. Therapy response in trial cohorts with mRNA and DNA features (checkpoint blockade cohorts and neoadjuvant breast cohorts).
   The known result that mutation burden adds to expression for checkpoint blockade makes this a likely exception, not a tie.
3. Write the v224 paper as it is.

---

## 13. Order of work with commit points and ledger rows

| Step | What | Commit |
|---|---|---|
| 1 | This file | "v225 pre-registration: protein layer test" |
| 2 | P0: downloads, hashes, label counts, plex table, search repeat. `docs/STEP0_v225.md` | step 0 commit |
| 3 | Freeze 1: `docs/FREEZE_v225.md` with the task list hash, data hashes, code hashes, fold hashes and seeds | Freeze 1 commit, hash in the ledger |
| 4 | P1 and P2. `docs/RESULT_v225_pilot.md` with K1, K2 and K4 | pilot commit |
| 5 | Freeze 2: go or kill. No rule change | Freeze 2 commit, hash in the ledger |
| 6 | Fits on tinkercliffs CPU and falcon A30 (run the gpu-queue-pick check first and log it). Prediction files only | |
| 7 | One scoring run. `docs/RESULT_v225.md` | result commit |
| 8 | Freeze 3 and the S11 cohorts, scored once | addendum commit |

Ledger rows to add (the next free number after E70 on the server):

| E | What | Status |
|---|---|---|
| E71 | v225 pre-registration commit | planned |
| E72 | v225 step 0 (P0): downloads, hashes, label counts, plex table | planned |
| E73 | v225 Freeze 1 | planned |
| E74 | v225 pilot P1: noise under shuffled layers and power | planned |
| E75 | v225 pilot P2: planted gate and shuffled-label check | planned |
| E76 | v225 Freeze 2, go or kill | planned |
| E77 | v225 fits, CPU rows (tinkercliffs) | planned |
| E78 | v225 fits, XGB (falcon A30) | planned |
| E79 | v225 one scoring run, primary and S1 to S10, S12 to S14 | planned |
| E80 | v225 Freeze 3 and S11 cohorts | planned |

---

## 14. Compute

Per-fold times are estimates from the stored timings in PREREG_v222_standard.md section 1 (3 to 6 minutes for all simple
rows at 400 to 500 patients). At about 100 patients a fold should take 1 to 3 minutes. The pilot measures it.

| Block | CPU node-hours (16 cores) | GPU-hours (falcon A30) | Where |
|---|---|---|---|
| P0 downloads and label build | 2 | 0 | ARC login node for downloads, Deepmed2 for labels |
| P1 noise under shuffled layers (about 45 tasks, 10 folds) | 25 | 9 | tinkercliffs CPU, falcon A30 |
| P2 planted gate (about 210 labels, 5 folds) and shuffled labels | 25 | 11 | tinkercliffs CPU, falcon A30 |
| Primary rows (about 45 tasks, 25 folds, real rows, mRNA-only rows and shuffled twins) | 135 | 50 | tinkercliffs CPU, falcon A30 |
| S10 pooled training | 25 | 10 | tinkercliffs CPU, falcon A30 |
| S11 outside cohorts | 58 | 15 | tinkercliffs CPU, falcon A30 |
| S13 survival and bootstrap intervals | 20 | 0 | tinkercliffs CPU |
| Total | about 290 (cap 400) | about 95 (cap 130) | |

Download size is about 10 to 20 GB **[estimate]**. Long jobs run in named tmux sessions or as Slurm jobs with per-task result
files, and a finished task is skipped on restart.

INT and INT_shuf need XGB, so the pilot also uses falcon A30. Every XGB fit in the pilot and in the primary runs on cuda, so
the device never differs between a real row and its shuffled twin.

---

## 15. What this round cannot show

- That protein holds no biology beyond mRNA. The test is about predicting patient labels, with these models, at these sizes.
- Anything about labels defined on protein data. They are left out by rule.
- Anything about single proteins as markers. S12 can name a task, not a marker.
- That the result holds for cohorts of many hundreds of patients with protein data. No such open cohort is in the plan.
- A cost number. The paper may say which assay was enough. It may not give a price.

---

## References

Each entry gives first author, year, title and PubMed id. No venue is named.

- [R1] Crawford 2022. Widespread redundancy in -omics profiles of cancer mutation states. PMID 35761387.
- [R2] Goncalves 2022. Pan-cancer proteomic map of 949 human cell lines. PMID 35839778.
- [R3] Wang 2017. Proteome profiling outperforms transcriptome profiling for coexpression based gene function prediction. PMID 27836980.
- [R4] Yang 2020. Community assessment of the predictability of cancer protein and phosphoprotein levels from genomics and transcriptomics. PMID 32710834.
- [R5] Upadhya 2022. Experimental reproducibility limits the correlation between mRNA and protein abundances in tumor proteomic profiles. PMID 36160043.
- [R6] Li 2023a. Proteogenomic data and resources for pan-cancer analysis. PMID 37582339.
- [R7] Li 2023b. Pan-cancer proteogenomics connects oncogenic drivers to functional states. PMID 37582357.
- [R8] Chen 2019. Pan-cancer molecular subtypes revealed by mass-spectrometry-based proteomic characterization of more than 500 human cancers. PMID 31831737.
- [R9] Zhang 2022. Proteogenomic characterization of 2002 human cancers reveals pan-cancer molecular subtypes and associated pathways. PMID 35562349.
- [R10] Chowdhury 2023. Proteogenomic analysis of chemo-refractory high-grade serous ovarian cancer. PMID 37541199.
- [R11] Lindgren 2021. Simplified and unified access to cancer proteogenomic data. PMID 33560848.
- [R12] Dou 2023. Proteogenomic insights suggest druggable pathways in endometrial carcinoma. PMID 37567170.
- [R13] Soltis 2022. Proteogenomic analysis of lung adenocarcinoma reveals tumor heterogeneity, survival determinants, and therapeutically relevant pathways. PMID 36384096.
- [R14] Xu 2020. Integrative proteomic characterization of human lung adenocarcinoma. PMID 32649877.
- [R15] Gao 2019. Integrated proteogenomic characterization of HBV-related hepatocellular carcinoma. PMID 31585088.
- [R16] Petralia 2020. Integrated proteogenomic characterization across major histological types of pediatric brain cancer. PMID 33242424.

Every id and title above was checked against its PubMed record on 2026-12-03.
