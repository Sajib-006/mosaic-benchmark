# Pre-registration v222: standard benchmark analyses (learning curves, missing omics, runtime, wider outside-TCGA test)

Status: plan, 2026-11-23. Planner only. No model was fit and no outside label was read for this file.
Purpose: answer reviewer risk 3 of docs/STORY_LOCK_v222.md ("TCGA-heavy; sample-size, runtime, missing-omic and extra-method analyses
never run"). Analysis 4 is the one confirmatory test. Analyses 1 and 2 have pass bars but are secondary. Analysis 3 is descriptive.
Analysis 5 is optional.

Read for this file: docs/STORY_LOCK_v222.md, docs/PAPER_PLAN_analysis.md (section 4, A5 to A9), docs/LIT_related_analysis_papers.md,
docs/RESULT_stats_v218.md, docs/RESULT_v217_mechanism_panel.md, docs/RESULT_v220_transfer.md, docs/PREREG_v220_transfer.md,
docs/STATUS_v220.md, docs/EXPERIMENT_LEDGER.md (server copy, last row E44), scripts/bench_data_v193.py, scripts/run_simple_baselines_v193.py,
scripts/candidates_v204.py (`mrna_only_lr`), scripts/pilot_harness_v204.py, scripts/run_deep_baselines_v193.py, scripts/build_fresh_v208.py,
scripts/build_mech_v217.py, scripts/check_labels_v214.py, scripts/check_labels_v217.py.

Checks made for this file (no model, no outside label):
- Deepmed2, read only: set counts (n, smallest class, coverage of all three omics) from `data/raw/bench_v192/sets/counts*.json`;
  per-row tuning times from stored `folds.csv` files; list of stored label-budget runs; methylation files per TCGA study
  (`data/raw/bench_v192/meth/`: gbm, kirc, laml, luad, lusc, skcm present); R present, mixOmics not installed.
- GDC API (file metadata only, 2026-11-23): CPTAC-3 tumour cases with STAR counts, methylation beta and miRNA files: kidney 255,
  uterus 239, lung adenocarcinoma 229, brain glioma 200, skin melanoma 168, myeloid leukaemia 150, stomach 149, pancreas 141,
  lung squamous 107, head and neck sites about 110. CPTAC-2 has no methylation files (so CPTAC-2 breast and colon cannot enter).
- cBioPortal study list (names only): `luad_cptac_gdc`, `lusc_cptac_gdc`, `rcc_cptac_gdc`, `brain_cptac_gdc`, `uec_cptac_gdc`,
  `ohnca_cptac_gdc`, `pancreas_cptac_gdc`, `breast_cptac_gdc`, `coad_cptac_gdc`, `ovary_cptac_gdc` exist. No stomach, skin or AML GDC study.
- Power: `scripts/power_v222.py` (new; reads only the v220 result table and `paper/numbers/mrna_vs_le.csv`).

Writing rules: plain words, short sentences, no em dashes, no journal or conference names, and paper sentences use ratios or two
raw values, never signed point differences.

---

## 0. Short answer

| # | Analysis | Question | Design in one line | Decision rule | Compute | Where |
|---|---|---|---|---|---|---|
| 1 | Learning curves | Does the mRNA-only tie with late fusion hold at every training size? | 18 non-circular TCGA tasks, folds 0 to 9, nested 10, 25, 50, 75, 100 percent of each training fold; LE, ENET, XGB, L2C, MRNA, SVM, late_stack, best_simple; deep rows MMDynamics, TabPFN-Wide, CMGL on 4 tasks | TOST at each size (margin 0.95 to 1.053) plus a slope test | CPU 45 to 60 node-h; GPU 20 to 25 h | tinkercliffs CPU; falcon for deep |
| 2 | Missing omics | How much does each row lose when one omic is missing at test time, and does training on all patients help? | 2a: 63 TCGA tasks, folds 0 to 4, mask or drop each omic at test time, plus refit on the omics left; 2b: tasks with all-three coverage below 0.90, train on complete-case vs all labelled patients, same test patients | Descriptive, one positive control | CPU 80 to 90 node-h | tinkercliffs CPU |
| 3 | Runtime and memory | What does each row cost? | 3 task sizes, all 11 classifiers, 2 folds, exclusive nodes | Descriptive | GPU up to 16 h; CPU 4 node-h | falcon A30 exclusive; tinkercliffs exclusive |
| 4 | Wider outside-TCGA test (confirmatory) | Does mRNA alone tie three-omic late fusion outside TCGA? | 30 to 45 new tasks in up to 10 CPTAC-3 cohorts (6 new cohorts), rows trained on TCGA, scored once outside | TOST on mean log ratio, margin 0.95, CR2 cluster SE by cohort, alpha 0.05 | GPU 45 to 55 h; CPU 10 h; 25 to 35 GB download | ARC (login node for downloads); falcon A30 |
| 5 | One more method | Does a widely used supervised integration method change the picture? | DIABLO (mixOmics block.splsda), 42 benchmark tasks, folds 0 to 9 | Descriptive, safety rule vs LE | CPU 40 to 80 node-h | tinkercliffs CPU |

Total: about 65 to 95 GPU-hours (cap 150) and about 175 to 245 CPU node-hours (16 cores each, about 2,800 to 3,900 core-hours).
Ledger rows E45 to E63. The analysis 4 test (statistic, margin, bar, task rules) is fixed in this file, which is committed before any
outside label of a new cohort is read. The task list is frozen in FREEZE_v222_outside.md before any outside omic file is
harmonised against a model and before any prediction exists.

---

## 1. Shared facts the designs rest on

- Rows (code unchanged unless named): LE `late_equal`, late_stack, ENET `enet_concat`, L2C `l2_concat`, XGB `xgboost`, SVM `svm_rbf`,
  best_simple (inner-CV pick) from `scripts/run_simple_baselines_v193.py`; MRNA `mrna_only_lr` from `scripts/candidates_v204.py`
  through `scripts/pilot_harness_v204.py`; deep rows MMDynamics, MOGONET, CMGL, TabPFN-Wide from `scripts/run_deep_baselines_v193.py`.
- Data: `data/raw/bench_v192/sets/<task>.npz` (mRNA EB++ RSEM log2, 450K beta, PanCanAtlas miRNA log2; complete-case: every patient
  has all three omics, built as the intersection in `build_bench_v192.py`, `build_fresh_v208.py`, `build_mech_v217.py`).
- Folds: `artifacts/bench_v193/folds/<task>.json`, RepeatedStratifiedKFold 5 x 5, seed 2026. Folds 0 to 4 are repeat 0 (each patient
  tested once); folds 0 to 9 are repeats 0 and 1 (as v217).
- Prefilter: `bench_data_v193.prefilter` on the outer training rows only (median fill, top 20,000 variance per omic). Supervised
  selection (ANOVA top-k) sits inside each pipeline, so it is refit in every inner fold.
- Tuning: RandomizedSearchCV, 20 settings, inner StratifiedKFold(3, shuffle, seed 2026 + fold), scoring macro-F1.
- Unit test known from the code: LE with the methylation and miRNA heads removed uses the same pipeline, grid, inner split and
  search seed as `mrna_only_lr`. Its predictions must equal MRNA exactly. Analyses 1 and 2 use this as a check.
- Stored timings (Deepmed2 and falcon, shared nodes, bookkeeping only): median tuning time per fold on 400 to 500 patients is
  ENET 30 to 90 s, L2C 4 to 35 s, LE 9 to 30 s, SVM 4 to 10 s, XGB 45 to 200 s (cuda), MRNA 8 to 30 s; MMDynamics 100 to 350 s,
  CMGL 10 to 60 s. A full fold of all simple rows plus MRNA is about 3 to 6 minutes.
- Earlier label-budget runs exist for lgg and brca_tcga at 10 and 25 percent (`artifacts/bench_v193/simple/*_lf10`, `*_lf25`, and
  CMGL and MMDynamics). They used the non-nested `subsample`. Their numbers were not read for this plan. They are not reused.
- TCGA tie today: mean ratio MRNA / LE 1.002 over 41 tasks, SD of the log ratio 0.0555, 5th to 95th percentile 0.928 to 1.084,
  middle half 0.978 to 1.026 (`paper/numbers/mrna_vs_le.csv`). Outside v220: 10 tasks, mean ratio 1.028, SD of the log ratio 0.091
  (0.049 on the 6 non-grade tasks; grade tasks have low macro-F1 and swing most).

---

## 2. Analysis 1: learning curves

### 2.1 Question
Gene expression alone ties three-omic late fusion at full training size. Does the tie hold at every training size, or does
integration help only when many patients are available (or only when few are)? Secondary: do deep rows lose more at small n than
tuned simple rows (the pattern other benchmarks report)?

### 2.2 Task set (fixed now by rule)
Rule: TCGA tasks from the 42-task benchmark and the 23 v217 tasks that (a) are not circular, (b) have n of at least 300, and (c) have a
smallest class of at least 60 patients. Circular = the label is defined from one of our omics (methylation clusters m_*_meth,
r_*_meth, r_blca_hyper, r_blca_hypo; mRNA clusters m_thca_mrna, r_ucec_mrna, r_lihc_mrna; RNA-derived subtypes hnsc, brca_tcga).
ROSMAP and the MOGONET brca set are not TCGA tasks and are out.
Reason: (b) and (c) make the 10 percent cell usable (a training fold holds 80 percent of n, so a class of 60 gives about 5 training
patients at 10 percent); (a) keeps the curve from showing only how a label was defined. The rule was applied to the stored counts,
not to any score.

Result of the rule (18 tasks, 9 cancers): d_blca_e2f3, d_lgg_codel, d_lihc_8p, f_blca_tp53, kipan, lgg, m_blca_cdkn2a, m_blca_pap,
m_hnsc_ccnd1, m_hnsc_grade, m_lgg_idh, m_prad_pten, r_brca_lobular, r_hnsc_cdkn2a, r_hnsc_sox2, r_stad_grade, r_ucec_grade, ucec.
Classes come from the frozen class rule (PREREG_v217 section 1.1) and are listed in the result. Most tasks are copy-number or
mutation labels (driver) or grade and histology labels (expression); ucec is the one design-set subtype. lgg had earlier 10 and 25
percent runs (section 1); it stays in by the rule and this is disclosed.

### 2.3 Design
- Sizes: f in {0.10, 0.25, 0.50, 0.75, 1.00} of each outer training fold. Folds 0 to 9. Test rows are never changed.
- Nested and stratified subsets. New function `subsample_nested(tr, y, f, seed)` in a new file `scripts/curves_v222.py` (the shared
  `bench_data_v193.subsample` is not changed): per fold and class, one fixed random order of that class's training patients
  (numpy default_rng(2026 + fold)); keep the first max(3, round(f x n_class)). So the 10 percent set sits inside the 25 percent set,
  and so on. This lowers noise between sizes. At f = 1 the function returns the training rows unchanged.
- Everything that learns from data is fit on the kept rows only: prefilter, ANOVA top-k, scaler, inner CV and the final fit.
- A cell (task, size, fold) is scored only if every class has at least 5 kept training patients. A cell missing in any fold makes
  the (task, size) cell "not scored". Expected: all cells at 25 percent and above; most at 10 percent.
- Simple rows: all rows of `run_simple_baselines_v193.py` plus MRNA, each size in the same job, XGB on CPU (`device='cpu'`) for every
  size. The 100 percent cell is recomputed, not copied from stored runs, so all sizes share one device.
- Deep rows: MMDynamics, TabPFN-Wide and CMGL on the curve tasks that have stored deep rows in `artifacts/bench_v193/deep`
  (kipan, lgg, ucec, f_blca_tp53), same sizes and folds, same grids as v193. MOGONET is left out (slowest wrapper, and MMDynamics
  covers the same family). One card type for all deep cells (section 7).
- Output: `artifacts/curves_v222/<task>/f<size>/folds.csv` and predictions, written per fold (restartable).

### 2.4 Endpoints
- Per (task, size): y = log(macro-F1 of MRNA / macro-F1 of LE), mean over the scored folds.
- **C1 tie at each size.** TOST on the mean of y over tasks at that size, margin delta = log(1 / 0.95) = 0.0513 (ratio band 0.95 to
  1.053, the same margin as analysis 4, section 5.4), CR2 cluster standard error with cancer as cluster, df = number of cancers
  minus 1, alpha 0.05 for each one-sided test. "Tie at every size" needs a pass at all five sizes (all must pass, so no correction).
- **C2 trend.** Per task, OLS slope of y on log2(f) over the scored sizes. Mean slope over tasks, CR2 by cancer, two-sided p.
- **C3 integration pick.** Same as C1 with LE replaced by INT = the row among LE, ENET, XGB and L2C with the highest inner-CV
  macro-F1 in that fold (no hindsight).
- **C4 deep rows (descriptive).** Per deep row and size, ratio of its macro-F1 to the best tuned simple row (best_simple, inner-CV
  pick), 4 tasks.
- **C5 by class (descriptive).** C1 and C2 split by driver, expression, epigenetic.
- Power (from section 5.5 table, nearest row 20 tasks and 8 clusters): about 0.83 if the per-task SD of y is 0.06 and about 0.42 if
  it is 0.09. Small sizes will be noisier. So a miss at 10 percent is weak evidence. This is why analysis 1 is secondary.

### 2.5 Outcomes and paper sentences
| Outcome | Rule | Paper sentence |
|---|---|---|
| Tie at every size | C1 passes at all 5 sizes | "Gene expression alone matched three-omic late fusion at every training size from 10 to 100 percent (ratio x to y over 18 tasks)." |
| Integration helps only at large n | C1 fails at 100 percent and the C2 slope is negative with p below 0.05 | "Late fusion pulled ahead of gene expression alone only with the largest training sets (ratio x at full size, y at 10 percent)." |
| Integration helps only at small n | C1 fails at 10 or 25 percent with the mean ratio below 0.95, C1 passes at 100 percent, C2 slope positive with p below 0.05 | "Late fusion helped when training sets were small (ratio x at 10 percent) and the benefit was gone at full size (ratio y)." |
| mRNA better at small n | mean ratio above 1.053 at 10 or 25 percent, C2 slope negative with p below 0.05 | "With few training patients, gene expression alone scored higher than late fusion (ratio x at 10 percent), and the two met at full size." |
| Not settled | anything else | "Gene expression alone and late fusion stayed close at all sizes (ratio x to y), but the test could not show a tie at the smallest sizes." |
Deep rows (C4): "At 10 percent of the training data the deep models kept x to y of the best tuned simple model's score, against
a to b at full size." No pass bar.

### 2.6 Leak checks and kill rules
- L1a: every kept row is in the outer training rows; test rows of each fold equal the stored fold file; asserted in code.
- L1b: shuffled-label control. One task (r_hnsc_cdkn2a), 25 percent, folds 0 to 2, training labels shuffled: every row must be
  within 0.05 of the chance macro-F1 (computed by the same shuffle on test labels). Above that: stop, look for a leak.
- L1c: at 100 percent, LE, L2C, SVM and MRNA must equal the stored fold 0 macro-F1 within 1e-6 (same code, CPU); ENET within 0.01
  (saga has no seed, v220 A8); XGB is CPU here and cuda in the stored runs, so it is reported, not checked.
- L1d: LE without the methylation and miRNA heads equals MRNA exactly at every size (section 1).
- K1: L1a, L1b, L1c or L1d fails: stop, fix, rerun from scratch.
- K2: more than 25 percent of (task, 10 percent) cells are not scored: the 10 percent size leaves C1 and C2 and is reported as
  descriptive. Decided by counts only.
- K3 compute: if the first 3 tasks take more than twice the estimate, folds 5 to 9 are dropped for the remaining tasks (folds 0 to
  4 kept) before any score is read. Logged.
- K4: TabPFN-Wide above 15 minutes per fold on the chosen card, or out of memory: TabPFN-Wide leaves the curves; logged.

---

## 3. Analysis 2: missing omics

### 3.1 Questions
2a. A user trained a model on three omics, but a new patient lacks one. How much does each row lose?
2b. Many TCGA patients lack one omic, and our sets drop them. Does training on all labelled patients help, scored on the same
complete-case test patients?

### 3.2 Design 2a: test-time loss
- Tasks: the 42 benchmark tasks without ROSMAP and the MOGONET brca set (40 TCGA tasks), plus the 23 v217 tasks: 63 tasks.
- Folds 0 to 4 (one repeat: every patient tested once). Rows LE, ENET, L2C, XGB (CPU), MRNA.
- Conditions at test time, one model fit per fold: full; drop methylation; drop miRNA; drop mRNA; drop methylation and miRNA.
- How each row meets a missing omic (fixed now):
  - mask (all rows): the missing block of the test patients is set to NaN before the prefilter step, so it gets the training median
    (the prefilter's own fill rule), then the fitted pipeline predicts. This is what a user gets with no special handling.
  - drop (LE only): the head of the missing omic is left out of the equal average. LE heads are tuned one by one, so this equals a
    refit without that omic. LE-drop is LE's main reading; LE-mask is reported next to it.
  - refit (ENET, L2C, XGB): the row is refit on the omics that are left (same grid, same inner folds). This is the best case: a user
    who knew in advance. It is the reference for the mask loss.
  - MRNA: unchanged when methylation or miRNA is missing; "cannot run" when mRNA is missing.
- Endpoint: share kept = macro-F1 in the condition / macro-F1 full, per row, task and condition (mean over folds); mean over tasks;
  split by mechanism class and by circular flag.
- Positive control P2 (pre-set, expected to pass by construction): for LE-drop methylation, share kept on epigenetic tasks is lower
  than on driver and expression tasks (one-sided Mann-Whitney over tasks, p below 0.05). Circular tasks are labelled in every table.
  If it fails, the masking code is suspect: stop and check.
- Descriptive reading fixed now: "loses most when X is missing" = the condition with the lowest mean share kept, per row.

### 3.3 Design 2b: complete-case vs all-patient training
- Task rule: tasks whose labelled patients with all three omics are below 0.90 of all labelled patients, and with at least 30 more
  labelled patients who have mRNA plus at least one other omic, or mRNA alone. From stored counts: r_ucec_meth 0.678, r_stad_lauren
  0.803, r_brca_lobular 0.687, r_ucec_mrna 0.657, r_ucec_grade 0.78, r_stad_grade 0.825. The build step computes the same number for
  the design sets ucec, stad, coadread, kipan, lgg, prad and hnsc (no coverage stored) and adds any that pass. Expected 6 to 9 tasks.
  r_ucec_meth and r_ucec_mrna are circular and flagged.
- New builder `scripts/build_allpat_v222.py` (labels and omics only, no model): for each task, adds labelled patients from the same
  label file (`data/mech_v217/cand_labels*.csv.gz` or the v208 label code) who have mRNA and are missing one or both other omics.
  Writes `sets/a_<task>.npz` with NaN for missing blocks and a per-patient omic mask. Test folds: the stored complete-case fold file,
  unchanged. Each added patient is put into the training part of every fold. No added patient is ever a test patient.
- Rows and training on the all-patient pool: LE heads each train on the patients that have that omic; MRNA trains on all patients
  with mRNA; ENET, L2C and XGB (CPU) get the training-median fill for missing blocks. Folds 0 to 9. Complete-case runs are
  recomputed in the same job (same device).
- Endpoint: ratio all-patient / complete-case macro-F1 per row and task (mean over folds), with a paired bootstrap over folds.
  Reading fixed now: "helps" if the mean ratio over tasks is at least 1.01 and its 95 percent bootstrap interval is above 1.
  Also: MRNA trained on all mRNA patients vs LE trained on complete cases (two raw values).

### 3.4 Paper sentences
- 2a: "When one omic was missing at test time, late fusion kept x of its score without methylation, y without miRNA and z without
  mRNA; concatenated models kept a, b and c when the missing block was filled with training medians, against d, e and f when refit
  on the omics left."
- 2a, if mRNA loss is largest for all rows: "Losing gene expression cost every model more than losing methylation or miRNA."
  Otherwise: "The omic whose loss cost most differed by model: X for ..., Y for ...".
- P2: "Losing methylation hurt mostly on epigenetic labels (share kept x vs y), as expected for labels defined by methylation."
- 2b helps: "Training on all labelled patients, including those missing an omic, raised the score by a factor of x on y of z tasks."
  2b does not help: "Adding patients who lacked one omic did not raise the score (ratio x, interval a to b)."

### 3.5 Leak checks and kill rules
- L2a: the full condition reproduces the stored fold scores (same rules as L1c). LE-drop of both methylation and miRNA equals MRNA
  exactly.
- L2b: masking touches only test rows; the training matrix hash is the same in all conditions of a fold (asserted).
- L2c: in 2b, no added patient id is in any test fold and every test fold equals the stored fold file (asserted); added patients
  come only from the label file, never chosen by score.
- K1: any L2 check fails: stop and fix. K2: P2 fails: stop and check the masking code before any other 2a number is read.
- K3 compute: if 2a passes twice its estimate after 10 tasks, the refit arm is cut to ENET and L2C (XGB refit dropped) for the rest.
  Decided by time only, logged.

---

## 4. Analysis 3: runtime and memory (descriptive)

- Rule from the poster plan: times from shared nodes cannot be used as the paper's runtime. So one exclusive job per cluster.
- Tasks: three sizes, chosen now: f_paad_grade (173 patients), ucec (398), kipan (641).
- Rows: all 11 classifiers of the benchmark (LE, late_stack, ENET, L2C, XGB, SVM, MRNA; MMDynamics, MOGONET, CMGL, TabPFN-Wide)
  plus DIABLO if analysis 5 runs. Folds 0 and 1.
- Measured per row and fold: wall time for tuning, one final fit and prediction (already logged by the runners); peak resident
  memory (`resource.getrusage` max RSS, per row in its own process); peak GPU memory (`torch.cuda.max_memory_allocated`, and
  nvidia-smi peak for XGB). Thread counts fixed and logged (simple rows 16 cores; deep rows 1 GPU and 8 cores).
- Where: CPU rows on one exclusive tinkercliffs normal_q node; GPU rows (deep rows and a cuda XGB row) on one exclusive falcon A30
  node. Same card for all GPU rows.
- Also reported (labelled "shared nodes, for scaling only"): time per cell from analyses 1 and 2 against training size.
- Paper sentence: "On one exclusive node, tuning and fitting a fold took x s for late fusion and y s for gene expression alone,
  against a to b s for the deep models, which also needed up to c GB of GPU memory."
- Leak check: none needed (no score is used). Check: the scores of the timing runs equal the stored fold scores (same rule as L1c),
  so the timed code is the benchmarked code.
- Kill rule: an exclusive node not started within 48 hours: run with `--exclusive` dropped but one job per node, and say so.

---

## 5. Analysis 4: wider outside-TCGA test of the mRNA-only tie (confirmatory)

### 5.1 Question
Trained on TCGA and scored once on cohorts outside TCGA, does gene expression alone (MRNA) tie three-omic late fusion (LE)?
v220 met a loose tie rule on 10 tasks (mean ratio 1.028), but that rule was not an equivalence test and 10 tasks in 4 cohorts give
little power. Under the v222 test those 10 tasks give TOST p 0.17 (descriptive; they are already seen and are not in the primary).

### 5.2 New outside tasks (rules fixed now, before any label count is read)
Cohorts: the four v220 cohorts (CPTAC-3 UCEC, stomach, head and neck, pancreas) with new labels, plus six new CPTAC-3 cohorts that
have all three omics in GDC: lung adenocarcinoma (229 cases), lung squamous (107), kidney (255; clear cell only), brain (200;
glioblastoma only), skin melanoma (168), acute myeloid leukaemia (150). CPTAC-2 breast and colon have no methylation and cannot
enter.

TCGA side: new TCGA sets `t_<cancer>_<label>` built with the v208 and v217 code (`build_fresh_v208.omics`, `blocks`,
`meth_from_cache`, complete-case), TCGA studies luad, lusc, kirc, gbm, skcm, laml, ucec, stad, hnsc, paad. TCGA label sources: the
same code paths as earlier tasks: mutation labels as for f_blca_tp53 and f_paad_tp53 (gene-level non-silent calls), copy-number
labels as for the v217 r_* driver tasks (PanCanAtlas GISTIC discrete calls via cBioPortal, -2 del, 2 amp), grade from the TCGA-CDR
`histological_grade`.

Outside label sources: mutation = cBioPortal `<study>_cptac_gdc` mutation profile where the study exists (lung adenocarcinoma,
lung squamous, kidney, brain, UCEC, head and neck, pancreas); GDC open masked somatic mutation files of CPTAC-3 for stomach,
melanoma and AML. A gene counts as mutated for the same variant classes as the TCGA non-silent call (missense, nonsense, frameshift,
in-frame indel, splice site, translation start, nonstop). Patients without a mutation profile are dropped. Copy number = cBioPortal
GDC discrete calls, as v220 (-2 del, 2 amp, else not). Grade = GDC `tumor_grade`, as v220.

Candidate list, in priority order inside each cohort (at most 6 tasks per cohort enter, taken in this order after the count rules):

| Cohort | Candidates (in order) |
|---|---|
| Lung adenocarcinoma | TP53 mut, KRAS mut, EGFR mut, STK11 mut, KEAP1 mut, CDKN2A del, NKX2-1 amp |
| Lung squamous | CDKN2A del, SOX2 amp, NFE2L2 mut, KMT2D mut, PIK3CA amp, TP53 mut |
| Kidney, clear cell | PBRM1 mut, SETD2 mut, BAP1 mut, KDM5C mut, CDKN2A del, grade (G2, G3, G4 as classes) |
| Brain, glioblastoma | EGFR amp, CDKN2A del, PTEN mut, TP53 mut, NF1 mut, PDGFRA amp |
| Skin melanoma | BRAF mut, NRAS mut, NF1 mut, TP53 mut, ARID2 mut |
| AML | FLT3 mut, NPM1 mut, DNMT3A mut, TP53 mut, RUNX1 mut, IDH2 mut |
| UCEC | PTEN mut, TP53 mut, CTNNB1 mut, ARID1A mut, PIK3CA mut, KRAS mut |
| Stomach | TP53 mut, ARID1A mut, PIK3CA mut, CDH1 mut |
| Head and neck | TP53 mut, FAT1 mut, PIK3CA mut, NOTCH1 mut, CDKN2A mut |
| Pancreas | TP53 mut, SMAD4 mut, KRAS mut, CDKN2A mut |

Count rules (applied by script, label counts only):
1. One tumour sample per patient, chosen as v220 A3. Outside patients must have all three omics.
2. TCGA side: complete-case n of at least 150 and each class at least 25 patients (v217 rule). A TCGA study below 150 complete-case
   patients drops the whole cohort (likely for GBM, where TCGA 450K and miRNA-seq cover few tumours).
3. Outside side: each class at least 15 patients and at least 60 patients in all. This is stricter than v220 (10), because small
   classes made the outside macro-F1 swing most and the power depends on that swing.
4. Kidney: clear cell only on both sides (TCGA KIRC; CPTAC `primary_diagnosis` clear cell). Brain: glioblastoma only on the CPTAC side.
5. Classes are binary (mut vs not, amp vs not, del vs not) except kidney grade. No other merges.
6. No task that v220 scored (CCND1, SOX2 and CDKN2A del in head and neck, CDKN2A del in pancreas, grade and MSI in UCEC, stomach,
   head and neck and pancreas, UCEC subtype) can enter.
Expected after the rules: 30 to 45 tasks in 8 to 10 cohorts. All are driver class under the frozen class rule except kidney grade
(expression).

Disclosure (goes in the paper): CPTAC lung adenocarcinoma, kidney, glioblastoma, UCEC, stomach and head and neck were looked at in
earlier phases with older pipelines (v52 to v188; kidney in v175; head and neck TP53, CDKN2A and FAT1 mutation and pancreas KRAS in
v133). None of those runs used the five rows in their current form, and none used the v222 label rules.

### 5.3 Harmonisation, rows and training
Exactly as v220 sections 3 and 4, with no change: per-cohort moment matching (primary) and quantile mapping (sensitivity), shared
features only, no imputation, duplicate check on per-gene z-scored profiles (A1 rule, threshold 0.98), rows LE, ENET, XGB (cuda on
falcon A30, as v217 and v220), MRNA, L2C, plus svm_rbf, late_stack and best_simple as reported rows. One full-TCGA fit per (TCGA set,
outside cohort). The runner is a copy of `scripts/transfer_fit_v220.py` with the v222 task list; it has no label path and refuses
to start unless FREEZE_v222_outside.md exists and its hash is in the ledger.

### 5.4 Primary endpoint and bar (the only one that decides)
- Units: the new tasks that survive 5.2 (call the set T3b). The 10 v220 tasks are not units.
- Per task t: y_t = log(s_MRNA(t) / s_LE(t)), where s is outside macro-F1 over the outside classes kept. A score of 0 is set to 0.01.
- Estimate: mu = mean of y_t over tasks (each task weight 1). Reported as the ratio exp(mu).
- Standard error: CR2 cluster standard error with cohort as cluster. For a mean this is
  V = sum over cohorts g of S_g^2 / (1 - n_g / N), divided by N^2, where S_g is the sum of (y_t - mu) in cohort g. df = G - 1.
- Test: TOST. H0 low: mu at or below -delta. H0 high: mu at or above +delta. delta = log(1 / 0.95) = 0.0513. Each one-sided test at
  alpha 0.05. Equivalent means both are rejected, which is the same as the 90 percent interval of the ratio lying inside 0.95 to
  1.053.
- **Bar: TOST p (the larger of the two one-sided p) below 0.05.**
- Testable only if at least 20 tasks in at least 6 cohorts survive. Else the primary is descriptive (ratio, interval, no claim).

Why the margin is 0.95 (from the TCGA spread, not from power):
1. Row luck. In v218 the mean gap between the hindsight best row and LE under the null (all rows equal) was 0.017 to 0.036
   macro-F1 on scores of about 0.7 to 0.8, a ratio of about 0.95 to 0.98. A mean gap smaller than 5 percent is the size that row luck
   alone gives on one task.
2. Real gains. Every gain the paper calls real is outside the band: methylation-defined panel tasks have MRNA / LE 0.85 to 0.95,
   copy-number design tasks 1.064, d_hnsc_egfr 1.16. So the margin is tighter than the effects the paper reports as real.
3. TCGA. The TCGA mean ratio is 1.002 with a 95 percent interval of about 0.985 to 1.019 over 41 tasks, well inside the band
   (TCGA TOST p below 0.001, descriptive). The question is whether the outside result also stays inside it.
A wider margin of 0.93 (ratio band 0.93 to 1.075, about the TCGA 5th percentile of single tasks) is reported as a pre-set secondary
reading, never as the headline.

### 5.5 Power
Simulation (`scripts/power_v222.py`, 20,000 runs per cell): y_t = mu + cohort effect N(0, tau) + task noise N(0, sd); the CR2 TOST
above. P(equivalent) at margin 0.95; P(non-inferior) is the low side only.

| Task SD | Cohort SD | True ratio | 20 tasks, 8 cohorts | 30 tasks, 10 cohorts | 40 tasks, 10 cohorts | Non-inferior, 30 tasks |
|---|---|---|---|---|---|---|
| 0.06 | 0.02 | 1.000 | 0.83 | 0.96 | 0.99 | 0.98 |
| 0.06 | 0.02 | 0.985 or 1.015 | 0.68 | 0.84 | 0.90 | 0.84 to 1.00 |
| 0.09 | 0.02 | 1.000 | 0.42 | 0.71 | 0.84 | 0.85 |
| 0.09 | 0.02 | 0.985 or 1.015 | 0.35 | 0.57 | 0.69 | 0.61 to 0.97 |
| 0.09 | 0.04 | 1.000 | 0.26 | 0.49 | 0.60 | 0.74 |
| 0.12 | 0.04 | 1.000 | 0.10 | 0.24 | 0.36 | 0.59 |
At margin 0.93 the same six rows give 0.99 to 1.00, 0.96 to 1.00, 0.84 to 0.99, 0.76 to 0.96, 0.68 to 0.94 and 0.41 to 0.80
(20 to 40 tasks).

Reading: the v220 non-grade tasks had a task SD of 0.049 and almost all new tasks are mutation or copy-number labels, so the
0.06 rows are the planning case: power about 0.84 to 0.99 with 30 to 40 tasks. If the new tasks swing like the v220 grade tasks
(SD 0.09 or more), power falls to 0.5 to 0.8. Assumption: the noise model treats tasks in one cohort as sharing one shift and
otherwise independent; tasks on the same patients may be more alike, which the cohort cluster covers in part **[assumption]**.

### 5.6 Outcomes and paper sentences (fixed now; checked in this order)
| Outcome | Rule | Paper sentence |
|---|---|---|
| EQUIVALENT | TOST p below 0.05 | "On x new tasks in y cohorts outside TCGA, gene expression alone matched three-omic late fusion within a 5 percent margin (ratio r, 90 percent interval a to b, equivalence p = p)." |
| NOT WORSE | low side p below 0.05, high side not (interval upper end above 1.053) | "Outside TCGA, gene expression alone was not worse than late fusion by more than 5 percent and may score higher (ratio r, 90 percent interval a to b)." |
| WORSE | upper end of the 90 percent interval below 1.0 | "Outside TCGA, gene expression alone scored below three-omic late fusion (ratio r, 90 percent interval a to b, x tasks)." |
| NOT SHOWN | anything else | "Outside TCGA the tie could not be shown within a 5 percent margin (ratio r, 90 percent interval a to b, x tasks; power about 0.5 to 0.9)." |
| DESCRIPTIVE | fewer than 20 tasks or 6 cohorts | "On x outside tasks the ratio of gene expression alone to late fusion was r (interval a to b); too few tasks were available for the pre-set test." |
If the outcome is not EQUIVALENT, the story claim C7 keeps the TCGA wording and the outside sentence above replaces "inside and
outside TCGA" in the abstract.

### 5.7 Secondary endpoints (always reported; never change the verdict)
- S1 margin 0.93 reading of the primary.
- S2 driver claim outside (C12). On new driver tasks, regret of LE minus regret of ENET (regret = best of the five rows minus the
  row). One-sided Wilcoxon signed-rank over tasks, and the same with CR2 by cohort. Bar for the word "replicates": both p below
  0.05. Paper: "Outside TCGA, equal-weight late fusion again lost more than elastic net on driver labels (mean regret x vs y, z tasks)."
- S3 pooled: v220 10 tasks plus T3b, same TOST (descriptive, v220 seen).
- S4 quantile mapping instead of moment matching.
- S5 leave-one-cohort-out range of the TOST p.
- S6 precision weights: each task weighted by 1 / (its patient-bootstrap variance of y_t plus the between-task variance), CR2 by
  cohort.
- S7 MRNA against INT (the inner-CV pick among LE, ENET, XGB, L2C, chosen on TCGA) and against the hindsight best other row
  (descriptive).
- S8 TCGA side of the same tasks: 10-fold TCGA scores of the new sets (folds 0 to 9), ratio MRNA / LE and TOST with cancer clusters,
  and the share of the TCGA score kept outside per row (as v220 S1).
- S9 without kidney grade (the only non-driver task).
- S10 per-task table with all rows, 95 percent patient bootstrap intervals (10,000, seed 2026), TCGA score, cohort, class.
- The class-shuffle test of v220 is not repeated: with almost all new tasks in the driver class it has no power. This is said in the
  result.

### 5.8 Leak checks
- Outside labels are written once to `data/transfer_v222/labels/` with sha256 by `scripts/labels_transfer_v222.py`, which prints
  counts only. No label enters harmonisation, features or model choice.
- `harmonise_transfer_v222.py` and `transfer_fit_v222.py` have no label path. Only `score_transfer_v222.py` reads labels, and it refuses
  unless the FREEZE_v222_outside.md hash is in the ledger and every prediction file listed in the freeze exists. `--tasks` has no
  default.
- The new TCGA task list is set by the count rules of 5.2 only. No TCGA score of a new task is computed before the freeze, so no
  task can be dropped for its TCGA score.
- Duplicate check (A1 rule) on every cohort pair. TCGA and CPTAC are different programs, so no shared patient is expected.
- Reproduction check before the freeze: fold 0 of each new TCGA set, full features, LE, ENET, L2C, MRNA, XGB; CPU rows must equal
  a second run within 1e-6 (ENET within 0.01, v220 A8), XGB within 0.01 on the same card. A miss is fixed before the freeze.

### 5.9 Kill rules and no rescue
- K0: fewer than 20 tasks or 6 cohorts after the count rules: the primary becomes DESCRIPTIVE. Logged in the freeze.
- K1: a cohort's harmonisation keeps fewer than 10,000 shared mRNA genes or fewer than 100,000 shared probes: that cohort is dropped
  before the freeze, logged.
- K2: the duplicate check flags a pair: that cohort stops until explained.
- K3: GPU use for analysis 4 passes 70 GPU-hours: stop and report to the lead before more jobs.
- No rescue after the freeze: no change of tasks, labels, rules, harmonisation, rows, settings, seeds, device, metric, statistic,
  margin or bar. A failed fit is rerun with the same settings, never removed.

---

## 6. Analysis 5 (optional): one more widely used integration method

Decision: add **DIABLO** (mixOmics `block.splsda`), leave MOFA+ and Flexynesis out.
- Why DIABLO: it is the most used supervised multi-omic classifier in this field, it is not a deep model (so it adds a missing
  family, sparse multi-block PLS), and it runs on CPU.
- Why not MOFA+ plus LR: MOFA+ has no built-in projection of new test patients; our v136 run hit a projection bug. A fix would be new
  method work, not a standard baseline.
- Why not Flexynesis: a deep framework with its own tuning budget (10 to 20 GPU-hours) in a family where four deep rows already
  show no gain. It would not change the story.
- Design: 42 benchmark tasks (40 TCGA plus ROSMAP and brca for comparison with the literature), folds 0 to 9 (25 where the task has
  25), same prefilter, then per block the top 2,000 features by training variance (unsupervised), then `tune.block.splsda` inside
  the outer training rows: ncomp 1 to 3, keepX in {10, 25, 50, 100} (same for all blocks), design matrix 0.1 off-diagonal (the
  package default advice), inner 3-fold CV with seed 2026 + fold, macro-F1 by max.dist prediction. R script
  `scripts/run_diablo_v222.R` called per fold.
- Reading (descriptive, as the 11 classifiers): ratio to LE and to best_simple per task, win count, regret. Safety reading fixed
  now: "DIABLO adds nothing" if its mean ratio to best_simple is below 1.0 and it is best on at most 2 of 42 tasks.
- Paper sentence: "DIABLO, a sparse multi-block method, reached x of the best tuned simple model's score on average and was best on
  y of 42 tasks."
- Leak checks: tuning inside outer training rows only; shuffled-label run on ucec folds 0 to 2 within 0.05 of chance.
- Kill rules: mixOmics fails to install on the chosen cluster, the shuffled-label check fails, or a fold takes more than 30 minutes
  after the 2,000-feature cut: DIABLO is dropped and the drop is reported in one supplement line.
- Compute: 5 to 15 minutes per fold, about 450 fold fits: 40 to 80 CPU node-hours on tinkercliffs (or Deepmed2 with at most 4
  processes, never stopping other projects' jobs).

---

## 7. Clusters, gpu-queue-pick rule and compute

### 7.1 Where each part runs
| Part | Cluster | Partition and size | Why |
|---|---|---|---|
| 1 simple rows | ARC tinkercliffs CPU | normal_q, 16 cores, 64 GB, 6 h, `--requeue`, per-fold done guards | XGB on CPU for all sizes; no GPU needed |
| 1 deep rows | ARC falcon GPU | card picked by the skill, then fixed for all deep cells | 100 percent cell recomputed, so any one card type is fine |
| 2a, 2b | ARC tinkercliffs CPU | as above | CPU only |
| 3 | tinkercliffs exclusive node; falcon A30 exclusive node | `--exclusive` | clean timings |
| 4 downloads | ARC login node, tmux `mosaic_v222_dl` | | as v220 |
| 4 harmonisation, TCGA set build | tinkercliffs CPU | normal_q, 16 cores, 96 GB | label-free |
| 4 repro, fits, TCGA 10-fold scores | falcon A30 only | `--gres=gpu:a30:1`, 16 cores, 64 GB | XGB device frozen as cuda on A30 (v217, v220) |
| 4 scoring, power, reports | Deepmed2 | tmux `mosaic_v222_score` | minutes |
| 5 DIABLO | tinkercliffs CPU (or Deepmed2, at most 4 processes) | | CPU only |

### 7.2 gpu-queue-pick rule
- Run the gpu-queue-pick skill (`gpuq.sh`) before every GPU submission and log the survey and the choice in
  `logs/gpu_queue_checks.md`.
- Analysis 4 and the analysis 3 GPU node: A30 only, even if another queue is faster (frozen device). Spread jobs over the four
  research accounts as in v220.
- Analysis 1 deep rows: take the fastest queue the skill names for a SMALL job (1 GPU, under 24 GB, under 6 h, restartable), then
  keep that card type for every deep curve job.
- Jobs are size SMALL: 1 GPU each, 2 to 4 tasks per job, mixing big and small sets, done guards per fold.
- ARC etiquette (v220 6.2): one ssh call per step that runs a whole script, never ssh in a loop, staging in one tar stream, next
  login not sooner than 20 to 30 minutes. No fits on the login node. No other user's or project's job is stopped or paused.

### 7.3 Compute estimate
| Part | Unit | Count | GPU-hours | CPU node-hours (16 cores) |
|---|---|---|---|---|
| 1 simple rows | about 5 min per full fold, sizes sum to 2.8 full folds | 18 tasks x 10 folds | 0 | 45 to 60 |
| 1 deep rows | MMDynamics 2 to 6 min, TabPFN-Wide up to 5 min, CMGL 1 min per full fold | 4 tasks x 10 folds x 2.8 | 20 to 25 | 0 |
| 2a | about 14 min per fold (fit, masks, refits) | 63 tasks x 5 folds | 0 | 70 to 75 |
| 2b | about 5 min per fold per arm | 6 to 9 tasks x 10 folds x 2 | 0 | 10 to 15 |
| 3 | exclusive nodes | 3 tasks x 2 folds x 11 rows | up to 16 (4-GPU node, 4 h) | 4 |
| 4 TCGA set build, harmonisation | | 1 to 2 jobs each | 0 | 5 to 10 |
| 4 repro, fold 0 | 0.10 to 0.25 node-h | 30 to 45 | 5 to 11 | 0 |
| 4 full-TCGA fits | 0.13 to 0.29 node-h | 30 to 45 | 5 to 13 | 0 |
| 4 TCGA 10-fold scores (S8) | about 4 min per fold | 30 to 45 x 10 | 20 to 30 | 0 |
| 5 DIABLO | 5 to 15 min per fold | about 450 | 0 | 40 to 80 |
| Total | | | about 66 to 95 (cap 150) | about 175 to 245 |
Downloads for analysis 4: about 25 to 35 GB **[estimate]** (about 1,100 new CPTAC-3 cases x 3 files, mutation files), a few hours of
wall time on the ARC login node.

---

## 8. Order of runs and commit points

| Step | What | Analysis | Ledger | Gate |
|---|---|---|---|---|
| 0 | Commit this file and `scripts/power_v222.py`: "v222 pre-registration: learning curves, missing-omic, runtime, wider outside-TCGA equivalence test" | all | E45 | before anything else |
| 1 | Write and unit-test `curves_v222.py`, `missing_v222.py`, `build_allpat_v222.py`, `labels_transfer_v222.py`, `harmonise_transfer_v222.py`, `transfer_fit_v222.py`, `score_transfer_v222.py` (smoke on random labels and fake predictions; the TOST function must reproduce the v220 10-task value TOST p 0.171 from section 5.1) | all | with E46 | code commit C1 before any real run |
| 2 | TCGA-only runs in parallel: analysis 1 simple rows, then deep rows; analysis 2a; 2b build then fits; analysis 5 self-test then runs | 1, 2, 5 | E46 to E50, E59, E60 | never touch outside data |
| 3 | Analysis 4 label-only build: new TCGA labels and counts (TCGA side), outside label tables and counts, sha256, task list by the rules of 5.2 | 4 | E51, E52 | counts only printed |
| 4 | Downloads (ARC login node), new TCGA set build (complete-case, fold files from labels only), harmonisation (label-free), duplicate check | 4 | E53 | K1, K2 |
| 5 | Reproduction check, fold 0 of the new TCGA sets | 4 | E54 | must pass |
| 6 | **Write FREEZE_v222_outside.md** (task list with counts, label sha256, harmonised file sha256, shared-feature counts, repro result, script sha256), commit "v222 outside freeze", hash into the ledger. Comes before any transfer fit, any TCGA score of a new task, and any comparison of an outside label with a prediction | 4 | E55 | hard gate |
| 7 | Full-TCGA transfer fits (falcon A30) and TCGA 10-fold scores of the new sets (S8) | 4 | E56, E57 | after E55 |
| 8 | One scoring run: primary, S1 to S10, `docs/RESULT_v222_outside.md` | 4 | E58 | once |
| 9 | Runtime on exclusive nodes (last, so it times the final code) | 3 | E50b | after the code is final |
| 10 | Results for 1, 2, 3, 5 in `docs/RESULT_v222_standard.md`; figures with a CSV per panel | 1, 2, 3, 5 | E61 | |
Steps 2 and 3 to 8 can overlap in time. The analysis 4 test is fixed in this file (step 0), so TCGA-only results from step 2 cannot
change it.

### 8.1 Ledger rows (appended to the server ledger)
E45 prereg commit; E46 analysis 1 simple rows; E47 analysis 1 deep rows; E48 analysis 2a; E49 analysis 2b build and fits; E50
analysis 3 runtime; E51 analysis 4 TCGA label build; E52 analysis 4 outside label build; E53 downloads, TCGA set build,
harmonisation; E54 repro check; E55 freeze; E56 transfer fits; E57 TCGA 10-fold scores of new sets; E58 one scoring run; E59 DIABLO
self-test; E60 DIABLO runs; E61 standard-analysis result; E62, E63 reserved for crash-fix reruns with unchanged settings.

---

## 9. What this round cannot show

- The learning curves use 18 tasks and two repeats; small sizes are noisy, so a missed tie at 10 percent is weak evidence.
- Missing omics are simulated by masking complete-case patients, except in 2b; real missingness may not be at random.
- Outside tasks are almost all driver labels, so analysis 4 cannot test the class map outside TCGA again.
- Mutation calls come from different pipelines on the two sides; copy-number calls come from a different platform and caller
  (v220 limit); TCGA HNSC includes HPV-positive tumours and CPTAC HNSC does not.
- Methylation is 450K legacy beta in TCGA and SeSAMe EPIC beta outside (v220 limit).
- Runtime is measured on two node types only.
