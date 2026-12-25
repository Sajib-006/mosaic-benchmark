# v215 plan: one more method round with a new model family (2026-11-05)

Planner only. No job was run, no model was fit, no server file was opened. No F fold file, F score file or F log was opened;
F numbers below come from the summary in docs/F_RESULT_v208.md only.
Read: docs/DECISION_v213.md, docs/RESULT_v214_biology_routing.md, docs/PLAN_v214_biology_routing.md, docs/F_RESULT_v208.md,
docs/SCREEN_RESULT_v211.md, docs/PLAN_v210_interpretable_method.md (sections 1, 2, 10, 11), docs/PILOT_RESULT_v210.md (the S2 analysis summary),
docs/PILOT_RESULT_v213_driverfirst.md, docs/BIO_FINDINGS_v212.md, docs/STORY_v206.md, docs/PLAN_v208_fresh_benchmark.md (section 1),
scripts/run_simple_baselines_v193.py, scripts/bench_data_v193.py, scripts/build_mech_v214.py, and the label-only checks in docs/mech_v214/
(label_check.json, label_check2.json, overlap_v214.log). Label counts marked "verified" come from those two json files
(n = labelled primary tumours with all three omics, before the builder's final intersection). Everything else is marked **[unverified]**.

---

## 0. Short answer

- Recommended method: **DoseSplit**, a genome-ordered model. It reads mRNA in chromosome order, splits each tumour's expression into a
  smooth "dosage" part (what copy-number change does to all genes in a segment) and a "program" part (the rest), and fits one sparse
  logistic model on both parts plus methylation and miRNA. No existing row's output is used, so it is not a combiner, stacker or router.
- Claimed scope, fixed before any data: labels defined by DNA copy number (a GISTIC focal call, an arm-level call, or a copy-number cluster).
  On every other label the advice stays "use LE or best_simple". This is how it avoids the failure mode of all seven earlier methods:
  it is never asked to move away from LE on the MSI, EBV and expression-program tasks where LE is already best.
- Why it can beat best_simple and not only LE: every row we have (and so any selector among them) treats genes as unordered columns.
  A copy-number class shifts hundreds of neighbouring genes a little. Averaging along the genome lowers the noise in a way no current row
  can, so the new model can score above the hindsight-best row, which a selector never can.
- Fresh panel: 14 new TCGA label tasks (10 copy-number tasks "S", 4 non-copy-number controls "N"), built like v214, with reserves.
  Development uses the old 10 sets, the 15 v214 tasks and 6 new development-only tasks; F is not touched.
- Main pass rule: on S, DoseSplit beats best_simple by at least +0.015 on average (Wilcoxon p below 0.05, 7 of 10 wins), never loses
  more than 0.015 to LE, and the gain disappears when gene order is shuffled and is larger on S than on N.
- Cost: CPU only, about 50 to 90 worker-hours in total over 4 to 6 days of work. No GPU, so the gpu-queue-pick skill is not needed for the
  recommended path (it is needed only for candidate C).
- Honest chance of a full pass: about 10 to 15 percent. The cheap Step 0 (under 1 CPU-hour) will tell us early if the idea is dead.

---

## 1. What has to be beaten, in numbers

### 1.1 The two bars
- **LE** (tuned late fusion, `late_equal`): best on many tasks; mean regret 0.025 (old 10), 0.024 (F, by the DECISION_v213 sum), 0.0245 (v214).
- **best_simple** (inner-CV pick among enet_concat, l2_concat, svm_rbf, xgboost, late_equal, late_stack in run_simple_baselines_v193.py):
  mean regret 0.009 against the five-row best on the v214 panel, lower than every fixed row and lower than BRM (0.017).

### 1.2 Why a better selector cannot carry a methods paper
Even a careful selector (bias-corrected CV, Bayesian model averaging over rows, conformal model selection), can at most reach the
hindsight-best row. On v214 that ceiling is 0.009 above best_simple on average, which is inside per-task fold noise (standard error about
0.01 to 0.02). It would also be a router of existing rows, which the user ruled out. So the new method must produce accuracy **above the
best existing row** on a known set of tasks.

### 1.3 Where existing rows leave room, and what kind of label it is
| Source | Task kind | LE regret | best_simple regret | Who wins |
|---|---|---|---|---|
| v214 driver tasks (CN: CCND1 amp, CDKN2A del, PTEN del, MYC amp) | focal copy number | 0.075, 0.064, 0.023, 0.018 | 0.003, -0.002, 0.001, 0.033 | XGB, ENET, L2C |
| F (summary only) thca_cna, lihc_cna | copy-number cluster | 0.034, 0.038 | not in the summary | ridge, XGB |
| F TP53 tasks (sarc, paad, blca) | mutation tied to genome instability | 0.030, 0.039, 0.041 | not in the summary | ENET, TabPFN |
| v214 expression tasks, old ucec, stad, coadread | program, MSI, EBV | 0.000 to 0.024 | small | often LE |

Reading: LE was never the best row on any of the 6 copy-number tasks we have seen (4 v214, 2 F). On the v214 copy-number tasks best_simple
is already near the five-row best, so the new model has to add accuracy on top of the best row there. That is the honest hard part.

---

## 2. Three candidates

### Candidate A (recommended). DoseSplit: a genome-ordered dosage and program model
**Core idea.** Order each tumour's mRNA z-scores by chromosome position. A copy-number gain or loss moves the expression of most genes in the
segment in the same direction (gene dosage). Denoise that profile along the genome per tumour (1D total-variation smoothing, label-free),
summarise it in bins and arms (the dosage part), and keep the remainder as the program part. Fit one elastic-net logistic model on
[dosage bins and arms, two genome-wide burden scores, program genes, methylation, miRNA] with a tuned penalty factor for the dosage block.

**Why it should beat LE and best_simple where they fail.** All current rows (and any selector) see genes as exchangeable columns. For an arm
loss with 500 genes, each gene alone is a weak, noisy signal; ANOVA top-k plus L2 can only partly rebuild the average, with n 150 to 500.
A contiguity prior is the right bias for this label kind and lowers variance, so the model can pass the best existing row. For focal events
(CCND1, CDKN2A, MYC) it averages the amplicon or deletion neighbours (for example FGF19, FGF3, ANO1, CTTN next to CCND1; MTAP and CDKN2B next to
CDKN2A), which is cleaner than one gene. For copy-number burden labels (PRAD Quiet, Some, More SCNA) the two burden scores give a feature that
no row has.

**Failure mode it must avoid.** Losing where LE is best. Handled by scope: S is set from the label name before any data. If used outside S it
behaves like an elastic net, which lost 0.019 to LE on v214 expression tasks, so the paper says "copy-number labels only". A second risk:
the dosage block adds noise on S tasks where a single gene already carries the class (CCND1 at 0.94). Handled by the tuned block penalty
(a large factor switches the dosage block off) and by the safety rule R3.

**Novelty versus existing work.** Copy-number inference from expression is known (inferCNV, CaSpER and CopyKAT in single cells; Fehrmann and
colleagues in bulk, removing transcriptional components to expose dosage). Genome-ordered penalties (fused lasso, fused SVM) were used to
classify array-CGH data, where copy number is the input. What is new here: (1) using genome order on expression and methylation inputs to
classify DNA-defined subtypes in a multi-omic benchmark, (2) the dosage and program split inside one classifier, (3) a gene-order shuffle
control that tests the mechanism directly, (4) a pre-registered fresh-panel test against tuned baselines and inner-CV selection. Novelty is
moderate; the strength of a paper would come from the clean test and the control, not from the solver.

**Cost.** Label-free features take seconds per fold (PCA, 1D smoothing per tumour and arm). The classifier costs about the same as
enet_concat. CPU only.

### Candidate B. PoolDose: pan-cancer partial pooling of the same DNA event
**Core idea.** The same event (CDKN2A two-copy deletion, MYC or CCND1 amplification, an arm loss) occurs in many TCGA cancers. Use DoseSplit's
mRNA dosage features, standardised within each cancer, fit a pan-cancer model on all other cancers, then fit the target cancer with a penalty
on the distance from the pan-cancer coefficients (data-shared lasso style; the shrinkage strength is tuned by inner CV and includes "no
pooling", so it nests the within-cohort model).
**Why it could win.** Rare classes (25 to 60 patients) get thousands of source cases with the same cis-dosage footprint.
**Failure mode.** Cancer-specific confounding (CDKN2A deletion tracks HPV status in HNSC only); the tuned shrinkage must handle it. Fairness:
it uses extra labelled data, so it needs a pooled elastic-net baseline, and the target cancer's patients must never be source rows.
**Novelty.** Pan-cancer expression classifiers for single events exist (for example RAS and TP53 classifiers), and data-shared lasso exists.
The step beyond them is small unless A's features carry it. **Cost.** GISTIC calls for about 25 cancers (cBioPortal, minutes), mRNA already on
disk, 20 to 40 CPU-hours. **Chance** about 8 to 12 percent, and it needs A's features first. Best kept as a stage 2 if A passes.

### Candidate C. Pretrained foundation-model embeddings with a linear probe
**Core idea.** Embed methylation with a public methylation foundation model and mRNA with a public bulk-expression model, then fit a tuned
linear probe and fuse it with LE.
**Why it could win.** Pretraining on far more profiles may give cleaner programs at small n.
**Why it probably will not.** Our own six leak-free pretraining schemes, in-context learning and TabPFN-Wide all failed to beat LE (claims A and
G in DECISION_v213); embeddings smooth away single-gene and segment signals, which is exactly where the headroom is (section 1.3); public
models were pretrained on TCGA itself, so test tumours were seen without labels (must be disclosed, and it weakens the result).
**Novelty** low (such benchmarks appear often). **Cost** 4 to 12 GPU-hours for embeddings (run the gpu-queue-pick skill first), plus CPU probes.
**Chance** below 5 percent.

### Considered and dropped
| Idea | Why dropped |
|---|---|
| Principled selection (bias-corrected CV, conformal or Bayesian choice among rows) | a router; ceiling 0.009 over best_simple on v214 (section 1.2) |
| Co-data empirical Bayes penalties across tasks (xtune, ecpc, fwelnet style) | low novelty; the related v190 "gene trust from other cancers" was negative |
| Multiple kernel learning | close to LE with learned weights; svm_rbf adds no diversity (v206) |
| Optimal transport | nothing to align inside TCGA (same patients across omics) |
| Pathway or knowledge-graph priors | PaD's Hallmark and CpG priors failed G4 and passed G5 only weakly |
| Methylation-expression coupling as a method part | its classes (MSI, EBV) sit where LE is already best; a reading tool only |
| Bigger deep or factor models | lost already (claims A, G; factor models lost 0.04 to 0.12 in v136c, v150) |

### Side by side
| | A DoseSplit | B PoolDose | C FM embeddings |
|---|---|---|---|
| Family | genome-structured sparse GLM | hierarchical pooling across cancers | pretrained representation |
| Uses an existing row's output | no | no | fuses with LE |
| Targets the known headroom (copy-number labels) | yes, directly | yes, needs A | no |
| Mechanism control | gene-order shuffle | cancer-label shuffle | none clean |
| Compute | about 50 to 90 CPU worker-hours | plus 20 to 40 CPU-hours | 4 to 12 GPU-hours plus CPU |
| Chance of a full pass | 10 to 15 percent | 8 to 12 percent | below 5 percent |

**Recommendation: run A.** It is the only candidate that targets the measured headroom with a mechanism that no current row has, it carries
a direct control (shuffle gene order), it is cheap, and it can be killed in under an hour by Step 0.

---

## 3. DoseSplit specification

### 3.1 Fixed parts (not tuned anywhere)
1. **Gene map (label-free, external).** hg19 positions for the EB++ mRNA genes from the Xena probe map of the EB++ matrix
   (`hugo_gencode_good_hg19_V24lift37_probemap` **[unverified file name]**; fallback GENCODE v19 GTF). Arms from the UCSC hg19 cytoBand table
   (centromere = `acen` bands). Autosomes only. Genes without a position stay in the program part only.
2. **Per outer fold, training rows only:** median fill as in `bench_data_v193.prefilter`; per-gene mean and SD on training rows; z for all rows.
   Dosage genes: training median log2 expression at least the floor F (set in development, section 3.3).
3. **Program removal:** top-K principal components of training z (K tuned), all rows projected, rank-K part subtracted to give residual r.
   PC scores go to the program block, so nothing is thrown away.
4. **Per tumour, label-free:** within each arm, genes in position order; d = 1D total-variation denoising of r with penalty c times the tumour's
   noise SD (median absolute successive difference divided by 0.6745 times sqrt 2); Condat's exact algorithm.
5. **Dosage block D:** mean of d in bins of 15 and 50 consecutive genes, arm means, plus two burden scores per tumour (mean absolute arm mean;
   share of arms with absolute arm mean above 0.3).
6. **Program block P:** z minus d for each gene with a position (z for the rest), ANOVA top-k as in enet_concat, plus the K PC scores.
7. **Methylation and miRNA:** exactly the enet_concat inputs (prefilter, ANOVA top-k per omic).
8. **Model:** LogisticRegression(elastic net, saga, class_weight balanced, max_iter 3000, tol 1e-3), as enet_concat. Block penalty factor on D by
   column scaling. 20 random settings, inner stratified 3-fold CV on macro-F1, seed 2026, refit on all outer-training rows. Same budget as every row.
9. **Shuffled control (DoseSplit-shuffled):** identical, except gene positions are permuted across all autosomal genes (seed 2026 + fold) before
   step 4, so bins become random gene sets of the same size.
10. **Reading output:** per class, the coefficient of every bin and arm, mapped back to the genome; top-3 bins and the top arm per fold.

### 3.2 Search space (starting point, may change in development only)
K in {0, 5, 15}; c in {1, 3}; dosage factor in {0.5, 1, 2, 8}; k in {500, 1000, 2000}; C log-uniform 1e-3 to 10; l1_ratio uniform 0 to 1.

### 3.3 What development may change (then frozen in docs/FREEZE_v215.md before the fresh panel is built)
The expression floor F (start at 3), the K, c and factor grids, bin sizes, the 0.3 burden threshold, and whether methylation and miRNA enter.
At most two logged revisions, each before the next development run. No change after the freeze except crash fixes that change no setting.

---

## 4. Development: which panels, Step 0, and the go or no-go gate

### 4.1 Panels allowed for development
- **Old 10 sets** (brca, brca_tcga, rosmap, lgg, kipan, ucec, stad, coadread, prad, hnsc): all folds, report only (out of scope for the claim).
- **The 15 v214 tasks**: all folds. The 4 copy-number tasks (m_hnsc_ccnd1, m_blca_cdkn2a, m_prad_pten, m_lihc_myc) are the main development targets.
- **6 new development-only tasks** (built like v214, named `d_*`, never in the fresh panel):
  the four v214 reserves (HNSC EGFR amp 53 of 506, BLCA E2F3 amp 63 of 401, PRAD RB1 two-copy deletion 46 of 484, PAAD CDKN2A two-copy
  deletion 49 of 176, all verified) and two broad tasks: LGG 1p/19q codeletion vs not (lgg_pancan SUBTYPE: codel 167 vs non-codel 335, verified)
  and LIHC 8p arm loss vs neutral (Taylor arm calls) **[unverified count]**.
- **Not allowed:** any F file (F is used up and its fold files stay closed), any fresh-panel file before FREEZE_v215 is committed.
Development copy-number tasks: 10 (8 focal, 2 broad).

### 4.2 Step 0 (CPU under 1 hour, before writing the classifier)
Descriptive, all rows, label-free features (like BIO_FINDINGS_v212). On the 4 v214 copy-number tasks and LGG codeletion:
- (a) AUC of the label locus 15-gene bin vs AUC of the label gene's own expression.
- (b) Spearman of arm-mean dosage against the true Taylor arm call, per arm, in HNSC, BLCA, PRAD, LIHC and LGG (arm calls are never an input).
- (c) LGG: AUC of the 1p and 19q arm means for codeletion.
Go if (a) bin AUC is at least the gene AUC on at least 3 of 4 focal tasks, (b) the median arm Spearman is at least 0.5, and (c) is at least 0.95.
If (a) and (b) both fail, stop: expression carries no usable positional signal beyond the gene itself. Write `docs/STEP0_v215.md`.

### 4.3 Development gate (folds 0 to 9, rules written now, applied once after at most two revisions)
Baselines for the 6 `d_*` tasks: the same rows as v214 (run_simple_baselines_v193.py, pilot_harness_v204.py mrna_only_lr), CPU.
- G1 gain: mean DoseSplit minus best_simple over the 10 development copy-number tasks at least +0.010, and DoseSplit ahead on at least 6 of 10.
- G2 order matters: mean DoseSplit minus DoseSplit-shuffled at least +0.008 over the same 10.
- G3 safety: DoseSplit minus LE at least -0.015 on each of the 10.
- G4 reading: the label locus is in the top-3 bins of its class in at least 7 of 10 folds on at least 5 of the 8 focal tasks.
- Report only: the old 10 sets and the 11 non-copy-number v214 tasks (DoseSplit minus LE and minus best_simple).
Any of G1 to G3 failing kills the method; it is logged as the eighth pre-registered negative and the fresh panel is not built for it
(building it as a benchmark extension is then the user's call). G4 failing removes only the reading claim.
These sets were used to design the method, so passing is a go signal, not a result.

---

## 5. The fresh panel (14 tasks, built like v214)

### 5.1 Rules (as v214 main tier unless stated)
Primary tumours; all three omics; coverage of labelled patients with all three omics at least 0.90; classes under 25 dropped; n at least 150
and at least 2 classes after the drop; at most 3 tasks per cancer and at most 2 S tasks per cancer; Cramér's V below 0.5 against every label
already used in the same cancer (old 10, F 11, v214 15, the 6 `d_*` tasks) and against every other panel task. Label cleaning from names only:
GISTIC "amp" = 2 vs everything else, "del" = -2 vs everything else (as v214); arm tasks = loss (-1) vs neutral (0), gains and NA dropped;
Subtype_CNA classes as given; mutation = MC3 non-silent call from the v199 bank. Set names `q_*`, fresh fold files from labels only
(`bench_data_v193.folds`, 5 x 5 repeated stratified, seed 2026; folds 0 to 9 are scored).

**Group rule (fixed before data, from the label definition only).** S: the label is a copy-number state measured on DNA (GISTIC gene call,
arm call or copy-number cluster). N: anything else. Copy number is never a model input, so no S task is circular.

### 5.2 Main list
| # | Set | Cancer | Label (source) | Classes, n with all 3 omics | Group | Status |
|---|---|---|---|---|---|---|
| S1 | q_hnsc_cdkn2a | HNSC | CDKN2A two-copy deletion vs not (cBioPortal PanCanAtlas GISTIC) | del 158, not 348 (506), coverage 0.98 | S focal | verified |
| S2 | q_blca_ccnd1 | BLCA | CCND1 amplification vs not (GISTIC) | amp 45, not 356 (401), 0.98 | S focal | verified |
| S3 | q_blca_mdm2 | BLCA | MDM2 amplification vs not (GISTIC) | amp 36, not 365 (401), 0.98 | S focal | verified |
| S4 | q_prad_myc | PRAD | MYC amplification vs not (GISTIC) | amp 39, not 445 (484), 0.99 | S focal | verified |
| S5 | q_cesc_sox2 | CESC | SOX2 amplification vs not (GISTIC) | amp 42, not 248 (290), 0.99 | S focal | verified |
| S6 | q_sarc_cdkn2a | SARC | CDKN2A two-copy deletion vs not (GISTIC) | del 37, not 213 (250), 0.99 | S focal | verified |
| S7 | q_prad_cna | PRAD | copy-number cluster (TCGASubtype Subtype_CNA) | Some 166, More 106, Quiet 58 (330), 0.99 | S broad | verified |
| S8 | q_hnsc_3p | HNSC | 3p arm loss vs neutral (Taylor arm calls) | about 60 percent loss in HPV-negative tumours | S broad | [unverified] |
| S9 | q_pcpg_1p | PCPG | 1p arm loss vs neutral (Taylor arm calls) | n at most 173 | S broad | [unverified] |
| S10 | q_paad_18q | PAAD | 18q arm loss vs neutral (Taylor arm calls) | n at most 176; low tumour purity, a hard case | S broad | [unverified] |
| N1 | q_hnsc_hpv | HNSC | HPV status (hnsc_pancan SUBTYPE) | HPV- 413, HPV+ 71 (484), 0.99 | N | verified |
| N2 | q_blca_kmt2d | BLCA | KMT2D mutation vs wild type (bank mut_KMT2D) | n 402 (F plan), split [unverified] | N | partly |
| N3 | q_lihc_ctnnb1 | LIHC | CTNNB1 mutation vs wild type (bank mut_CTNNB1) | n 349 (F plan), split [unverified] | N | partly |
| N4 | q_thca_braf | THCA | BRAF mutation vs wild type (bank mut_BRAF) | n 481 (F plan), split [unverified] | N | partly |

Per cancer: HNSC 3, BLCA 3, PRAD 2, CESC, SARC, PCPG, PAAD, LIHC, THCA 1 each. S cancers: 7 (HNSC, BLCA, PRAD, CESC, SARC, PCPG, PAAD).
Arm choice rule (so the arms are not hand-picked after counts): in each S-broad cancer, the most frequent arm loss in the Taylor table whose
arm holds no gene of another label of that cancer in this project. Expected picks are listed; the builder applies the rule and logs the pick.

### 5.3 Reserves (used only when a main task fails a build or overlap rule; same group; first one that fits the caps; logged with the reason)
- S focal: HNSC SOX2 amp (79 of 506), BLCA RB1 two-copy deletion (36 of 401), BLCA FGFR1 amp (33 of 401), SARC RB1 two-copy deletion
  (37 of 250), HNSC MYC amp (48 of 506), ESCA CDKN2A two-copy deletion (71 of 180; also needs V below 0.5 with ESCA histology). All verified.
- S broad: HNSC Subtype_CNA (106, 98, 72; n 276, verified), CESC 3q gain, SARC 13q loss, PAAD 9p loss [unverified].
- N: HNSC PIK3CA mutation, BLCA FGFR3 mutation [unverified].
- Expected overlap risks (check, do not guess): q_hnsc_hpv vs old hnsc (HPV tumours gather in the Atypical class), q_thca_braf vs m_thca_mrna
  and f_thca_hist, q_prad_cna vs m_prad_pten, q_hnsc_3p vs q_hnsc_cdkn2a. LGG 1p/19q is a development task because it likely fails V with
  m_lgg_tert (my estimate about 0.7).
Testable only with at least 8 S tasks and at least 3 N tasks after reserves; otherwise "not testable", no claim.

### 5.4 Contamination the paper must state
1. Same patients, new labels: every panel cancer except PCPG had a classifier task before; PCPG had one (m_pcpg_meth). The panel tests new
   labels, not new patients.
2. Subtype_CNA and the mutation labels are v199 bank tasks (pretraining targets for a dropped method). Arm calls are new to the project.
3. DoseSplit is designed on the development panels of 4.1; the fresh panel is its first clean test.
4. The S/N rule and the scope were written after seeing that copy-number tasks hold headroom (section 1.3). The fresh panel tests that
   claim on tasks picked by a written rule.

---

## 6. Pre-registered rules on the fresh panel (applied once)

### 6.1 Rows and measures
Rows: LE, ENET, XGB, MRNA, L2C (the five-row set of v214, which defines "best" and "regret"); svm_rbf and late_stack (reported); best_simple;
DoseSplit (frozen); DoseSplit-shuffled. Score: mean macro-F1 over folds 0 to 9. A win is a difference above +0.002, a loss below -0.002.
Also reported per task: the corrected resampled t-test (Nadeau and Bengio) with Holm across tasks.

### 6.2 Rules
- **R1 beats best_simple on S.** Mean (DoseSplit minus best_simple) over S at least +0.015; DoseSplit wins on at least 7 of the S tasks
  (7 of 10, scaled down if reserves leave fewer); one-sided Wilcoxon signed-rank p below 0.05.
- **R2 cancer level.** The mean of (DoseSplit minus best_simple) per S cancer is positive in at least 5 of 7 cancers (tasks in one cancer share patients).
- **R3 safety on S.** DoseSplit minus LE at least -0.015 and DoseSplit minus best_simple at least -0.020 on every S task.
- **R4 gene order matters.** Mean (DoseSplit minus DoseSplit-shuffled) over S at least +0.010, one-sided Wilcoxon p below 0.05.
- **R5 subset split.** Mean (DoseSplit minus best_simple) on S minus the same mean on N at least +0.015, one-sided Mann-Whitney p below 0.05.
- **R6 reading** (needed only for biology wording). Focal S: the label locus is in the top-3 bins of its class in at least 7 of 10 folds in
  at least 4 of 6 tasks. Arm S: the label arm has the largest arm coefficient in at least 7 of 10 folds in at least 2 of 3 tasks.
  q_prad_cna: a burden score is among the 5 largest coefficients in at least 7 of 10 folds.
- **R7 above the hindsight best** (for the strongest wording only). Mean DoseSplit over S above the mean of the five-row best over S.

### 6.3 Outcomes
- **Pass:** R1, R2, R3, R4 and R5. Claim: "on labels defined by DNA copy number, a genome-ordered dosage model beats every tuned baseline
  and inner-CV model choice on new tasks, and the gain needs the true gene order." R6 adds the reading claim, R7 adds "beats the hindsight best row".
- **Gain without mechanism:** R1 to R3 pass, R4 or R5 fails. Report as a useful feature set for copy-number labels; drop the genome-order
  wording; not a methods headline.
- **Safe, no clear gain:** R3 passes, R1 fails with a positive mean.
- **Kill (any one):** mean (DoseSplit minus best_simple) over S at or below 0; R3 fails on 2 or more S tasks; mean (DoseSplit minus LE) over S at
  or below 0. Logged as a pre-registered negative next to the other seven.
- N tasks: DoseSplit minus LE and minus best_simple are reported per task with no rule beyond R5. Whatever happens, the paper keeps the scope
  "copy-number labels only".
- No change of task, group, row, fold, grid or threshold after FREEZE_v215. Crash fixes that change no setting are logged with their commit.

### 6.4 What the panel cannot show
10 S tasks give claims about averages and worst cases over tasks, not about one task. Per-task differences of 0.01 to 0.02 are inside fold
noise. It is still TCGA (same platforms), so a CPTAC check of the reading (for example 9p21 dosage vs CDKN2A deletion) is a later step.

---

## 7. Compute plan

| Step | Work | Compute | Where |
|---|---|---|---|
| 1 | Download gene positions, cytoBand, Taylor arm-call table (small public files) | minutes | Deepmed2 |
| 2 | Step 0 (section 4.2) | under 1 CPU-hour | Deepmed2, tmux `mosaic_v215` |
| 3 | Write `scripts/dosesplit_v215.py` with unit tests: TV prox against brute force; shuffled training labels on one fold give chance; feature code reads no label | half a day of work | local, then Deepmed2 |
| 4 | Build the 6 `d_*` tasks (copy of build_mech_v214.py) | under 1 hour, about 25 GB | Deepmed2 |
| 5 | Baseline rows on the 6 `d_*` tasks | 6 to 14 worker-hours | ARC CPU or Deepmed2 (2 workers) |
| 6 | DoseSplit and DoseSplit-shuffled on the 10 development copy-number tasks; DoseSplit on the 11 other v214 tasks and the old 10 (report only) | 15 to 30 worker-hours | ARC CPU, 4 workers |
| 7 | Gate 4.3; write FREEZE_v215 and commit (no AI co-author lines) | minutes | |
| 8 | Label-only count and overlap check for the panel (copy of check2_v214.py and overlap_v214.py, all used labels) | minutes | Deepmed2 |
| 9 | Build 14 `q_*` tasks | under 1 hour | Deepmed2 |
| 10 | Five baseline rows plus best_simple on 14 tasks | 15 to 35 worker-hours (v214 estimate) | ARC tinkercliffs CPU, 4 jobs of 8 cores and 48 GB, `--requeue` |
| 11 | DoseSplit and DoseSplit-shuffled on 14 tasks | 10 to 20 worker-hours | same |
| 12 | One scoring run (`scripts/dosesplit_score_v215.py`, `--sets` has no default); write docs/RESULT_v215.md; add v215 to EXPERIMENT_LEDGER.md | minutes | |

- Total about 50 to 90 CPU worker-hours [estimate]; 1 to 2 days of wall time on 4 ARC CPU jobs, 4 to 6 days of work overall.
- Reuse `scripts/arc_mech_v214.slurm` and the staging path `<cluster-root>`. CPU partition name and queue wait not
  checked **[unverified]**; check `sinfo` and `squeue` on the day.
- No GPU on the recommended path. XGB stays on CPU for every panel task (as v214). Only candidate C needs a GPU; then run the gpu-queue-pick
  skill before any submission.
- Deepmed2 is shared: at most 2 workers there, never stop or pause other users' jobs, save `folds.csv` after every fold (the scripts already do).
- No LLM API calls in this plan.
- Runner guards: refuse any `f_*` name; refuse any `q_*` name unless docs/FREEZE_v215.md exists and its commit hash is recorded.

---

## 8. Honest chance estimate

| Step | Chance | Reason |
|---|---|---|
| Step 0 go | about 70 percent | dosage in bulk expression is well documented; focal bins may not beat the gene itself |
| Development gate G1 to G3, given go | about 45 percent | on the v214 copy-number tasks best_simple is already within 0.003 of the best row on 3 of 4 |
| Fresh R1 to R3, given the gate | about 50 percent | arm-level and burden labels should gain most; focal amplifications may tie XGB |
| R4 and R5, given R1 to R3 | about 75 percent | if the gain is real it should come from gene order |
| Full pass | about 10 to 15 percent | product of the above |
| "Gain without mechanism" or "safe, no clear gain" | about 15 to 20 percent | |
| A strong methods paper on DoseSplit alone | about 10 percent | needs a full pass plus R6 or R7 |

What we keep even if it fails: 20 more pre-registered TCGA tasks (6 development, 14 fresh) with all baseline rows, a copy-number task class
that the benchmark did not have, and a direct test of whether gene order carries signal for DNA-defined subtypes. A failure is the eighth
pre-registered negative, and it would close the method question for this paper.
