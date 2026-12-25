# Hypothesis plan v223: mediation by gene expression and its exceptions in three cancer data systems

Status: plan, 2026-11-24. Planner only. No model was fit. No label was read against any omic value.

Read for this file: docs/STORY_LOCK_v222.md, docs/PREREG_v222_standard.md, docs/PAPER_PLAN_analysis.md,
docs/LIT_related_analysis_papers.md, docs/RESULT_bio_v216.md, docs/RESULT_v217_mechanism_panel.md, docs/RESULT_v220_transfer.md,
docs/RESULT_stats_v218.md, and the server copy of docs/EXPERIMENT_LEDGER.md (last row E63, v222 rows E45 to E63 still open).

Literature for section 1 was searched on 2026-11-24 with PubMed and web search. Every paper in the reference list was checked
to exist (PubMed record or preprint page). Papers are cited by first author, year, title and PubMed id. No venue is named.

Writing rules used here and in the paper: plain words, short sentences, no em dashes, no venue names, no signed point
differences (use ratios, shares or two raw values), titles with no question, comma or semicolon.

---

## 0. Short answer

The seed idea (most label signal in methylation, miRNA and copy number reaches the phenotype through mRNA) is sound but is
close to known work when it stands alone. A paper that only says "mRNA carries most of it" would repeat Crawford 2022,
Dempster 2020 and Shi 2024. So mediation (H1) is kept as the measured baseline, and the paper rests on four sharper claims.

| # | Hypothesis | What would be new | Surprise value |
|---|---|---|---|
| H1 | Mediation. At least 0.80 of the label signal in methylation, copy number and miRNA is already in mRNA, in tumors and in cell lines | The first size estimate over thousands of labels in three systems, with a noise control | Low. It is the baseline |
| H2 | Denoising. What these three layers add on top of mRNA is no more than what a second mRNA measurement of the same samples adds | Says the usual "integration gain" is mostly a repeat-measurement gain, not new biology | High. Either outcome is news |
| H3 | Protein bypass. Protein and phosphoprotein keep a share of signal that mRNA lacks, larger than the repeat-measurement control, and it sits in dosage-buffered complex subunits and in loss-of-function events that do not lower mRNA | Sized against a control, with the mechanism tested across systems | Medium |
| H4 | Two sources of the methylation exception. In tumors it is cell composition and tissue history, and it shrinks in cell lines. In both systems it is promoter silencing of one isoform that gene-level mRNA hides, and it shrinks when transcript-level mRNA is used | A named cause for each part, each with a test that can fail | High for the isoform part |
| H5 | A predictive law. The share of signal a layer keeps beyond mRNA can be predicted from the biology of the label before any fit, on held-out labels and in a held-out system | A rule a reader can use to decide which assay to run | High if it passes across systems |

Changes to the seed, and why:
- "Silencing with no mRNA change" is dropped as stated. Promoter silencing lowers mRNA by definition, so it is mediated. The
  version that can bypass gene-level mRNA is silencing of one promoter of a gene with several promoters (H4b).
- miRNA is not given its own exception hypothesis. The plan predicts miRNA is the most mediated layer. It sits in H1 with one
  positive control (DICER1 hotspot mutations change the 5p to 3p arm ratio, which only miRNA data can show).
- The composition exception is kept (H4a) but made two-sided, because B3b in v216 already showed that the methylation signal
  for MSI and EBV is not a purity signal.
- A noise control is added everywhere (H2). Without it, "unique information given mRNA" cannot be told apart from "a second
  noisy read-out of the same cell state". This is the main weakness of the seed idea and of most earlier work.
- A metastatic resource is left out. The large ones need controlled access, which breaks the all-public rule. One optional
  public extension is listed in section 3.7.

Size: about 7,500 to 11,500 phenotype labels plus about 9,000 gene-level protein targets, 3 systems, 11 model rows.
Compute: about 6,500 CPU core-hours and about 500 GPU-hours (caps 9,000 and 700). The pilot needs under 400 core-hours and
can stop the plan in about one week.

---

## 1. Novelty check

### 1.1 What is already known

| Topic | Paper | What it showed | What it did not do |
|---|---|---|---|
| mRNA is usually enough in tumors | Crawford 2022 [R1] | TCGA, 33 cancers, about 250 mutation labels, 6 read-outs, one model. Expression predicts mutation state best, methylation is close, simple stacking adds little | No estimate of how much of each layer's signal is shared with mRNA. No noise control. No cell lines. No test of why the exceptions happen |
| mRNA is usually enough in cell lines | Dempster 2020 [R2] (preprint) | Five viability studies including CRISPR screens. RNA beats DNA features in nearly all cases | Methylation and protein not sized. A posted comment notes that lineage is always inside expression, which can explain part of the gap |
| Same, with a tumor link | Shi 2024 [R3] | Elastic net for 7,260 dependency genes. 76 percent of models score within 0.05 correlation with expression only or with expression, mutation and copy number | No methylation, miRNA or protein. No mechanism for the other 24 percent |
| More data types can hurt | Li 2024 [R4] | TCGA survival, 14 cancers, all 31 mixes of 5 data types. mRNA alone or mRNA with miRNA is enough for most cancers | Survival only. No explanation |
| Drug response | Iorio 2016 [R5] | 1,001 cell lines, 265 drugs. Lineage and expression dominate; the weight of data types is compared | No conditional analysis given expression |
| Protein adds signal | Goncalves 2022 [R6]; Nusinow 2020 [R7]; Chen 2020 [R8] | 949 cell lines: thousands of protein markers of dependency that are not significant at transcript level; protein predicts drug response about as well as mRNA. RPPA protein is the best same-gene feature for CRISPR dependency | Not sized against a repeat-measurement control. The mechanism is not tested in a second system |
| Protein buffering | Goncalves 2017 [R9]; Sousa 2019 [R10]; Schukken 2022 [R11]; Senger 2022 [R12] | Copy-number changes are weakened at the protein level. Complex subunits are buffered most | A molecular finding. Not linked to which phenotype labels gain from protein data |
| Protein from mRNA | Yang 2020 [R13] | Community challenge. Even the best model predicts protein and phosphoprotein only modestly. Complex members are predicted worst | Targets are proteins, not phenotypes |
| Noise limits mRNA to protein agreement | Upadhya 2022 [R14] | Much of the low mRNA to protein correlation is measurement error, shown with replicate profiles | Not applied to the question of integration gain |
| Methylation markers of dependency | Ghandi 2019 [R15] | 843 lines with RRBS. Named cases: RPP25 promoter methylation marks RPP25L dependency (r 0.71 in size), LDHB methylation marks LDHA dependency (r 0.52 in size) | Single-marker links. In both cases the methylation silences a gene, so mRNA should carry the same signal. Not tested |
| Alternative promoters | Demircioglu 2019 [R16] | Pervasive use of alternative promoters across cancers, often with no change in gene-level expression | Not linked to methylation's added value for prediction |
| Information measures for fusion | Zhang 2025 [R17] | Partial information decomposition scores on 7 modality pairs in 4 clinical cohorts (imaging, pathology, clinical, genomic). The scores alone do not pick the best fusion model | Not omics layers. Few labels. No biology |
| Tumor and cell line match | Warren 2021 [R18] | Alignment of tumor and cell line expression. Tumor purity is a main axis of difference | Not about added layers |

Our own results agree with the first rows. Gene expression alone ties three-omic late fusion in TCGA (ratio 1.002 over 41
tasks) and outside TCGA (v220). Eight method designs found no headroom. These are consistent with mediation but they are
not a new finding on their own.

### 1.2 What we did not find

Searches run: "partial information decomposition" or "conditional mutual information" or "unique information" with
multi-omics and cancer; "mediation" with methylation, expression and prediction; DepMap dependency with proteomics or
methylation "beyond" transcriptomics; "when does multi-omics help"; and a search for a repeat-RNA control of integration gain.

Not found in any of them:
1. A study that sizes, for each layer, the share of label signal that is and is not carried by mRNA, over thousands of
   labels, in both tumors and cell lines.
2. Any use of a second mRNA measurement of the same samples as the control for "integration gain".
3. A test that links the methylation exception to alternative promoters, or the protein exception to buffered genes, with
   the gene list fixed in one system and tested in another.
4. A rule that predicts the gain from an added layer from the label's biology, tested on held-out labels and a held-out system.

This is a search result, not proof of absence. The pre-registration step repeats the search and adds any new paper.

### 1.3 Verdict

- Known: mRNA is usually enough (tumors, cell lines, survival, drug response). Protein has markers that mRNA lacks.
  Protein buffering exists. Single methylation markers of dependency exist.
- Known in spirit, not measured: mediation as a number (H1).
- New if they pass: H2 (denoising), H3 as a sized and cross-system claim, H4 (named causes of the methylation exception),
  H5 (a predictive law).
- Risk: H1 alone would be read as a repeat. The paper must lead with H2 to H5.

---

## 2. Shared definitions

All hypotheses use the same four numbers per label, so they are defined once.

**Feature sets.** B = lineage only (cancer type in tumors, lineage and sublineage in cell lines). M = gene-level mRNA.
X = one other layer (methylation, copy number, miRNA, RPPA, MS protein, phosphoprotein). R = a second mRNA measurement of
the same samples from another lab or platform.

**Skill.** S(F) is the out-of-fold gain of features F over B. For a continuous label it is the gain in R squared. For a
binary label it is the drop in log-loss divided by the log-loss of B (a share from 0 to 1). All skill is measured above
lineage, because every layer encodes lineage and that would make every layer look informative.

**Four numbers per label and layer.**
- Total signal of the layer: T = S(B + X).
- Unique part: U = S(B + M + X) minus S(B + M).
- Share kept: U / T. Mediated share: 1 minus U / T.
- Control parts: U_perm (X with rows shuffled inside lineage, expected 0) and U_rep (R used in place of X).

**Pooled values.** The headline number for a label family is the sum of U over the sum of T, not the median of ratios. This
stays stable when T is small. Intervals come from a two-way bootstrap that resamples samples and label clusters. Label
clusters are co-dependency modules for dependency labels, drug targets for drug labels and genes for mutation labels.

**Split of the unique part.** X is split into the part predicted from M and the rest: X = Xhat(M) + r, with Xhat fit by
ridge inside training folds. Then U_recode = S(B + M + Xhat) minus S(B + M) and U_resid = S(B + M + r) minus S(B + M).
U_recode is signal that is in mRNA but that the label model missed at this sample size. Only U_resid can be new biology.

**Fair joint model.** The joint model B + M + X is the better of two fits picked by inner cross-validation: stacked blocks
with one penalty per block, and a stack of per-layer models. Plain stacking of all columns can drown a small layer.

**Circular labels are excluded by rule.** A label is never tested against the layer it was built from.

| Label source | Layer it cannot be tested on |
|---|---|
| Copy-number events, aneuploidy score, GISTIC peaks | copy number |
| mRNA subtypes, PAM50, expression signatures, immune subtypes built from expression | mRNA is the mediator, so these labels are dropped fully |
| Methylation clusters, CIMP calls, leukocyte fraction from methylation | methylation |
| Protein or RPPA clusters | protein |

This rule answers the main weakness of v217, where all five epigenetic tasks were methylation clusters.

**Planted check of the estimator.** A semi-synthetic label is built as a known mix of a function of M and a function of
the residual r, plus noise. Only the label is planted. No feature value is changed, which avoids the v219 fault (moved
zeros). The estimator must return the planted share kept within 20 percent, at 5 planted levels, before any real label is scored.

---

## 3. Shared study design

### 3.1 Data sets (all public and open access)

| System | Layer | Source and access | Samples (to confirm in step 0) |
|---|---|---|---|
| TCGA | mRNA (gene) | GDC PanCanAtlas page, batch-adjusted RSEM matrix (already in data/raw/bench_v192) | about 10,000 tumors, 33 cancers |
| TCGA | mRNA (transcript) | UCSC Xena, TOIL RSEM isoform TPM for TCGA | about 10,000 |
| TCGA | second mRNA measurement | UCSC Xena, Agilent G4502A arrays per cohort | cohorts with arrays: breast, ovary, glioblastoma, colon and rectum, lung squamous and a few smaller ones; about 2,000 tumors with both |
| TCGA | methylation | GDC PanCanAtlas 450K beta (already on the server) | about 9,000 |
| TCGA | miRNA | GDC PanCanAtlas miRNA matrix (already on the server) | about 10,000 |
| TCGA | copy number | GDC PanCanAtlas segment file and ABSOLUTE purity and ploidy table | about 10,000 |
| TCGA | RPPA protein | GDC PanCanAtlas RPPA matrix, about 200 antibodies | about 7,700 |
| TCGA | labels | MC3 public mutation file; clinical data resource [R24]; driver list [R22]; pathway table [R21]; aneuploidy table [R23]; immune table [R20]; tumor-infiltrating lymphocyte fractions from pathology images [R19]; purity [R25] | |
| CPTAC | protein and phosphoprotein | Proteomic Data Commons, pan-cancer harmonised tables [R26] (also through LinkedOmics and the cptac Python package) | 10 cohorts, about 1,100 tumors |
| CPTAC | mRNA, methylation (EPIC), miRNA, copy number, mutation | GDC open-access files (2,016 files already pulled for v220) | methylation in CPTAC-3 cohorts only; counts from the v222 check: kidney 255, uterus 239, lung adeno 229, glioma 200, stomach 149, pancreas 141, lung squamous 107, head and neck about 110 |
| DepMap | mRNA (gene and transcript), copy number, mutation, model table | DepMap portal, newest public release at the freeze (26Q3 is listed at the time of writing; record release and file hashes) | about 1,500 lines with mRNA |
| DepMap | CRISPR gene effect (Chronos) and RNAi (DEMETER2) | DepMap portal | about 1,100 lines (CRISPR), about 700 (RNAi) |
| DepMap | drug response | PRISM repurposing screens (DepMap portal); GDSC1 and GDSC2 (cancerrxgene.org) | 500 to 900 lines per screen |
| CCLE 2019 | methylation RRBS (promoter 1 kb), miRNA, RPPA, metabolites | DepMap portal, CCLE 2019 file set [R15] | RRBS 843, miRNA about 950, RPPA about 900, metabolites about 930 |
| CCLE | MS protein, set 1 | Nusinow 2020 [R7] tables | 375 lines, about 12,000 proteins |
| Sanger | MS protein, set 2 | Cell Model Passports [R6] | 949 lines, 8,498 proteins |
| Sanger | second mRNA measurement; second CRISPR screen | Cell Model Passports (RNA-seq, Project Score) | about 1,000 lines; overlap with DepMap lines to count |
| Sanger | second methylation measurement (450K) | GEO GSE68379 [R5] | about 1,000 lines |

File names on the DepMap portal change between releases. Step 0 records the exact names, sizes and sha256 of every file.
Download size is about 120 GB. Deepmed2 has 4.5 TB free.

### 3.2 Label families and expected counts

Counts are estimates. Step 0 builds every label by a fixed count rule (labels only, no omic value) and writes the true counts.

| System | Family | Count rule | Expected labels |
|---|---|---|---|
| DepMap | Gene dependency (CRISPR) | at least 20 dependent and 20 non-dependent lines | 3,000 to 7,000 (Shi 2024 kept 7,260 under a looser rule) |
| DepMap | Same genes in RNAi | same rule, used as a second screen | about 1,500 |
| DepMap | Drug response | PRISM and GDSC compounds with at least 300 lines and at least 20 sensitive lines | about 1,500 |
| DepMap | Metabolite levels | all with at least 300 lines | 225 |
| TCGA | Driver mutation by cancer | at least 20 mutant and 20 wild type inside one cancer | 400 to 600 |
| TCGA | Copy-number event by cancer (never tested on copy number) | arm events and focal peaks with at least 20 per group | about 1,000 |
| TCGA | Pathway alteration by cancer | 10 pathways, same count rule | about 150 |
| TCGA | Composition | image-based lymphocyte fraction, pathologist tumor share, ABSOLUTE purity, by cancer | about 60 |
| TCGA | History and clinical | age, smoking, stage, grade, histology, HPV, EBV, MSI, progression-free interval, by cancer | about 250 |
| TCGA | RPPA protein and phosphoprotein levels as targets | all antibodies, lineage in the base | about 200 |
| CPTAC | Mutation, copy-number event, clinical, by cohort | same rules | about 250 |
| CPTAC | Gene-level protein and phosphosite targets (molecular, used for the bypass map) | quantified in at least 80 percent of tumors | about 9,000 proteins, about 5,000 sites |

Phenotype labels: about 5,000 to 9,000 in DepMap, about 2,300 in TCGA, about 250 in CPTAC. Total about 7,500 to 11,500.
Many labels are correlated. Every test reports the number of label clusters next to the number of labels.

### 3.3 Models

Tier 1 runs on every label. Tier 2 runs on a fixed sample of 300 labels (100 per system, spread over the Tier 1 range of
share kept and over families), frozen before any Tier 2 fit. Tier 2 answers one question: does the share kept depend on the
model class.

| # | Row | Class | Tier | Note |
|---|---|---|---|---|
| 1 | Ridge and logistic ridge with one penalty per block | linear | 1 | main estimator; multi-output solve for all continuous labels at once |
| 2 | Elastic net | linear, sparse | 2 | ENET row of the benchmark |
| 3 | PLS on fixed-size blocks (50 components per layer) | linear, low rank | 2 | same dimension for every layer |
| 4 | Random forest with a top-1,000 filter inside folds | tree | 2 | the usual DepMap set-up |
| 5 | Gradient boosting (XGBoost, GPU) | tree | 1 on a 1,500-label sample, 2 | checks non-linear and interaction signal |
| 6 | RBF kernel ridge and multiple-kernel learning (one kernel per layer) | kernel | 2 | |
| 7 | Late fusion, equal weight (LE) and stacked | late fusion | 2 | LE is the benchmark anchor |
| 8 | MOFA+ factors (fit without labels on training rows) plus a linear head | factor model | 2 | |
| 9 | DIABLO | supervised integration | 2 | install comes from v222 analysis 5 |
| 10 | MOGONET-type graph model and a two-branch MLP | deep | 2, 120 labels | scripts/run_deep_baselines_v193.py |
| 11 | TabPFN-Wide | foundation style | 2, 120 labels | already in the benchmark |
| check | Conditional permutation test and nearest-neighbour conditional information on 10 components per layer | model-free | 2 | a check that the result is not a ridge artifact |

Pass rule for model agreement (reported, not a hypothesis): Spearman at least 0.6 between the Tier 1 ridge share kept and
each Tier 2 row over the 300 labels, and at least 0.80 agreement on the call "this layer adds beyond the repeat control".

### 3.4 Metrics

- Per label: T, U, share kept, U_perm, U_rep, U_recode, U_resid (section 2). Also AUROC and AUPRC (binary) or Pearson r
  (continuous) for M, X and M plus X, as two raw values side by side.
- Per family and layer: pooled share kept with a 95 percent interval; share of labels where U is above U_perm (FDR 0.05);
  share of labels where U is above U_rep.
- Reliability: Spearman of per-label U between two disjoint halves of the samples.
- Learning curves: U at 25, 50, 75 and 100 percent of training samples (the v222 analysis 1 code).

### 3.5 Leak checks (apply to every hypothesis)

| # | Risk | Check |
|---|---|---|
| L1 | Lineage carries the label | Lineage is in the base B. A within-lineage run is reported for the 8 largest lineages |
| L2 | Circular labels | The rule table in section 2. A script refuses to score a banned label and layer pair |
| L3 | Related samples | One aliquot per TCGA patient. Cell lines from one patient or known duplicates stay in one fold (Cellosaurus and the DepMap model table) |
| L4 | Selection outside the fold | Every filter, scaler, imputer, factor model and Xhat map is fit on training rows only. A unit test checks that changing test rows does not change the fit |
| L5 | More columns look like more signal | U_perm (shuffled layer of the same size) and the fixed-size PLS row |
| L6 | Repeat measurement looks like new biology | U_rep (H2) |
| L7 | Batch or site in a layer | TCGA folds grouped by tissue source site as a second run. CCLE RRBS batch as a covariate |
| L8 | CRISPR cutting effect of amplified regions | Chronos-corrected effect, plus the RNAi screen, which has no cutting effect |
| L9 | Different sample counts per layer | Each layer is compared with M on the same samples. A common-sample run is also reported |
| L10 | Missing values in MS protein | Proteins quantified in at least 80 percent of samples. Imputation inside folds |
| L11 | Winner's curse on exception lists | Lists are found in one half of the samples or in one system and re-scored in the other |
| L12 | Correlated labels across the split of H5 | The split is by label cluster and by system, never by label |
| L13 | Platform gap between tumors and cell lines | The tumor to cell line methylation test uses 450K in both (TCGA and the Sanger set) |
| L14 | Score once | Bars, label lists and the Tier 2 sample are frozen in PREREG_v223 and a hash file before the scale-up fits |

### 3.6 Compute

Per-fit times are estimates and are measured in the pilot. Ridge for all continuous labels of one system is one SVD per
fold and feature set, so Tier 1 is cheap. GPU jobs run the gpu-queue-pick check first. ARC is in use by v222, so the pilot
runs on Deepmed2 (20 cores, two 24 GB GPUs, run with nice) and the scale-up waits for free ARC slots.

| Block | CPU core-hours | GPU-hours | Where |
|---|---|---|---|
| Step 0 downloads and label-only build | 60 | 0 | Deepmed2 |
| Pilot (section 6) | 300 | 10 | Deepmed2 |
| H1 Tier 1, all labels, 3 systems | 2,500 | 150 | tinkercliffs CPU, falcon A30 |
| H2 repeat-measurement runs | 400 | 20 | tinkercliffs, falcon |
| H3 protein runs and the CPTAC gene-level map | 800 | 40 | tinkercliffs, falcon |
| H4 composition runs and transcript-level runs | 900 | 40 | tinkercliffs, falcon |
| H5 law (fits on label features only) | 100 | 0 | Deepmed2 |
| Tier 2 model panel (300 labels, deep rows on 120) | 1,500 | 250 | tinkercliffs, falcon |
| Total | about 6,500 (about 400 node-hours at 16 cores) | about 500 | caps 9,000 and 700 |

### 3.7 Optional extension (not needed for any hypothesis)

TCGA ATAC-seq (Corces 2018 [R27], 410 tumors, 23 cancers, open at GDC) as one more layer that sits before mRNA. H1
predicts a high mediated share. Run only if H1 to H3 pass and time allows. Single-cell multiome sets are too small for
label-level tests and are left out. Large metastatic cohorts need controlled access and are left out.

---

## 4. Hypotheses

Each hypothesis has one primary test that decides it. Secondary tests are always reported and never change the verdict.
All bars below are fixed again, with power numbers, in PREREG_v223 after step 0 and before the pilot is scored.

### H1. Gene expression mediates most of the label signal of the layers before it

**Mechanism.** Methylation, copy number and miRNA act on the cell mostly by changing transcript levels. A phenotype that
depends on them should be readable from mRNA.

**Direction.** High mediated share for all three layers, in tumors and in cell lines. Order of mediated share: miRNA at or
above methylation, both above protein (H3).

**Primary test and bar.** Pooled mediated share for methylation, copy number and miRNA in each system: TCGA, CPTAC (CPTAC-3
cohorts for methylation) and DepMap. That gives 9 cells. Pass: the pooled mediated share is at least 0.80 with the lower end
of the 95 percent interval at least 0.70 in at least 8 of 9 cells, and the planted check passes.

**Negative control.** U_perm must give a pooled share kept whose interval includes 0 in all 9 cells. Shuffled labels must
give T not above 0.

**Positive controls.** MLH1 promoter methylation and MSI (mediated, PC1 in section 5). DICER1 hotspot mutation in uterine tumors
must show a miRNA unique part above the controls (not mediated). If the estimator cannot see this known case it is too weak.

**Secondary.** Split by family. Learning curves. Within-lineage runs. The split into U_recode and U_resid.

| Item | Detail |
|---|---|
| Data | all three systems; layers methylation, copy number, miRNA; section 3.1 |
| Labels | all families except those banned for the layer; about 7,500 to 11,500 |
| Models | rows 1 and 5 (Tier 1); all rows on the 300-label sample |
| Metrics | pooled mediated share and interval; share of labels with U above U_perm |
| Leak checks | L1 to L5, L7 to L9, L14 |
| Compute | 2,500 core-hours, 150 GPU-hours |

**What a fail means.** If the mediated share is below 0.5 in any system after the leak checks, the seed idea is wrong there.
That would be a larger finding than a pass, and the plan stops for a new design (section 6).

### H2. The gain from an added layer is no larger than the gain from a second mRNA measurement

**Mechanism.** One mRNA profile is a noisy read-out of the cell state. A second layer that tracks the same state adds
signal by averaging out that noise. It needs no biology of its own to do so. Upadhya 2022 showed that noise explains much
of the mRNA to protein gap; the same logic has not been applied to integration gain.

**Direction.** For methylation, copy number and miRNA: U is about equal to U_rep. Most of U is U_recode, and U_resid is near
the control. This is the hypothesis that can surprise us in both directions.

**Primary test and bar.** DepMap lines that have both DepMap and Sanger RNA-seq. For each of the three layers, the pooled
ratio U / U_rep over dependency, drug and metabolite labels. Pass (denoising holds): the upper end of the 95 percent
interval of the ratio is below 1.5 for at least 2 of the 3 layers. Clear fail (real bypass): the lower end is above 2.0 for
at least 2 of 3. Anything between is reported as not decided.

**Replication (secondary).** The same ratio in TCGA cohorts that have Agilent arrays next to RNA-seq. A mirrored design
with the Sanger CRISPR screen as the label and Sanger RNA as M, DepMap RNA as R. A second methylation measurement (Sanger
450K next to CCLE RRBS) to size the noise in methylation itself.

**Negative control.** U_perm for R (a shuffled second mRNA matrix) must be 0. A second measurement must not help on
shuffled labels.

**Known limit.** Stocks of one cell line differ between labs, so R is a repeat with some drift. The mirrored design
bounds this.

| Item | Detail |
|---|---|
| Data | DepMap and Sanger RNA-seq on shared lines; CCLE RRBS, miRNA, copy number; TCGA Agilent cohorts |
| Labels | DepMap dependency, drug, metabolite (about 5,000 to 9,000 on the shared lines); TCGA mutation, clinical and composition labels in array cohorts (about 400) |
| Models | rows 1 and 5; all rows on 100 DepMap labels of the Tier 2 sample |
| Metrics | pooled U / U_rep; U_recode and U_resid; learning curve of U and U_rep |
| Leak checks | L3 to L6, L8, L9, L11 |
| Compute | 400 core-hours, 20 GPU-hours |

**What each outcome means.** Pass: the usual integration gain is a repeat-measurement gain, and the exceptions of H3 and
H4 are what is left. Fail: layers before mRNA hold real extra signal, and H4 and H5 must explain a larger effect.

### H3. Protein carries signal that mRNA lacks and it sits in buffered genes and in loss events that spare the transcript

**Mechanism.** Three routes skip the transcript. (a) Dosage buffering: subunits of complexes are held at the level the
complex needs, so protein and mRNA part ways after copy-number change. (b) Loss of function with the transcript kept:
truncating or unstable variants lower the protein more than the mRNA. (c) Signalling state: phosphorylation is set by
kinase activity, not by transcript level.

**Direction.** The share kept by MS protein is at least twice the share kept by methylation, copy number or miRNA on the
same samples and labels. The protein unique part is above the repeat control (the reverse of H2).

**Primary test and bar.** In CCLE (Sanger MS set, 949 lines) on dependency and drug labels: pooled U_protein / U_rep has a
lower interval end above 1.5, and the pooled share kept by protein is at least 2 times that of each of the three earlier
layers. Both must hold, and the same direction must hold in the Nusinow set (375 lines) and for CPTAC phenotype labels.

**Mechanism tests (secondary, each with its own bar).**
- Buffering. A per-gene buffering score is computed in CPTAC tumors (copy number to mRNA to protein, by the method of
  Goncalves 2017). In cell lines, the proteins whose features carry the unique part must be enriched for the top quarter of
  buffered genes: odds ratio at least 2, p below 0.001. The reverse direction (score from cell lines, test in CPTAC) must agree.
- Transcript-sparing loss. For tumor suppressors with truncating mutations, the partner dependency must be predicted
  better by the suppressor's protein than by its mRNA (section 5.2, P1).
- Signalling. For kinase inhibitors, the RPPA phosphosites of the drug's own pathway must carry more unique part than
  phosphosites of other pathways (odds ratio at least 2), in PRISM and again in GDSC.

**Negative controls.** Proteins in the top quarter of reliability-adjusted mRNA to protein correlation (scores from
Upadhya 2022) must show a share kept no higher than the repeat control. Shuffled complex membership must give an odds ratio
near 1. A random subset of mRNA genes of the same size as the protein set must not gain what protein gains.

| Item | Detail |
|---|---|
| Data | Sanger MS (949 lines), Nusinow MS (375 lines), CCLE RPPA, CPTAC protein and phosphoprotein (10 cohorts), TCGA RPPA |
| Labels | DepMap dependency, drug, metabolite on lines with protein; CPTAC phenotype labels (about 250); CPTAC gene-level targets (about 9,000) for the buffering score |
| Models | rows 1 and 5; all rows on the Tier 2 labels that have protein |
| Metrics | pooled share kept; U / U_rep; enrichment odds ratios |
| Leak checks | L3 to L6, L9 to L11, L14 |
| Compute | 800 core-hours, 40 GPU-hours |

**What is new against Goncalves 2022.** That paper lists protein markers not found at transcript level. It does not size
the gain against a repeat control, and it does not test a mechanism with the gene list fixed in tumors.

### H4. The methylation exception has two sources

**H4a. Composition and history in tumors only.**

Mechanism: methylation is a stable mark of cell type and of a tissue's past (age, cell divisions, exposure). mRNA reports
the present state. A tumor sample mixes cell types, and methylation counts them well.

Direction: in TCGA the methylation unique part sits in composition and history labels, not in driver or pathway labels.
For driver labels shared by tumors and cell lines, methylation keeps less in cell lines.

Primary test and bar (two parts, both needed):
1. TCGA: pooled share kept by methylation for composition and history labels is at least 3 times the pooled share kept for
   driver-mutation and pathway labels.
2. Matched driver labels (same gene and lineage in TCGA and in cell lines, both on 450K): adding composition covariates
   (purity, lymphocyte and stromal share) to the base removes at least half of the tumor value, and the cell line value is
   at most half of the tumor value before adjustment.

Negative control: the same two tests for miRNA and for a shuffled methylation matrix. Positive control: age must show a
methylation unique part (the known clock, Horvath 2013 [R28]).

The outcome that would surprise us: the cell line value is equal or higher. B3b (v216) points that way for MSI and EBV.
Then composition is not the cause and H4b must carry the methylation exception alone.

**H4b. Isoform-hidden promoter silencing in both systems.**

Mechanism: many genes have more than one promoter. Methylation can shut one promoter and change the isoform while the
gene-level count stays the same. Then methylation holds signal that gene-level mRNA hides but transcript-level mRNA shows.

Direction: where methylation keeps a unique part above the repeat control, transcript-level mRNA removes it.

Primary test and bar: take the labels with a methylation unique part above U_rep (FDR 0.05) in a discovery half of the
samples. In the other half, replace gene-level M with transcript-level M. Pass: the pooled methylation unique part falls
by at least half in DepMap and in TCGA, and the methylation features that carry it lie in genes with two or more active
promoters more often than matched genes (odds ratio at least 2, p below 0.001).

Negative controls: the same swap must not cut the unique part of copy number or protein by half (the effect must be
specific to methylation). Adding a second gene-level mRNA measurement in place of transcript-level mRNA must cut it less.

| Item | Detail |
|---|---|
| Data | TCGA 450K, Sanger cell line 450K, CCLE RRBS, transcript-level mRNA (Xena for TCGA, DepMap portal for lines), composition tables |
| Labels | TCGA composition (about 60), history and clinical (about 250), driver and pathway (about 600); matched driver labels in both systems (expected 80 to 150); DepMap dependency, drug, metabolite |
| Models | rows 1 and 5; all rows on the Tier 2 labels |
| Metrics | pooled share kept by family; ratio of tumor to cell line values; the fall in U after the transcript-level swap; enrichment odds ratio |
| Leak checks | L1, L3 to L7, L9, L11, L13 |
| Compute | 900 core-hours, 40 GPU-hours |

### H5. The share kept by a layer can be predicted from the label's biology before any fit

**Mechanism.** If H3 and H4 name the true routes around mRNA, then knowing which route a label depends on tells us in
advance whether a layer will add to mRNA.

**Design.** Each label gets features that need no fit on that label: its family; for gene-centred labels (dependency,
mutation, drug target) the gene's buffering score, complex membership, paralog count, number of promoters, CpG island
promoter flag and measurement reliability; for sample-level labels whether it is a composition, history or state label.
A simple model (ridge and a small boosted model) maps these features to the observed share kept per layer.

**Primary test and bar.** Train on TCGA and CPTAC labels, test on DepMap labels, and the reverse. Pass in both directions:
Spearman between predicted and observed share kept at least 0.30 with permutation p below 0.001 over label clusters, and
AUROC at least 0.70 for the call "this layer adds beyond the repeat control". The law must also beat two plain baselines:
the label family alone, and the total signal T alone.

**Secondary.** Held-out label clusters inside one system (70 to 30 split by cluster). A use test: on held-out labels,
measuring only the layer the law names must reach at least 0.80 of the gain of the best single added layer, and a random
layer must do worse.

**Negative control.** Label features shuffled across labels inside a family. A law fit on shuffled share kept.

**Note on the bar.** Earlier tests of this kind here missed higher bars with few tasks (B6: rho 0.32 over 40 tasks against
a bar of 0.5; B2 prediction: AUC 0.499). The target then was the gain of late fusion, which was near 1 for most tasks and
left little to predict. The target now is the share kept, over thousands of labels. The bar of 0.30 is set for that case,
and the held-out system is what makes it a strong test.

| Item | Detail |
|---|---|
| Data | outputs of H1 to H4; public gene annotation (complex lists, paralog lists, promoter counts from Demircioglu 2019) |
| Labels | all labels with T above null |
| Models | ridge and boosted trees on label features |
| Metrics | Spearman, AUROC, share of best gain reached |
| Leak checks | L11, L12, L14 |
| Compute | 100 core-hours |

---

## 5. Biology validation beyond prediction

### 5.1 Known biology the plan must recover

These are run first on the full data. If more than 2 of the 10 fail, the estimator or the data build is at fault and
no hypothesis is scored until that is fixed.

| # | Known case | What the plan must show |
|---|---|---|
| PC1 | MLH1 promoter methylation causes MSI by silencing MLH1 (B1a to B1c already pass) | Methylation has high T for MSI; mediated share above 0.8, because MLH1 mRNA carries it |
| PC2 | CDKN2A loss by deletion or promoter methylation | CDKN2A-loss labels: methylation and copy number signal mediated by CDKN2A mRNA |
| PC3 | MGMT promoter methylation and temozolomide response | Mediated by MGMT mRNA in glioma lines and tumors |
| PC4 | RPP25 methylation marks RPP25L dependency; LDHB methylation marks LDHA dependency (Ghandi 2019) | Both recovered as high T for methylation. The plan predicts both are mediated (the paralog's mRNA carries the signal). If they are not, that is a finding for H4b |
| PC5 | Complex subunits are buffered at protein level (Goncalves 2017; Schukken 2022) | The CPTAC buffering score ranks ribosome, proteasome and chaperonin subunits high |
| PC6 | TP53 missense variants raise p53 protein without raising mRNA | RPPA p53 adds to mRNA for TP53 mutation labels and for MDM2 dependency |
| PC7 | PTEN protein loss without mRNA loss and PI3K pathway dependence | PTEN protein adds to PTEN mRNA |
| PC8 | DICER1 hotspot mutation shifts miRNA arm ratios | miRNA unique part above controls (the one miRNA exception) |
| PC9 | Age can be read from methylation (Horvath 2013) | Methylation unique part for age above controls, in tumors and from donor age in cell lines |
| PC10 | Amplified regions give a CRISPR cutting effect | Copy number unique part for CRISPR dependency falls in RNAi |

### 5.2 New specific predictions with held-out checks

| # | Prediction | Discovery | Held-out check | Fail rule |
|---|---|---|---|---|
| P1 | For tumor suppressors hit by truncating variants (first cases: ARID1A with ARID1B dependency, SMARCA4 with SMARCA2 dependency, RB1 with CDK4 and CDK6 inhibitor response), the suppressor's protein predicts the partner dependency better than its mRNA, beyond the repeat control | Sanger MS set | Nusinow MS set, and RNAi in place of CRISPR | protein no better than mRNA in the held-out set for at least 2 of 3 named pairs |
| P2 | There is a short list (expected 20 to 100 of several thousand) of dependencies that methylation predicts beyond mRNA and beyond the repeat control. Most are in genes with two or more promoters, and transcript-level mRNA recovers them | half of the CCLE RRBS lines | other half; Sanger 450K in place of RRBS; RNAi in place of CRISPR | fewer than half of the list keeps U above U_rep in the held-out half |
| P3 | Copy number adds nothing to mRNA for dependency once the cutting effect is removed | CRISPR | RNAi | pooled copy-number share kept in RNAi has an interval that excludes 0 |
| P4 | In tumors, methylation adds to mRNA for the image-based lymphocyte fraction. In cell lines the same methylation features add nothing for any label | TCGA cancers with image data, half of the patients | other half; cell lines | no gain in the held-out half |
| P5 | Genes ranked as buffered in CPTAC tumors are the genes whose protein adds most to mRNA for dependency labels in cell lines | CPTAC | Sanger MS and Nusinow MS | odds ratio below 1.5 in both sets |
| P6 | Phosphosites of a kinase inhibitor's own pathway add to mRNA for that drug in one screen and again in a second screen | PRISM | GDSC | fewer than half of the drug and site pairs repeat |

P1, P2 and P5 name genes. They are the predictions a wet lab could follow up, and they are what turns the paper from a
benchmark into a biology paper.

---

## 6. Order of work and go or no-go

### Step 0. Build
About 2 days. No fit.
Downloads to Deepmed2. Label-only build by the count rules. Overlap table per layer. Planted check. Then PREREG_v223 with
final bars and power, and a hash file. Ledger rows start at E64.

Stop rules for step 0:
- S0a: fewer than 400 cell lines have both DepMap and Sanger RNA-seq with CRISPR data. Then H2 has no primary test in cell
  lines and moves to TCGA array cohorts only (weaker).
- S0b: fewer than 2,000 DepMap labels pass the count rules. Then the "thousands of labels" claim is dropped from the title.

### Step 1. Pilot
Under 1 week, about 300 core-hours, on Deepmed2.
DepMap only plus 6 TCGA cohorts. Ridge row only, with one boosted-tree check on 200 labels. Layers: copy number, RRBS,
miRNA, RPPA, MS protein. Controls: U_perm and U_rep. Split-half reliability.

Kill rules, read in this order:

| Rule | Condition | Action |
|---|---|---|
| K1 | Split-half Spearman of per-label U is below 0.2 for every layer | The quantity is noise at this sample size. Stop v223. Keep the v222 paper |
| K2 | Pooled mediated share is below 0.5 for any of methylation, copy number or miRNA, after leak checks L1, L5 and L7 | H1 is false as stated. Stop the scale-up. Write a new plan around the non-mediated signal |
| K3 | No layer, protein included, has U above U_perm in more than 5 percent of labels | No exceptions exist. The paper would only repeat known work. Stop v223 |
| K4 | Fewer than 150 labels (in at least 30 clusters) have U above U_rep for any layer | H5 has nothing to predict. Drop H5. Go on with H1 to H4 only if H2 passes clearly |
| K5 | The boosted-tree check disagrees with ridge (Spearman below 0.4 over 200 labels) | Pause. Make boosted trees a second Tier 1 row for all labels before scaling (adds about 150 GPU-hours) |

Go rule: K1 to K3 not met, and at least one of these holds: H2 reads as a clear pass or a clear fail, or protein beats the
repeat control (H3 direction).

Pilot outcomes and what follows:
- A. Mediation holds, protein beats the control, some methylation labels beat the control. Full plan, H1 to H5.
- B. Mediation holds and nothing beats the repeat control. Narrow paper: H1 plus H2, with TCGA replication. Ask the lead
  before scaling, because this is a one-claim paper.
- C. Mediation fails (K2). New plan.
- D. Noise (K1) or nothing to explain (K3). Stop.

### Step 2. Scale-up
About 3 to 4 weeks of wall time.
Order: H1 Tier 1 on all systems, then H2 replication, then H3 and H4 in parallel, then the Tier 2 model panel, then H5 last
(it needs the outputs of the others). Each hypothesis is scored once. No bar changes after the freeze.

Stop rules in the scale-up:
- S2a: H1 passes in DepMap but fails in TCGA or CPTAC. Report by system. Do not pool. The cross-system title is dropped.
- S2b: H3 primary fails in the Sanger set. Do not run its mechanism tests as confirmatory; report them as descriptive.
- S2c: H4a and H4b both fail. The methylation exception has no named cause. H5 runs with protein features only.
- S2d: total compute passes the caps (9,000 core-hours, 700 GPU-hours). Stop and report what is done.

---

## 7. Fit with the results we already have

### 7.1 Current findings that become supporting figures

| Current finding | New role |
|---|---|
| mRNA alone ties three-omic late fusion, in TCGA (ratio 1.002, 41 tasks) and outside (v220) | Opening panel. The classifier-level view of mediation, before the label-level estimate |
| MLH1 chain from methylation to mRNA to protein (B1a to B1c) | The worked example of a mediated signal (PC1). Fits the new story better than the old one |
| Methylation signal for MSI and EBV survives purity adjustment (B3b) | A control inside H4a. It warns that composition is not the whole story |
| Held-out winners are within fold noise (v218) | Supports H2: little real gain is left to win. The null method is reused for U_perm |
| Eight method designs found no headroom | One supplement panel. Mediation and denoising explain why |
| Scores travel to outside cohorts and rankings do not (v220) | Supplement. Motivates label-level estimates in place of model rankings |
| The class map (v217), strong only on methylation-cluster labels | Supplement, as the reason for the circular-label rule |
| The silencing index did not predict the gain (B6, rho 0.32) and methylation share did not replicate (v217 S1) | Read after the fact as what mediation expects: silencing acts through mRNA, so it should not predict a gain. Marked as post hoc |
| v222 learning curves and missing-omic runs | Reused. Learning curves test whether U_recode shrinks with sample size |
| Polycomb enrichment, EBV immune genes, glioma groups, survival tests | Stay in the supplement table of all pre-registered tests |

The benchmark protocol (shared folds, tuning inside folds, freeze, score once, public ledger) carries over unchanged.

### 7.2 Title and story if H1 to H3 pass

Title options (no question, comma or semicolon):
- **Gene expression carries most of the signal in cancer multi-omic data and the exceptions follow regulation that bypasses the transcript**
- Where other molecular layers add to gene expression in cancer
- A map of the label signal that bypasses the transcript in tumors and cell lines

Story in one paragraph. Multi-omic profiling assumes that each layer adds to the others, yet tests keep finding that gene
expression alone is enough. We asked why, and where it is not. Across about ten thousand labels in tumors, tumor
proteogenomic cohorts and cell lines, at least four fifths of the signal that methylation, copy number and miRNA hold about
a label is already in gene expression. What these layers add is about what a second expression measurement adds. Protein is
different: it keeps signal beyond that control, in buffered complex subunits and in loss events that spare the transcript.
The remaining methylation signal has two named sources. A rule built from these routes predicts, before any model is fit,
which labels gain from which layer, in a system it was not built on. The earlier benchmark results (the tie of mRNA with
late fusion, winners within noise, eight failed methods) become the opening evidence that there is little to gain and the
reason to ask where the gain lives.

If only H1 and H2 pass: a shorter paper on denoising, with the benchmark as its first half. If H1 passes and H2 to H5 fail
or are undecided: the v222 paper gains one section (mediation sized over thousands of labels) and stays a benchmark paper.

---

## 8. What this plan cannot show

- Cause. "Mediated" here means the signal is shared with mRNA in a predictive sense. It is not a causal mediation estimate.
  The text must say "carried by" and "shared with", and use "mediates" only with this definition next to it.
- A zero unique part does not prove a layer is useless for other tasks (clustering, early detection, cell-free DNA).
- Cell lines lack the tumor microenvironment, and their methylation drifts in culture. H4a reads the tumor to cell line
  gap with this in mind and uses one platform for both.
- Sample counts for MS protein (375 and 949 lines) are lower than for mRNA. Learning curves show where the answer could change.
- The second mRNA measurement in cell lines comes from another lab's stock of the line, so it is a repeat with some drift.

---

## References
All were checked to exist on 2026-11-24. The PubMed id is given. No venue is named.


- [R1] Crawford 2022. Widespread redundancy in -omics profiles of cancer mutation states. PMID 35761387.
- [R2] Dempster 2020. Gene expression has more power for predicting in vitro cancer cell vulnerabilities than genomics. Preprint, doi 10.1101/2020.02.21.959627.
- [R3] Shi 2024. Building a translational cancer dependency map for The Cancer Genome Atlas. PMC11358024.
- [R4] Li 2024. Does combining numerous data types in multi-omics data improve or hinder performance in survival prediction. PMC11370316.
- [R5] Iorio 2016. A landscape of pharmacogenomic interactions in cancer. PMID 27397505.
- [R6] Goncalves 2022. Pan-cancer proteomic map of 949 human cell lines. PMID 35839778.
- [R7] Nusinow 2020. Quantitative proteomics of the Cancer Cell Line Encyclopedia. PMID 31978347.
- [R8] Chen 2020. Predicting cancer cell line dependencies from the protein expression data of reverse-phase protein arrays. PMID 32330068.
- [R9] Goncalves 2017. Widespread post-transcriptional attenuation of genomic copy-number variation in cancer. PMID 29032074.
- [R10] Sousa 2019. Multi-omics characterization of interaction-mediated control of human protein abundance levels. PMID 31239291.
- [R11] Schukken 2022. Extensive protein dosage compensation in aneuploid human cancers. PMID 35701073.
- [R12] Senger 2022. Regulation of protein complex partners as a compensatory mechanism in aneuploid tumors. PMID 35575458.
- [R13] Yang 2020. Community assessment of the predictability of cancer protein and phosphoprotein levels from genomics and transcriptomics. PMID 32710834.
- [R14] Upadhya 2022. Experimental reproducibility limits the correlation between mRNA and protein abundances in tumor proteomic profiles. PMID 36160043.
- [R15] Ghandi 2019. Next-generation characterization of the Cancer Cell Line Encyclopedia. PMID 31068700.
- [R16] Demircioglu 2019. A pan-cancer transcriptome analysis reveals pervasive regulation through alternative promoters. PMID 31491388.
- [R17] Zhang 2025. Evaluating an information theoretic approach for selecting multimodal data fusion methods. PMID 40354908.
- [R18] Warren 2021. Global computational alignment of tumor and cell line transcriptional profiles. PMID 33397959.
- [R19] Saltz 2018. Spatial organization and molecular correlation of tumor-infiltrating lymphocytes using deep learning on pathology images. PMID 29617659.
- [R20] Thorsson 2018. The immune landscape of cancer. PMID 29628290.
- [R21] Sanchez-Vega 2018. Oncogenic signaling pathways in The Cancer Genome Atlas. PMID 29625050.
- [R22] Bailey 2018. Comprehensive characterization of cancer driver genes and mutations. PMID 29625053.
- [R23] Taylor 2018. Genomic and functional approaches to understanding cancer aneuploidy. PMID 29622463.
- [R24] Liu 2018. An integrated TCGA pan-cancer clinical data resource to drive high-quality survival outcome analytics. PMID 29625055.
- [R25] Aran 2015. Systematic pan-cancer analysis of tumour purity. PMID 26634437.
- [R26] Li 2023. Proteogenomic data and resources for pan-cancer analysis. PMID 37582339. See also Li 2023, Pan-cancer proteogenomics connects oncogenic drivers to functional states, PMID 37582357.
- [R27] Corces 2018. The chromatin accessibility landscape of primary human cancers. PMID 30361341.
- [R28] Horvath 2013. DNA methylation age of human tissues and cell types. PMID 24138928.
- Also used for data: Li 2019, The landscape of cancer cell line metabolism, PMID 31068703 (CCLE metabolite table).

Not checked and so not cited: the papers behind the Chronos, DEMETER2, PRISM and GDSC2 data sets, and the multiple-kernel,
MOFA+, DIABLO and MOGONET method papers. Add them at the pre-registration step after each is checked.


---

## Amendment A1 (before any score)

Date: 2026-11-25. Made after step 0 (docs/STEP0_v223.md) and before any pilot score. No label was read against any omic value.

- **A1.1.** In cell lines, the second mRNA measurement for H2 is the Sanger/GDSC array expression (about 1,000 lines). Reason: the tumor arm of H2 already uses RNA-seq plus array (TCGA Agilent), so both systems now use the same design, an RNA-seq primary and an array repeat. The Sanger RNA-seq overlap (137 lines) is too small for the rule in S0a.
- **A1.2.** Stop rule S0a stays (at least 400 lines with DepMap mRNA, CRISPR and the second measurement). It is now checked against the array. The array data are downloaded with their source and sha256, and the overlap is counted. If it is below 400, stop and report to the lead. H2 then runs in TCGA array cohorts only, as this plan says.
- **A1.3.** Gene matching: use only genes present in both the RNA-seq and the array data, and use the same gene set for every layer comparison in H2. The repeat control and the other layers are then judged on the same labels and lines.
- **A1.4.** The 137 lines with two RNA-seq measurements run as a descriptive side check (RNA-seq repeat against array repeat). They get no pass bar and are never pooled.
- **A1.5.** The changed counts (RNAi, drugs, drivers, clinical, tumors with both platforms) are reported in the freeze as the real numbers. No other rule changes.


## Amendment A2 (before any score)

Date: 2026-11-25. Made after the check in A1.2 and before any pilot score. No label was read against any omic value.

- **A2.1.** The pilot goes ahead now. Its three kill rules (split-half reliability, mediated share, shuffled control) do not need the second measurement. In the pilot, H2 runs in the TCGA RNA-seq plus array cohorts only, as the fallback in this plan says. The cell line cells of the pilot have no repeat control.
- **A2.2.** The cell-line arm of H2 is deferred to the scale-up. It runs only if the full E-MTAB-3610 array (raw CEL files, RMA with a standard pipeline fixed before any look at labels) gives at least 400 lines with DepMap mRNA and CRISPR. The 400 bar stays. If the array gives fewer, H2 is a tumor-only result and the paper says so.
- **A2.3.** The RMA job runs on ARC, not Deepmed2. The CEL files are downloaded on ARC straight from EBI. The job has low priority and must never delay the pilot. If R with affy or oligo and the HG-U219 annotation cannot be installed on ARC in one try, that is written down and left for the scale-up decision.
- **A2.4.** The third-party copy of the GDSC array expression found on Zenodo (record 4306639, 382 lines) is recorded in docs/STEP0_v223.md as found but not used for any test, because it is a third-party file with only 382 lines.
