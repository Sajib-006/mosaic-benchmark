# Pre-registration v216: biology analyses B1 to B6

Written 2026-11-06 before any new label or outside cohort was compared. Pass bars below are frozen. They do not change after this commit.
Source plan: `docs/PAPER_PLAN_analysis.md` section 5b. Prereg commit hash: see line "PREREG COMMIT" below (added in a second commit that only adds that line).

What was checked before freezing (metadata only: file names, column names, sample counts, class counts of the label columns, no group comparison):

| Item in plan | Check | Result |
|---|---|---|
| PDC study id for CPTAC-3 UCEC proteome | PDC GraphQL | PDC000125, "CPTAC UCEC Discovery Study - Proteome", TMT10, 123 cases. Data used: the cBioPortal datahub copy `ucec_cptac_2020/data_protein_quantification.txt` (built from this study), 95 tumor columns, row `MLH1|MLH1` exists |
| GSE39582 labels | series matrix header | GPL570, 585 samples (443 discovery, 123 validation, 19 non-tumoral). `mmr.status`: 459 pMMR, 77 dMMR, 49 N/A. `cimp.status`: 420 minus, 93 plus, 72 N/A |
| ACRG GSE62254 | series matrix header | GPL570, 300 tumors, GEO has only `patient: N`, no EBV or MSI. EBV and MSI-h come from the Cristescu 2015 supplement `41591_2015_BFnm3850_MOESM30_ESM.xlsx`, sheet "Figure 1b top", columns `sample` (= GEO patient number), `EBV`, `MSI-h assay status`. That sheet has 191 tumors, 12 EBV positive (a small group, stated now) |
| Glioma methylation cohort | series matrix header | GSE36278 (GPL13534, 450K): 136 primary glioblastoma + 6 non-neoplastic, `idh1 status` WT 114 / MUT 22. Caveat now: mostly pediatric and young adult GBM, so IDH-mutant is 16 percent. CGGA methylation is not on GEO and is dropped. |
| Prostate DNA fusion cohort | cBioPortal datahub | `prad_eururol_2017` (whole genome + RNA-seq, 65 tumors, SV file with `DNA_support` column and gene columns). CPC-GENE stays controlled access and is dropped. Fallbacks (SU2C 2019 etc.) are not used, to avoid choosing after seeing data |
| TCGA ABSOLUTE purity | GDC PanCanAtlas page | `TCGA_mastercalls.abs_tables_JSedit.fixed.txt`, GDC id 4f277128-f793-4354-a13d-30cc7fe9f6b5, column `purity` |
| TCGA leukocyte fraction | GDC PanImmune page | `TCGA_all_leuk_estimate.masked.20170107.tsv`, GDC id 6f75c9d7-5134-4ed1-b8f3-72856c98a4e8 (cancer, barcode, fraction) |
| MSigDB sets (B2) | download test | BENPORATH_PRC2_TARGETS and BENPORATH_ES_WITH_H3K27ME3 both download |
| TCGA-CDR (B5) | GDC PanCanAtlas page | listed on the page |
| MANTIS scores (B4) | not found on the GDC page | To check at B4 run time. If no MSI score exists, the B4 MSI evidence is dropped, others stay |
| ESTIMATE for CPTAC | not needed in this round | B7 is not pre-registered here |

Stored predictions used by B3: `artifacts/bench_v193/simple/<set>/pred_fold<k>.csv` (method `late_equal` = LE; `idx` = row in the set, ids from `bench_data_v193.load`) and `artifacts/bench_v204/mrna_only_lr/<set>/prob_fold<k>.npy` (mRNA-only, same fold test order as folds.json). Folds 0 to 24 where stored.

Global rules: two-sided tests unless stated; Mann-Whitney U for two-group continuous comparisons; Fisher exact for 2x2; BH only where stated. A test with fewer than 8 samples in a group or fewer than 40 samples in total is "NOT TESTABLE" and counts as FAIL against the bar. Results are reported as raw values, AUC, odds ratios.

---

## B1. Replication in independent cohorts

Hypothesis: the carrier-omic findings hold in cohorts not used for any design choice, and the methylation signal reaches the protein.

| Id | Cohort and data | Label | Test | Frozen pass bar |
|---|---|---|---|---|
| B1a | CPTAC-3 UCEC, PDC000125 proteome (cBioPortal `ucec_cptac_2020`), tumors with protein and MSI label | DNA MSIsensor MSI-H vs MSS, the same clinical column as v213 (`docs/BIO_FINDINGS_v212.md`) | MLH1 protein (`MLH1\|MLH1`, TMT log ratio) lower in MSI-H: Mann-Whitney p, AUC for lower value = MSI | p below 0.001 AND AUC at least 0.85. Plan said 138 tumors; the proteome file has 95, so n is whatever overlaps; the bar is unchanged. Chain plot (methylation to mRNA to protein, Spearman) is descriptive, no bar |
| B1b | GSE39582 tumors only (dataset not "Non Tumoral"), GPL570 | `mmr.status` dMMR vs pMMR (N/A dropped) | MLH1 mRNA = mean over all GPL570 probe sets with gene symbol MLH1 in the GEO platform table (rule fixed now, no probe picked from the data), lower in dMMR, Mann-Whitney | p below 0.001 AND direction lower in dMMR |
| B1c | GSE39582 tumors, both labels present | `cimp.status` plus vs minus by dMMR vs pMMR | Fisher exact, one table | p below 0.001 AND odds ratio above 1 (CIMP-plus enriched in dMMR) |
| B1d | ACRG GSE62254 EBV (Cristescu supplement MOESM30 "Figure 1b top", EBV 0/1, 191 tumors with GEO match by patient number) | EBV 1 vs 0 | CD274 and PDCD1LG2 each = mean over all GPL570 probe sets with that symbol; Mann-Whitney, higher in EBV | BOTH p below 0.01 AND higher in EBV (same direction as TCGA). Only 12 EBV tumors; this is a power limit, not a changed bar |
| B1e | GSE36278, 450K beta values, 136 primary glioblastoma (non-neoplastic dropped) | `idh1 status` MUT vs WT | PC1 of the 5,000 most variable probes (probes with no missing value), then 2-means split on PC1 (no labels used); the cluster with more IDH-MUT is called mutant | accuracy at least 0.90 AND balanced accuracy at least 0.90 (accuracy alone is 0.84 for all-WT) |
| B1f | `prad_eururol_2017`, RNA-seq FPKM log2(x+1), 65 tumors | ERG DNA fusion = any SV row with ERG as site 1 or site 2 and `DNA_support` = Yes | AUC of ERG expression for the fusion label | AUC at least 0.95 AND at least 8 fusion-positive tumors (else NOT TESTABLE = FAIL) |

---

## B2. Pan-cancer epigenetic carrier signature (not run in round 1)
- Hypothesis: classes where methylation carries the label (MSI in UCEC, STAD, COADREAD; EBV in STAD; IDH-mutant LGG; CIMP classes of the methylation-cluster tasks) share a core of hypermethylated promoters that are Polycomb targets. The size of a class's shared-core signal predicts whether methylation helps on tasks not used to build the core.
- Data: TCGA 450K promoter beta (server); MSigDB BENPORATH_PRC2_TARGETS and BENPORATH_ES_WITH_H3K27ME3 (download verified).
- Test: per class, hypermethylated promoters (beta gap at least 0.2, BH q below 0.01). Pairwise overlap between cancers vs a null of promoters matched for CpG density and variance (1,000 draws). Polycomb enrichment by Fisher test. Predictive part: a core score built on design cohorts only, scored on held-out and panel classes, flags classes where methylation-alone AUC is at least mRNA-alone AUC.
- Pass bar: overlap above the null 95th percentile in at least two thirds of cancer pairs; Polycomb enrichment q below 0.01 in at least 4 of 5 class groups; prediction AUC at least 0.75.
- Methylation-cluster labels are circular for classification, so they enter the overlap test only, flagged.

## B3. Tumor purity and immune state

Data: ABSOLUTE purity and leukocyte fraction (ids above), joined to patients by the first 12 characters of the TCGA barcode (sample type 01 only). Stored LE and mRNA-only predictions, all stored TCGA sets (rosmap excluded, not TCGA). Sets from the design, held-out (f_*) and panel (m_*, d_*) groups are all read for this analysis only; no tuning, no method choice.

| Id | Test | Frozen pass bar |
|---|---|---|
| B3a | Per-prediction error (argmax not equal to truth) for LE, one row per test prediction, tumors with purity. Logistic regression of error on purity (coded per 0.2 drop) plus dummies for dataset x true class; standard errors clustered by patient within cancer. Pooled across all sets. Then the same model per cancer type (cancer types with at least 100 tumors with purity). mRNA-only is run the same way as a secondary row | Pooled OR for LE at least 1.3 per 0.2 drop in purity AND p below 0.001 AND OR above 1 in at least two thirds of the cancer types |
| B3b | Methylation-alone one-vs-rest AUC for the target class, tasks MSI in UCEC, EBV in STAD, MSI in COADREAD. Model: L2 logistic regression (C = 0.1, fixed), top 2,000 variance methylation features chosen in the training part, folds 0 to 9 of the shared 5x5 scheme. Adjusted version: inside each training fold every feature is regressed on ABSOLUTE purity (training rows with purity) and the residual is used; test rows use the training coefficients; missing purity gets the training median and is counted | For each of the three tasks, mean AUC (adjusted) at least mean AUC (unadjusted) minus 0.03. All three must hold |
| B3c | Immune state (descriptive, the plan gives no bar): class mean leukocyte fraction for MSI classes (UCEC, COADREAD), EBV (STAD), POLE (UCEC), HNSC classes; Spearman of the across-class SD of leukocyte fraction against LE minus mRNA-only macro-F1 over tasks | No pass or fail. Reported as exploratory |

## B4. Shared errors are biology, not model noise (not run in round 1)
- Hypothesis: tumors that 9 or more of the 11 methods misclassify are mixed or boundary tumors, or have a label that disagrees with DNA evidence.
- Data: stored predictions; PanCanAtlas MSI scores (MANTIS; source to confirm at run time), mutation calls (POLE hotspots, IDH), TCGA EBV calls, ERG fusion calls, PAM50 centroid correlations for BRCA.
- Test: Fisher test of shared errors vs other tumors for DNA-evidence conflict or a small gap between the two nearest class centroids; fresh test on held-out and panel tasks (the design-set audit v173 is disclosed as seen).
- Pass bar: odds ratio at least 2 and p below 0.01 in at least 3 cohorts.

## B5. Survival and clinical links (not run in round 1)
- Hypotheses: (a) the CIMP-low tumors inside IDH-mutant glioma (19 tumors) have worse outcome; (b) where mRNA-only and multi-omic calls disagree, the multi-omic call separates outcome better.
- Data: TCGA-CDR (Liu 2018; OS and PFI, PFI the pre-set endpoint for most cancers).
- Test: Cox models adjusted for age and grade or stage; for (b) a likelihood-ratio test adding the multi-omic call to the mRNA call, endpoints fixed per cancer, Holm across cancers. Power check first.
- Pass bar: (a) hazard ratio at least 1.5, p below 0.05; (b) p below 0.01 in at least 2 cancers after Holm.

## B6. Silencing index (not run in round 1)
- Hypothesis: per class, the share of class-specific promoters whose methylation is anti-correlated with their own gene's expression (Spearman at most -0.3, training rows only) predicts how much methylation-including models gain over mRNA-only.
- Data: all tasks (design, held-out, panel, expanded panel).
- Test: Spearman across tasks with a permutation test; repeat on non-circular tasks only.
- Pass bar: rho at least 0.5 AND permutation p below 0.01 AND it holds on non-circular tasks.

## Addendum A1 (2026-11-06, before any B1 comparison was run): source correction for B1a
The table above named PDC000125 and the cBioPortal `ucec_cptac_2020` file (95 tumors). That is the discovery cohort. The plan and v213 use the confirmatory cohort (138 tumors). The confirmatory proteome file is already on Deepmed2: `data/raw/ucec_cptac_independent/UCEC_confirmatory_proteomics_ratio_median_polishing_log2_tumor_normal_v3.0.cct`, with the MSI label from `UCEC_confirmatory_meta_table_v3.0.xlsx` (`MSI_status`, MSI-H vs MSS, same as v213). B1a uses this file. The bar is unchanged (p below 0.001 and AUC at least 0.85). The discovery protein file stays on disk and is not used for the bar. Probe rule for GPL570: a probe set counts for a gene if the gene is one of the symbols in its `Gene symbol` field (split on "///").

---
PREREG COMMIT: 50cfe00

---
## Addendum A2 (2026-11-10, before any B2, B4, B5 or B6 comparison was run): details the prereg left open
Bars are not changed. Only the missing definitions are written down here. Data checked before this addendum: file names, column names and class counts only.

### B2 details
- Gene-level promoter beta = mean beta of the promoter probes of a gene (the same `cpg_gene_map.tsv.gz` rule as v212: TSS1500, TSS200, 5'UTR, 1stExon). "CpG density" is the number of promoter probes of the gene (bins: 1, 2, 3, 4 to 5, 6 or more). Variance is the gene's variance of promoter beta in the cohort, in 5 quantile bins.
- Signatures (9). The five named classes (the "5 class groups"): MSI in UCEC, MSI in STAD, MSI in COADREAD, EBV in STAD, IDH-mutant in LGG (set `m_lgg_idh`). Class versus all other tumors of the same cohort. CIMP classes of the methylation-cluster tasks (`m_hnsc_meth`, `m_lihc_meth`, `m_pcpg_meth`, `m_thca_meth`): the class with the highest mean promoter beta is the hyper-methylated class, versus the others. These four enter the overlap test only and are flagged circular.
- Hypermethylated promoter: class mean minus rest mean at least 0.2 AND Mann-Whitney BH q below 0.01 (BH over genes within a signature).
- Pairs: all pairs of signatures from different cancers (35 pairs; the two STAD signatures are not paired). Overlap = size of the intersection. Null: for signature B, 1,000 random gene sets with the same size as B, drawn from the genes found in both cohorts, matched to B's genes on the (probe-count bin, variance bin) cell computed in B's cohort; A is fixed. A pair passes if observed overlap is above the 95th percentile of its null. Bar: at least 2/3 of the 35 pairs (24 pairs).
- Polycomb enrichment: Fisher exact test of each of the five named signatures against `BENPORATH_PRC2_TARGETS` (primary), universe = genes with promoter probes in that cohort. `BENPORATH_ES_WITH_H3K27ME3` is a secondary row. BH over the 5 primary tests. Bar: q below 0.01 and odds ratio above 1 in at least 4 of 5.
- Prediction. Core = genes hypermethylated in at least 2 of the five named signatures. For every class (at least 8 samples) of every held-out (`f_*`) and panel (`m_*`, `d_*`) task except `m_lgg_idh`, one-vs-rest: methylation-alone AUC and mRNA-alone AUC (L2 logistic regression C = 0.1, top 2,000 variance features chosen on the training part, z-scored on training, folds 0 to 9 of the shared 5x5 scheme, mean over folds; probe level for methylation, as in B3b). Flag = 1 if methylation-alone AUC is at least mRNA-alone AUC. Core score of a class = mean over core genes of (class mean minus rest mean of gene promoter beta). Prediction AUC = AUC of the core score for the flag, over all classes. Bar 0.75. Number of classes and flags are reported.

### B4 details
- Methods per task = all stored predictions for the task: `enet_concat`, `l2_concat`, `svm_rbf`, `xgboost`, `late_equal`, `late_stack` (`best_simple` is a pick, not a method, and is excluded), mRNA-only LR, plus every stored deep method for that task. A tumor is a "shared error" if at least 9/11 (0.818) of the methods available for the task misclassify it in its fold-wise out-of-fold prediction. Per tumor, the prediction of each method is the most frequent predicted class over its repeats (ties: the class with the lowest index). Tasks with fewer than 7 methods are not used. A task needs at least 8 shared-error tumors, else NOT TESTABLE.
- Evidence feature ("boundary or conflict"): mRNA centroids per class (all rows, top 2,000 variance genes, z-scored, Pearson correlation to each class centroid). A tumor has the flag if its nearest centroid is not its label, OR the gap between its two nearest centroids is in the lowest quartile of the task. One Fisher test per task, shared errors vs other tumors. DNA-evidence conflict from mutation calls is reported descriptively only (MANTIS is not on the GDC PanCanAtlas page; MSI score evidence is dropped as the prereg allows).
- Cohorts for the bar = held-out (`f_*`) and panel (`m_*`, `d_*`) tasks. Bar: odds ratio at least 2 and p below 0.01 in at least 3 tasks. The design-set audit v173 is not used.

### B5 details
- Table: TCGA-CDR in `data/raw/bench_v192/xena/Survival_SupplementalTable_S1_20171025_xena_sp` (OS, PFI and age, stage, grade). Endpoint fixed now: PFI for every cancer (OS reported as a secondary row).
- B5a: tumors in `lgg_samples_with_labels.csv` with IDH_STATUS = Mutant. Exposure = `grp` CIMP-low (the 19 tumors) vs G-CIMP-like. Cox on PFI, covariates age and grade (G2 or G3). Bar HR at least 1.5 and two-sided p below 0.05.
- B5b: one task per cancer, the design set of that cancer (brca_tcga, coadread, hnsc, kipan, lgg, prad, stad, ucec). Calls: mRNA-only LR call and late fusion (`late_equal`) call per tumor (most frequent out-of-fold class over repeats). Power check: a cancer is used only if at least 10 PFI events fall among tumors where the two calls differ, and at least 20 such tumors exist; otherwise it is "power-limited" and does not count. Model 0 = age + stage (grouped I-II / III-IV / missing) + mRNA call dummies; model 1 adds late fusion call dummies. Likelihood ratio test on the dummies for late fusion not already implied. Holm across the cancers that pass the power check. Bar: Holm p below 0.01 in at least 2 cancers. Note: tumors that agree make both calls identical, so the LRT is driven by the disagreement set.

### B6 details
- Tasks: the 40 tasks with both stored late fusion and mRNA-only results (the B3c list), minus `brca` and `rosmap` (feature ids are not probe ids), which leaves the same list without them.
- Gain = macro-F1 of `late_equal` divided by macro-F1 of mRNA-only (a ratio, mean over the stored folds). The mean ratio of all multi-omic simple methods is a secondary row.
- Silencing index of a task: for each class, among promoters with a class-vs-rest beta gap of at least 0.2 on training rows (top 200 by gap if more), the share whose Spearman correlation with their own gene mRNA on training rows is at most -0.3. Class value = that share (classes with no such promoter get 0; classes under 8 samples dropped). Task value = mean over classes. Mean over folds 0 to 9.
- Test: Spearman of the task index vs gain; permutation p from 10,000 shuffles of gain. Circular tasks (label built from the same omic clusters): `m_hnsc_meth`, `m_lihc_meth`, `m_pcpg_meth`, `m_thca_meth`, `m_thca_mrna`, `brca_tcga` (PAM50), `hnsc` (expression subtypes). The non-circular repeat drops these.
- MSigDB files for B2 were fetched from the MSigDB website (two small gmt files).

Addendum A2b (same day, still before any B2 comparison): in the B2 prediction part, a task with two classes contributes only its smaller class (the other class would give the mirror result and count twice). Tasks with more classes contribute every class with at least 8 samples. The gene-level promoter table is built from the cohort's own npz file (`data/raw/bench_v192/sets`); signature classes are named by the class strings of the set.

Addendum A2c (2026-11-10 12:30, gene tables built, before the B2 signature, overlap, Polycomb or prediction step was run): small B2 details fixed from the code in scripts_v216/b2_v216.py, committed now. Bars unchanged.
- BH for a signature runs over every gene with promoter probes in the cohort. Genes that fail the 0.2 gap rule get p = 1. This is the stricter reading of "BH over genes within a signature".
- Missing probe beta is filled with that probe median (all rows of the cohort) before the gene mean. The signature is a description of the class, not a classifier, so all rows are used.
- Null draws: within each (probe-count bin, variance bin) cell, genes are drawn without replacement. Random seed 2026.
- Polycomb sets are matched by gene symbol (symbol from the CpG map).

Addendum A2d (2026-11-10, before any B5 survival model was fit; only column names and group counts were looked at): B5 details. Bars unchanged. Code: scripts_v216/b5_v216.py, committed now.
- B5a group: the rule "IDH_STATUS = Mutant and grp = CIMP-low" gives 20 tumors (the plan text said 19). The rule is used as written. Age = age_at_initial_pathologic_diagnosis; grade = histological_grade (G2 or G3) from TCGA-CDR. Wald p from the Cox model.
- B5b stage: ajcc_pathologic_tumor_stage; where it is missing, clinical_stage (UCEC has only clinical stage in the table). Stage X and Discrepancy count as missing. PRAD has no stage in the table, so its stage term is constant and drops out (age only). LGG has no stage, so grade (G2, G3, missing) takes the place of stage, as in the plan text "grade or stage".
- B5b calls: per tumor, the most frequent class over all stored folds (0 to 24) where both the late fusion and the mRNA-only prediction exist (ties: lowest class index).
- B5b fit: Cox, Breslow ties. A call level with no event is merged into the most common level of that call (an empty level has no finite hazard ratio). Collinear dummies are dropped in column order (model 0 first), and the LRT df is the number of late fusion dummies left.
- Holm runs over the cancers that pass the power check, PFI only for the bar. OS is a secondary row.

Addendum A2e (2026-11-10, before any B4 or B6 comparison was run; only method lists and fold counts were looked at): B4 and B6 details. Bars unchanged. Code: scripts_v216/b4_v216.py and scripts_v216/b6_v216.py, committed now.
- B4 methods found: f_* tasks have 9 (6 simple, mRNA-only LR, CMGL, MMDynamics); m_* and d_* tasks have 7 (no deep run is stored for them). So every panel task has at least 7 and is used. The shared-error rule is the fraction at least 9/11, which means at least 8 of 9 or at least 6 of 7 methods wrong.
- B4 folds: all stored folds of each method (simple and deep: 0 to 9). A tumor needs a prediction from every method of the task.
- B4 Fisher test is two-sided.
- B4 DNA-evidence conflict: not computed in this run. Most panel labels are DNA calls themselves, so a conflict feature would be circular. It is left out and stated in the result.
- B6 tasks: every set with stored late fusion and mRNA-only fold scores, minus brca and rosmap.
- B6 class-specific promoter: training-row gap = class mean minus rest mean of gene promoter beta at least 0.2 (hyper in the class, which is the silencing direction). Only genes that also have an mRNA column (same Entrez id) count. Gene promoter beta comes from the B2 gene tables (A2c), so missing beta is filled with the probe median over all rows; no label is used in that fill.
- B6 gain: per fold ratio of late fusion macro-F1 to mRNA-only macro-F1, then the mean over folds that have both.
- B6 permutation p is two-sided (absolute rho), 10,000 shuffles, seed 2026. "Holds on non-circular tasks" means the same bar (rho at least 0.5 and p below 0.01) on the non-circular subset.

### Crash/bug fix 2026-11-10 (B6, code fix, no setting changed)
The first B6 run matched gene promoters to mRNA columns by Entrez id. The mRNA column names in the stored sets are gene symbols, so only 7 genes per task matched and the silencing index was 0 for 39 of 40 tasks. The match now uses the gene symbol from the same CpG map (A2e: "its own gene"). The index rule, the 0.2 gap, the -0.3 cutoff, the test and the bar are unchanged. The wrong output was kept in `artifacts/bio_v216/b6_bugged_idmatch/` and is not used. Both runs were made before any B6 result was read as a finding.
