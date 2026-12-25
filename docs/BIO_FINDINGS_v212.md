# Biology findings (v212, 2026-11-04). Old cohorts only. Descriptive, no causal claims.

Data: prad, hnsc, ucec, stad, coadread, kipan, lgg, brca_tcga (rosmap skipped, no f_* set opened). Scripts: scripts/bio_prep_v212.py, bio_l1_v212.py, bio_analysis_v212.py, bio_lgg_cpg_v212.py, bio_figs_v212.py. Tables: artifacts/bench_v212/biomarkers/. Figures: poster/.

## Method in short
- Features per fold: top-variance mRNA (2000), promoter methylation per gene (mean beta of TSS1500, TSS200, 5'UTR, 1stExon probes; top 2000), miRNA (top 300). Z-scored on training rows.
- One-vs-rest L1 logistic model, folds 0 to 9 of the shared 5 x 5 scheme. C chosen once per cohort by inner 3-fold CV on fold 0 training rows (grid 0.01 to 1).
- "Stable" = selected in at least 8 of 10 folds. Files: <set>.csv (class, feature, omic, folds_selected, sign, mean_coef).
- Median fill of missing values and the gene-level methylation average use no labels but use all rows of the cohort. Programs and tests use all rows (descriptive).

## Findings

### Confirms known
1. Prostate: ERG, ETV1 and ETV4 are the top stable feature (selected in 10 of 10 folds, positive sign, mRNA) for the ERG, ETV1 and ETV4 classes. Single-gene one-vs-rest AUC is 0.997, 0.998 and 0.997. Mean z of the gene in its own class is 0.97, 2.82 and 3.48. Files: prad.csv, known_checks.json.
2. MSI (endometrial, stomach, colorectal): MLH1 promoter methylation is higher and MLH1 expression is lower in MSI than in other classes in all three cohorts. Mean promoter beta MSI vs other: ucec 0.60 vs 0.19, stad 0.48 vs 0.12, coadread 0.46 vs 0.17. Expression z: ucec -1.34 vs 0.40, stad -1.73 vs 0.37, coadread -1.86 vs 0.32. All p below 1e-17. Share of MSI tumors with beta above 0.3: 88%, 85%, 73% (others 13%, 3%, 3%). Methylation of MLH1 and its neighbor EPM2AIP1 (shared promoter) are the top stable features for MSI in ucec and stad (10 of 10 folds). In coadread EPM2AIP1 is first, MLH1 itself is not stable in the sparse model but passes the direct test. Files: ucec.csv, stad.csv, coadread.csv, known_checks.json.
3. Stomach EBV: the global promoter methylation score (mean beta of probes that are mostly unmethylated) is highest in EBV (0.138 vs 0.060 to 0.084), AUC 0.993, p 2e-18. CDKN2A promoter beta 0.46 vs 0.13 with lower expression (z -0.70 vs 0.07). CD274 (PD-L1) and PDCD1LG2 (PD-L2) expression is higher in EBV (z 1.15 and 0.89 vs about -0.1). Methylation carries the EBV class: 83% of selected weight, methylation alone AUC 1.000. Files: stad.csv, omic_table.csv, known_checks.json.
4. Kidney: miRNA carries a large part of the subtype signal (KICH 62%, KIRC 38%, KIRP 28% of selected weight); miRNA alone gives one-vs-rest AUC 0.994 to 1.000. Prior for histology subtypes is known to be strong, so this is a check that the pipeline works. File: omic_table.csv.
5. Head and neck: the Mesenchymal class shows high EMT, IFN-gamma, inflammation and immune score; Classical shows the lowest immune score (all BH q below 0.05). Basal-like and Mesenchymal are expression-defined, so this fits the labels. File: programs_tests.csv, programs_scores.csv.
6. Breast: Basal has the highest E2F and G2M scores, LumA the lowest (q below 0.001). File: programs_scores.csv.
7. Glioma: grade 3 has higher proliferation genes (AURKA, CDCA8, CENPA, t above 11) and higher E2F and G2M scores than grade 2. miR-21 and miR-155 are higher in grade 3, miR-128 and miR-383 lower. Files: lgg_top_mrna.csv, lgg_top_mirna.csv, programs_tests.csv.

### Candidate, needs validation
8. Which omic carries the subtype differs by class (poster figure). Methylation carries MSI in endometrial cancer (68% of weight, mRNA alone AUC 0.90, methylation alone 0.94) and EBV in stomach (83%). In prostate and head and neck, mRNA carries most classes (ETV1 96%, Basal HNSC 98%). Weight shares come from sparse models with correlated features, so they are a guide, not a measure of causes. Single-omic AUC in the same figure is the check. Files: omic_table.csv, poster/bio_omic_share.png.
9. Glioma methylation groups: PC1 of promoter methylation splits LGG into a G-CIMP-like group (n=394) and a CIMP-low group (n=114). The CIMP-low group has 77% grade 3 vs 44% in the other group (Fisher p 4e-10), higher CHI3L1 (z 1.34 vs -0.39, p 3e-45), VEGFA, CD44 and a higher immune score (0.65 vs -0.19), lower OLIG2. These match IDH-wildtype-like biology, but we have no IDH labels, so this is a proxy only. Files: lgg_samples_scores.csv, known_checks.json, poster/bio_lgg.png.
10. Glioma grade programs hold inside both methylation groups: E2F and G2M differences grade 3 minus grade 2 are 0.24 and 0.22 (G-CIMP-like, p below 1e-6) and 1.10 and 1.00 (CIMP-low). Immune and IFN-gamma differences are small in the G-CIMP-like group (p 0.15 and 0.03) and large in CIMP-low (p 1e-4 and 1e-6). Grade labels alone separate poorly (macro-F1 0.69, best single omic mRNA 0.71). File: known_checks.json, perf_lgg.csv.
11. Glioma methylation: 9609 gene promoters are more methylated in grade 2 and 844 in grade 3 (BH q below 0.05, 19890 tested). Grade 3 has higher HOXA11, HOXD and MIR10B promoter methylation; the top CpGs are in HOXD12, HOXA11, OSR2 and HOXA5 (beta 0.31 to 0.60 vs 0.19 to 0.44). Lower grade has broad hypermethylation, in line with G-CIMP, but no label confirms it. Files: lgg_top_meth.csv, lgg_top_cpg.csv.
12. Glioma sparse model is not stable: 38 features (19 per class, mirrored) pass 8 of 10 folds with small weights (C 0.1). Use the univariate tables for the poster, not this list. File: lgg.csv.
13. MSI also has a higher global methylation score than other classes in all three cohorts (p below 1e-11), and colorectal MSI has the highest immune score of its classes (mean z 0.61) with IFN-gamma 0.44 (cohort-level q below 0.001), while endometrial MSI is near zero (immune score 0.11, POLE is the immune-high class there). File: programs_scores.csv.

## Not recovered or weak
- Prostate: immune and growth programs differ little between fusion classes (q above 0.05 for all but E2F and G2M, and these are small).
- Endometrial MSI: the MLH1 signal is strong but not complete (12% of MSI tumors have low MLH1 methylation, expected since MSI also comes from MMR gene mutation; not tested here).
- Colorectal MSI: MLH1 is not a stable sparse feature (its neighbor EPM2AIP1 is).
- LGG IDH status, 1p/19q and TERT: no labels, so not tested directly.
- Stomach EBV: PIK3CA expression is not different (p 0.88), although its promoter is more methylated.

## Numbers for the 8 cohorts (all-omic L1 macro-F1, mean of folds 0 to 9)
prad 0.94, hnsc 0.84, ucec 0.78, stad 0.87, coadread 0.80, kipan 0.96, lgg 0.69, brca_tcga 0.81. File: perf_<set>.csv.

## Programs test
64 tests (8 cohorts x 8 programs), Kruskal-Wallis, BH over all. Files: programs_tests.csv, poster/bio_programs_heatmap.png. Star rule on the figure: q below 0.05 and |mean z| at least 0.15.

## Validation plan (v213, written 2026-11-05 BEFORE any new label was read)
Fixed predictions. Results are added below in the section "Validation results (v213)".

A. LGG IDH and 1p/19q (TCGA PanCanAtlas / Ceccarelli table). Our two groups: G-CIMP-like (n=394) and CIMP-low (n=114).
 - A1: the CIMP-low group is at least 70% IDH wild type. The G-CIMP-like group is at least 90% IDH mutant. Report the 2x2 table, agreement, Fisher p.
 - A2: 1p/19q codeletion sits almost only in the G-CIMP-like group (at least 95% of codeleted tumours).
 - A3: the grade 3 minus grade 2 E2F and G2M differences stay positive (p below 0.05) inside IDH-mutant tumours.
 - Fail rule: A1 fails if either number is below its bar. Then claim 9 stays "proxy only" and we say the group is mixed.
B. MSI and MLH1 outside TCGA (CPTAC-3 UCEC if reachable, else GSE39582 colorectal).
 - B1: MLH1 expression lower in MSI (or dMMR) than others, p below 0.001, same direction as TCGA.
 - B2: MLH1 promoter methylation higher in MSI (UCEC) with a share of beta above 0.3 of at least 70% in MSI and at most 20% in others. In GSE39582, CIMP-high is enriched in dMMR (p below 0.001).
C. Prostate ERG/ETV in an outside cohort, only if quick.
 - C1: ERG mRNA is bimodal and the ERG-high group is 40 to 60% of tumours. A high-ERG call separates the fusion-like group with AUC at least 0.95 against any available ERG/TMPRSS2 label.

## Validation results (v213, 2026-11-05)
Files: artifacts/bench_v213/bioval/ (lgg_idh_check.json, ucec_cptac_msi_check.json, prad_msk_erg_check.json). Scripts: scripts/bioval_{lgg,msi,erg}_v213.py. Downloads: data/raw/bioval_v213/ (cBioPortal datahub, no site was blocked).

A. LGG (TCGA PanCanAtlas SUBTYPE, 501 of 508 patients with a label; the Ceccarelli 2016 table gives the same result).
 - 2x2 (IDH mutant, IDH wild type): G-CIMP-like 390 / 0, CIMP-low 19 / 92. Agreement 96.2%, Fisher p 4e-82.
 - A1 PASS: CIMP-low is 82.9% IDH wild type (bar 70%). G-CIMP-like is 100% IDH mutant (bar 90%). Note that 17% of CIMP-low tumours are IDH mutant (17 non-codel, 2 codel), so CIMP-low is IDH-wild-type-enriched, not a pure proxy. The "IDH-wildtype-like" wording in claim 9 can now be stated with real labels.
 - A2 PASS: 165 of 167 codeleted tumours (98.8%) are in the G-CIMP-like group.
 - A3 PASS: inside IDH mutant (n=409) grade 3 minus grade 2 is E2F +0.29 (p 5e-8) and G2M +0.27 (p 2e-8). Inside non-codel only: +0.32 and +0.30 (p 9e-5, 4e-5). Immune and IFN-gamma differences are small there (immune +0.17 p 0.04, IFN-gamma +0.15 p 0.006) and large in IDH wild type (+0.65, +0.60). This matches claim 10.
B. MSI and MLH1 in CPTAC-3 UCEC confirmatory cohort (138 tumours not in the discovery set, 47 MSI-H and 91 MSS by DNA MSIsensor; gene-level beta from EPIC, not our TCGA probe set; GSE39582 was not needed).
 - B1 PASS: MLH1 expression is lower in MSI (log2 8.08 vs 10.14, p 4e-11).
 - B2 PASS: MLH1 methylation beta 0.54 vs 0.14 (p 2e-12, AUC 0.87). Share with beta above 0.3: 79% of MSI, 15% of MSS (bars 70% and 20%). EPM2AIP1 behaves the same (0.52 vs 0.12). Spearman methylation vs expression -0.82.
C. Prostate, MSKCC Taylor 2010 (150 primary tumours with Agilent expression; DNA label ERG_FUSION_ACGH, 35 positive).
 - C1 FAIL (narrowly on share, clearly on AUC): the ERG-high group is 39.3% of tumours (bar 40 to 60%). ERG expression separates the aCGH-positive tumours with AUC 0.90 (bar 0.95). The aCGH label only sees fusions that leave a deletion, so it misses some true fusions: 22.6% of ERG-high tumours are aCGH-negative. The expression-based label in the same table gives AUC 1.00 but is circular and does not count. Report: ERG-high matches the DNA label well (94% of aCGH-positive tumours are ERG-high), but the written bar was not met.
