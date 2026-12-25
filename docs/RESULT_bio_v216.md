# Result bio v216: biology analyses B1 to B6

Pass bars are frozen in `PREREG_bio_v216.md` (commits 50cfe00, b4b5121, ca963a9). No bar was changed. Raw files: `artifacts/bio_v216/` on Deepmed2 (copy in `artifacts_v216/`). Figures: `figures/bio_v216/`. Code: `scripts_v216/`.

## Final summary, all tests B1 to B6 (round 2 complete)

15 scored tests: 7 PASS, 8 FAIL. B3c is descriptive and not counted.

| Block | PASS | FAIL |
|---|---|---|
| B1 (6 tests) | B1a, B1b, B1c, B1d | B1e, B1f |
| B2 (3 tests) | Polycomb | overlap, prediction |
| B3 (2 scored tests) | B3b | B3a |
| B4 (1 test) | B4 | none |
| B5 (2 tests) | none | B5a, B5b |
| B6 (1 test) | none | B6 |
| Total | 7 | 8 |

## Round 1 summary

| Id | Test | Frozen bar | Observed | Result |
|---|---|---|---|---|
| B1a | MLH1 protein lower in MSI-H, CPTAC-3 UCEC (47 MSI-H, 91 MSS) | p < 0.001 and AUC >= 0.85 | p 4e-14, AUC 0.893 | PASS |
| B1b | MLH1 mRNA lower in dMMR, GSE39582 (75 dMMR, 444 pMMR) | p < 0.001, lower in dMMR | p 9e-22, AUC 0.846, means 6.93 vs 8.19 | PASS |
| B1c | CIMP-plus enriched in dMMR, GSE39582 | p < 0.001 and OR > 1 | OR 12.9, p 2e-18 (42/69 vs 41/380 CIMP-plus) | PASS |
| B1d | CD274 and PDCD1LG2 higher in EBV, ACRG (12 EBV of 191) | both p < 0.01, higher in EBV | CD274 AUC 0.78, p 6e-4 (one-sided); PDCD1LG2 AUC 0.76, p 1e-3 (one-sided) | PASS |
| B1e | Methylation PC1 split matches IDH, GSE36278 (22 MUT, 114 WT) | accuracy >= 0.90 and balanced >= 0.90 | accuracy 0.897, balanced 0.884 | FAIL |
| B1f | ERG expression vs ERG DNA fusion, prad_eururol_2017 | AUC >= 0.95 and >= 8 fusion tumors | 3 fusion tumors | FAIL (NOT TESTABLE) |
| B3a | Error of late fusion rises as purity falls | pooled OR >= 1.3 per 0.2 drop, p < 0.001, OR > 1 in 2/3 of cancers | pooled OR 1.04 (0.99 to 1.10), p 0.098; OR > 1 in 11 of 16 cancers | FAIL |
| B3b | Methylation-alone AUC after purity adjustment | adjusted >= unadjusted minus 0.03, all 3 tasks | UCEC MSI 0.935 vs 0.934; STAD EBV 1.000 vs 1.000; COADREAD MSI 0.985 vs 0.980 | PASS |
| B3c | Immune state by class | none (descriptive) | Spearman 0.20, p 0.23 over 40 tasks | not scored |

Round 1: 5 PASS, 3 FAIL (B1e, B1f, B3a), 1 descriptive.

## Findings

**B1a, MLH1 chain to protein (PASS).** MLH1 protein is low in MSI-H tumors (mean log ratio -1.13 vs 0.06). In the same tumors, promoter methylation vs mRNA has Spearman -0.82, mRNA vs protein 0.76, methylation vs protein -0.72. So the methylation signal reaches the protein. Known biology (sporadic MSI comes from MLH1 silencing). New part: the full three-layer chain in one cohort, used as a positive control for the carrier-omic idea. Figures: `fig_b1_chain.png` (all three links, plus GSE39582 by CIMP) and `fig_b1_replication.png` panels a and b.

**B1b and B1c, colon replication (PASS).** In GSE39582, MLH1 mRNA is low in dMMR tumors and CIMP-plus is 12.9 times more likely in dMMR. This is an outside platform (array) and outside cohort, so the carrier-omic result for MSI holds. Confirmatory, not new.

**B1d, EBV stomach (PASS).** PD-L1 and PD-L2 mRNA are higher in EBV tumors in ACRG, same direction as TCGA. Effects are small (AUC 0.78 and 0.76) and only 12 tumors are EBV, so this is a direction check, not a strong effect size. Known from the TCGA stomach paper. Confirmatory.

**B1e, glioma methylation (FAIL, near miss).** The unlabeled 2-means split on methylation PC1 gets accuracy 0.897 and balanced accuracy 0.884. Both are under 0.90, so it is a FAIL. Descriptive only: PC1 alone has AUC 0.945 for IDH. The 19 IDH-subgroup tumors all fall in the mutant cluster, but so do 9 of 18 G34 tumors and 2 of 18 K27 tumors. So the miss comes from other pediatric subgroups joining the mutant cluster. This cohort is mostly pediatric and young adult GBM, as the prereg said.

**B1f, prostate fusion (FAIL, not testable).** Only 3 tumors have an ERG DNA fusion, under the minimum of 8. The test cannot be run. The earlier MSKCC check (AUC 0.90, bar 0.95 not met) remains the only outside prostate result.

**B3a, purity and error (FAIL).** Late fusion error does not rise with lower purity in a reliable way (pooled OR 1.04, p 0.098). Only PAAD is nominal (OR 1.24, p 0.011). Error rate by purity bin is flat (0.16 to 0.18). New and useful for the paper: the errors are not a purity artifact, though the bar was not met, so this is reported as FAIL. The sign matches in 11 of 16 cancers, which does not rescue the pooled bar.

**B3b, methylation is not a purity signal (PASS).** After removing purity from every methylation feature, the AUC for MSI and EBV is almost unchanged in all three tasks. This protects the main claim that methylation carries these classes. New within this paper as a control. Figure: `fig_b3_purity.png` panel a.

**B3c, immune state (descriptive).** Mean leukocyte fraction: COADREAD MSI 0.28 (CIN 0.16, GS 0.23), STAD EBV 0.30, UCEC MSI 0.17 and POLE 0.20, HNSC mesenchymal 0.36 (classical 0.19). The across-class spread of leukocyte fraction does not track the late fusion vs mRNA-only ratio (Spearman 0.20, p 0.23). No claim is made from this.

## Figures (round 1)
- `figures/bio_v216/fig_b1_replication.{png,pdf}`: a CPTAC protein, b methylation to protein, c GSE39582 mRNA, d CIMP, e ACRG, f glioma. CSV behind each panel: `fig_b1_replication_panel_*.csv`.
- `figures/bio_v216/fig_b1_chain.{png,pdf}`: a methylation to mRNA, b mRNA to protein, c methylation to protein (CPTAC-3), d GSE39582 MLH1 mRNA by CIMP and MMR status. CSVs: `fig_b1_chain_panel_*.csv`.
- `figures/bio_v216/fig_b3_purity.{png,pdf}`: a purity-adjusted vs unadjusted AUC, b error odds per cancer, c error by purity. CSVs: `fig_b3_panel_*.csv`.

## Round 2 (B4, B5)

Bars are the frozen ones in `PREREG_bio_v216.md` (details in addenda A2, A2d, A2e). Raw files: `artifacts/bio_v216/b4`, `b5`. 

| Id | Test | Frozen bar | Observed | Result |
|---|---|---|---|---|
| B4 | Tumors that at least 9 of 11 (8 of 9 or 6 of 7) methods get wrong are boundary tumors (Fisher, shared errors vs other tumors), held-out and panel tasks | OR >= 2 and p < 0.01 in at least 3 tasks | 25 of 29 testable tasks pass (3 more tasks have under 8 shared errors and are not testable). Odds ratio from 2.0 to 112 (one task infinite), median about 8.5 | PASS |
| B5a | CIMP-low vs G-CIMP-like inside IDH-mutant glioma, Cox on PFI, adjusted for age and grade | HR >= 1.5 and p < 0.05 | HR 1.51 (0.70 to 3.24), p 0.30, 20 CIMP-low tumors, 7 events | FAIL |
| B5b | Late fusion call adds to the mRNA call for PFI, likelihood ratio test, Holm over cancers with enough power | Holm p < 0.01 in at least 2 cancers | 2 of 8 cancers have enough power (LGG, HNSC). LGG Holm p 9e-6, HNSC Holm p 0.76 | FAIL |

Round 2 with B2 and B6 (next section): 2 PASS (B2 Polycomb, B4), 6 FAIL.

## Findings (round 2)

**B4, shared errors sit at class boundaries (PASS, partly by construction).** Tumors that almost every method misclassifies are far more often flagged as boundary tumors. In 25 of 29 testable tasks the odds ratio is at least 2 with p below 0.01. The flagged share is 0.40 to 1.00 among shared errors and 0.21 to 0.62 among other tumors. The four tasks below the bar are d_blca_e2f3, d_hnsc_egfr, m_hnsc_ccnd1 and m_hnsc_meth (all four are HNSC or BLCA); d_hnsc_egfr goes the other way (OR 0.43, only 10 shared errors). Important limit: the boundary flag is built from mRNA centroids (nearest centroid is not the label, or a small gap to the second centroid), and mRNA-only is one of the methods that vote. So part of the link is expected by construction: a tumor that sits between two mRNA classes is hard for an mRNA-based model. The DNA-evidence conflict test was not run, because most panel labels are DNA calls themselves, so that feature would be circular. Biology reading: the errors that all methods share are not random noise. They come from tumors that are mixed or lie between classes. This fits the idea that the labels are hard cuts on a continuum. Figure: `fig_b4_shared_errors.png` (a odds ratio per task with the number of shared errors in brackets, b flag share).

**B5a, CIMP-low IDH-mutant glioma (FAIL).** The CIMP-low tumors have a hazard ratio of 1.51 for progression, which is at the bar, but the interval is wide (0.70 to 3.24) and p is 0.30. With only 7 events in 20 tumors the test cannot tell. OS gives the same size (HR 1.50, p 0.38). The curve in panel a shows early events in the CIMP-low group, but this is a hint only. The prereg said 19 tumors; the table has 20 with outcome data. No survival claim for this group is made.

**B5b, late fusion call and outcome (FAIL).** Only LGG and HNSC have enough tumors where the two calls differ. In LGG the late fusion grade call adds to the mRNA call (Holm p 9e-6 for PFI, 0.0045 for OS), so where the two models disagree the multi-omic call follows outcome better. In HNSC it does not (PFI Holm p 0.76; OS Holm p 0.028). The other six cancers are power-limited because the two models disagree on very few tumors (7 to 63) with few events (0 to 7). One cancer is under the bar of 2, so the claim is not made beyond LGG. Figure: `fig_b5_survival.png` (a Kaplan-Meier, b Holm p per cancer).

## Figures (round 2)
- `figures/bio_v216/fig_b4_shared_errors.{png,pdf}`: CSV `fig_b4_panel_ab.csv`.
- `figures/bio_v216/fig_b5_survival.{png,pdf}`: CSVs `fig_b5_panel_a.csv`, `fig_b5_panel_b.csv`.

## Round 2 (B2, B6)

| Id | Test | Frozen bar | Observed | Result |
|---|---|---|---|---|
| B2 overlap | Hypermethylated promoter genes shared between class signatures, 35 pairs, against a random null | At least 24 of 35 pairs above the null 95th percentile | 15 of 35 pairs | FAIL |
| B2 Polycomb | Named signatures enriched for Polycomb target gene sets | At least 4 of 5 named signatures enriched | 4 of 5 (odds ratio 4.4 to 6.2 for MSI and EBV signatures; IDH glioma is weak, PRC2 q 0.10) | PASS |
| B2 prediction | The core score of a class flags the classes where methylation is as good as mRNA | AUC at least 0.75 | AUC 0.499 over 63 classes (21 flagged) | FAIL |
| B6 | Silencing index predicts the gain of late fusion over mRNA-only, Spearman across tasks | rho at least 0.5 and permutation p < 0.01, also on non-circular tasks | all 40 tasks rho 0.32, p 0.042; 33 non-circular tasks rho 0.36, p 0.040 | FAIL |

**B2, shared hypermethylation and Polycomb (overlap FAIL, Polycomb PASS, prediction FAIL).** Only 15 of 35 signature pairs share more genes than chance, so there is no broad core that all cancers hypermethylate. The signatures that do share genes are the colon and stomach MSI sets (59 genes, p above null) and several with CIMP tumors. The Polycomb link is clear: MSI and EBV signatures are 4.4 to 6.2 times enriched for PRC2 targets and genes marked H3K27me3 in embryonic cells. The three CIMP signatures built from the same clusters as the label (open symbols) show the same pattern in two of three. This is known biology and replicates here in new cohorts. The 538 core genes do not help predict where methylation will work: AUC 0.499, which is chance. We make no claim that the core score tells when methylation adds value. Figure: `fig_b2_core.png` (a overlap against null, b Polycomb enrichment per signature, c core score by class).

**B6, silencing index (FAIL).** Classes with more methylation-silenced genes tend to gain more from late fusion, but weakly (rho 0.32 to 0.36, p about 0.04), and the gain is close to 1 for most tasks (median 1.005, range 0.86 to 1.17). The bar (rho 0.5 and p below 0.01) is not met, even on non-circular tasks. The index is 0 in 19 of the 40 tasks, which means no class-specific promoter there has a methylation signal that is also anti-correlated with its own gene. So the idea that silencing predicts fusion gain has a weak trend only. Figure: `fig_b6_silencing.png`. Note: the first B6 run had an id matching bug (genes matched by Entrez id but the mRNA columns are symbols). It is fixed and logged in the prereg file; the table above is from the fixed run.

- `figures/bio_v216/fig_b2_core.{png,pdf}`: CSVs `fig_b2_panel_a.csv`, `fig_b2_panel_b.csv`, `fig_b2_panel_c.csv`.
- `figures/bio_v216/fig_b6_silencing.{png,pdf}`: CSV `fig_b6_panel_a.csv`.
