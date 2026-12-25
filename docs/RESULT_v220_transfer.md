# v220 result: outside-cohort transfer

Verdict: **NOT SHOWN OUTSIDE TCGA**.

Outside TCGA the class-named row was not better than shuffled classes (p = 0.4403, 10 tasks; power about 0.2 to 0.6).

Mean regret of the named row 0.0351; mean over 3,150 distinct class shuffles 0.0362; one-sided exact p = 0.4403 (bar: p below 0.05). This is a transfer check on 10 tasks in 4 cohorts, never called a confirmation. The TCGA claim (v217, p 0.00036) stands as a TCGA result and the abstract does not say the rule transfers.

Rows were trained on TCGA and scored once on outside patients (macro-F1). Prereg: docs/PREREG_v220_transfer.md; freeze: docs/FREEZE_v220.md.

## 1. Per-task table (T3, outside macro-F1)

| task | class | cohort | n | named row | LE | ENET | XGB | MRNA | L2C | best row | regret of named row | named row in TCGA |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| x_hnsc_ccnd1 | driver | cptac3_hnsc | 107 | ENET | 0.916 | 0.878 | 0.864 | 0.892 | 0.905 | LE | 0.038 | 0.927 |
| x_hnsc_cdkn2a | driver | cptac3_hnsc | 107 | ENET | 0.728 | 0.770 | 0.794 | 0.792 | 0.787 | XGB | 0.024 | 0.887 |
| x_hnsc_sox2 | driver | cptac3_hnsc | 107 | ENET | 0.671 | 0.685 | 0.694 | 0.699 | 0.671 | MRNA | 0.014 | 0.760 |
| x_paad_cdkn2a | driver | cptac3_paad | 140 | ENET | 0.756 | 0.762 | 0.821 | 0.732 | 0.730 | XGB | 0.059 | 0.784 |
| x_stad_msi | epigenetic | cptac3_stad | 149 | L2C | 0.946 | 0.968 | 0.946 | 0.936 | 0.917 | ENET | 0.052 | 0.947 |
| x_ucec_sub | epigenetic | cptac3_ucec | 87 | L2C | 0.826 | 0.819 | 0.860 | 0.790 | 0.813 | XGB | 0.047 | 0.795 |
| x_hnsc_grade | expression | cptac3_hnsc | 109 | MRNA | 0.466 | 0.423 | 0.391 | 0.458 | 0.395 | LE | 0.008 | 0.524 |
| x_paad_grade | expression | cptac3_paad | 131 | MRNA | 0.507 | 0.505 | 0.620 | 0.577 | 0.518 | XGB | 0.043 | 0.436 |
| x_stad_grade | expression | cptac3_stad | 131 | MRNA | 0.638 | 0.665 | 0.586 | 0.599 | 0.651 | ENET | 0.066 | 0.696 |
| x_ucec_grade | expression | cptac3_ucec | 233 | MRNA | 0.434 | 0.533 | 0.316 | 0.541 | 0.510 | MRNA | 0.000 | 0.563 |

Bootstrap 95 percent intervals (10,000 resamples of outside patients, seed 2026) for every row and for the named row against the best other row are in `artifacts/transfer_v220_scored/scored_v220.json` (S10).

## 2. Transfer loss per row (S1)

Mean macro-F1 over the T3 tasks in TCGA (folds 0 to 9) and outside, and the share of the TCGA score that is kept outside.

| row | TCGA | outside | share kept | Wilcoxon p (TCGA vs outside) |
|---|---|---|---|---|
| LE | 0.707 | 0.689 | 0.97 | 0.6250 |
| ENET | 0.725 | 0.701 | 0.97 | 0.1602 |
| XGB | 0.725 | 0.689 | 0.95 | 0.2754 |
| MRNA | 0.722 | 0.702 | 0.97 | 0.1055 |
| L2C | 0.702 | 0.690 | 0.98 | 0.4316 |

Friedman test across the five rows on the loss: p = 0.7505 (does one row lose more than the others).

Feature-intersection cost inside TCGA (fold 0 of 10 T3 sets, full features vs only the features shared with the cohort), mean macro-F1:

| row | full | shared only | share kept |
|---|---|---|---|
| LE | 0.684 | 0.663 | 0.97 |
| ENET | 0.711 | 0.712 | 1.00 |
| XGB | 0.695 | 0.706 | 1.02 |
| MRNA | 0.676 | 0.691 | 1.02 |
| L2C | 0.687 | 0.668 | 0.97 |

## 3. mRNA-only tie (S2)

Gap between MRNA and late fusion (LE) on the T3 tasks: mean absolute gap outside 0.013 (MRNA higher), in TCGA 0.015 (MRNA higher). 95 percent bootstrap interval over tasks for the outside gap: -0.016 to 0.044. Rule: the tie holds if the mean gap is within 0.02 and the interval contains 0. **Tie holds outside TCGA.**

| class | gap MRNA vs LE outside | gap in TCGA |
|---|---|---|
| driver | 0.011 | 0.043 |
| epigenetic | -0.023 | -0.015 |
| expression | 0.032 | 0.003 |

MRNA against the best of the other four rows, outside: mean gap 0.032 (best other row above).

## 4. mRNA-only tier (T1, descriptive)

| task | cohort | platform | TCGA | outside | share kept |
|---|---|---|---|---|---|
| y_coad_cit | gse39582 | array | 0.837 | 0.742 | 0.89 |
| y_coad_cptac2 | cptac2_colon | rnaseq | 0.971 | 1.000 | 1.03 |
| y_stad_acrg | acrg | array | 0.951 | 0.853 | 0.90 |
| y_stad_lauren_acrg | acrg | array | 0.824 | 0.674 | 0.82 |
| y_stad_grade_acrg | acrg | array | 0.696 | 0.702 | 1.01 |
| y_brca_lob_metabric | metabric | array | 0.857 | 0.626 | 0.73 |
| y_lgg_cgga_grade | cgga | rnaseq | 0.693 | 0.646 | 0.93 |
| y_lgg_idh_cgga | cgga | rnaseq | 0.989 | 0.892 | 0.90 |
| y_lgg_codel_cgga | cgga | rnaseq | 0.989 | 0.847 | 0.86 |

Mean share kept: RNA-seq cohorts 0.93 (n = 4), array cohorts 0.87 (n = 5).

## 5. Other secondary checks (never change the verdict)

S4, mean outside regret: mapped 0.0351, best_simple 0.0346, always_LE 0.0463, always_ENET 0.0342, always_XGB 0.0460, always_MRNA 0.0335, always_L2C 0.0455. The inner-CV pick and always using MRNA were as good as the map, so the map is not claimed to beat cross-validation.
S5, UCEC subtype task replaced by MSI vs rest on 238 UCEC cases: mean regret 0.0353, shuffled mean 0.0398, p = 0.3327.
S6, quantile mapping instead of moment matching: mean regret 0.0282, shuffled mean 0.0339, p = 0.2121.
S6, without the two design-set tasks (descriptive): mean regret 0.0316, shuffled mean 0.0334, exact p = 0.4143.
S7, rank agreement of the five rows between TCGA and outside: mean Spearman rho 0.19; 7 tasks positive, 2 negative; sign test p = 0.090.
S8, named row best or within 0.02 of best: outside 0.30, TCGA (same tasks) 0.80, mean under shuffled classes 0.38.
S9, leave-one-cohort-out p: cptac3_hnsc 0.2833, cptac3_paad 0.7857, cptac3_stad 0.0607, cptac3_ucec 0.5857.

Figure: `figures/v220/fig_v220.png` (CSV behind each panel in figures/v220/).

## 6. Limits that apply to every number above

- Only 10 tasks in 4 cohorts can test the claim, and four of them share the same head and neck patients. Power was 0.2 to 0.6.
- Both epigenetic tasks are MSI related and come from design sets that helped build the class map.
- Copy number labels come from a different caller than the TCGA labels. Grade is read by different pathologists.
- In TCGA, 92 of 255 grade 3 UCEC cases are serous, clear cell or mixed; the CPTAC cases are all endometrioid.
- Methylation is 450K legacy beta in TCGA and SeSAMe EPIC beta outside; part of any methylation loss may be processing.
- Run-to-run and device scale: in the reproduction check the ENET row moved by about 0.007 on a 3-class set between devices, and XGB by 0.01 to 0.08 between CPU and cuda (PREREG A8). Small ENET or XGB differences are read with this in mind.
- Several outside cohorts were used in earlier phases with older models (PREREG section 2.5).
