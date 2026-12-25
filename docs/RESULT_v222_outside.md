# v222 result: outside-TCGA equivalence test of the mRNA-only tie (analysis 4)

Verdict: **EQUIVALENT**.

On 30 new tasks in 7 cohorts outside TCGA, gene expression alone matched three-omic late fusion within a 5 percent margin (ratio 1.0114, 90 percent interval 1.0003 to 1.0225, equivalence p = 0.0002). The bar was TOST p below 0.05 with margin 0.95 to 1.053, CR2 cluster standard error by cohort, df 6. The interval lies inside the band at both ends.

Rows were trained on TCGA and scored once on outside patients (macro-F1). Plan: docs/PREREG_v222_standard.md (section 5). Freeze: docs/FREEZE_v222_outside.md (commit 9f4e947, task list commit b7400a6). One scoring run, scripts/score_transfer_v222.py, output docs/transfer_v222/scored_v222.json. Ledger rows E56 to E58.

## 1. Primary test

| | value |
|---|---|
| Tasks and cohorts | 30 tasks, 7 cohorts (luad 6, lusc 4, kirc 4, ucec 6, stad 3, hnsc 3, paad 4) |
| Mean log ratio MRNA / LE | 0.0113 (standard error 0.0057) |
| Ratio | 1.0114 |
| 90 percent interval of the ratio | 1.0003 to 1.0225 |
| One-sided p, low side (ratio at or below 0.95) | below 0.0001 |
| One-sided p, high side (ratio at or above 1.053) | 0.0002 |
| TOST p (the larger) | 0.0002 |

The tasks are labels of one kind: 29 mutation or copy-number tasks (driver class) and one grade task (kidney grade). Per-task ratios run from 0.937 to 1.171. Cohort means of the ratio (tasks): hnsc 1.015 (3), kirc 0.994 (4), luad 1.011 (6), lusc 1.033 (4), paad 1.032 (4), stad 0.993 (3), ucec 1.002 (6).

## 2. Per-task table (outside macro-F1)

| task | cohort | n | MRNA | LE | ratio | 95% interval (patient bootstrap) | ratio in TCGA (10-fold) |
|---|---|---|---|---|---|---|---|
| z_hnsc_cdkn2a | hnsc | 105 | 0.601 | 0.580 | 1.036 | 0.962 to 1.150 | 0.999 |
| z_hnsc_fat1 | hnsc | 105 | 0.555 | 0.548 | 1.012 | 0.883 to 1.180 | 0.989 |
| z_hnsc_notch1 | hnsc | 105 | 0.580 | 0.582 | 0.997 | 0.836 to 1.201 | 1.013 |
| z_kirc_bap1 | kirc | 221 | 0.820 | 0.851 | 0.963 | 0.872 to 1.059 | 0.993 |
| z_kirc_grade | kirc | 203 | 0.435 | 0.446 | 0.975 | 0.872 to 1.085 | 0.962 |
| z_kirc_pbrm1 | kirc | 221 | 0.872 | 0.850 | 1.026 | 0.995 to 1.065 | 0.988 |
| z_kirc_setd2 | kirc | 221 | 0.852 | 0.842 | 1.012 | 0.963 to 1.073 | 1.030 |
| z_luad_cdkn2adel | luad | 226 | 0.823 | 0.763 | 1.079 | 0.981 to 1.204 | 1.072 |
| z_luad_egfr | luad | 227 | 0.761 | 0.751 | 1.014 | 0.947 to 1.091 | 1.009 |
| z_luad_keap1 | luad | 227 | 0.874 | 0.853 | 1.025 | 0.976 to 1.084 | 1.010 |
| z_luad_kras | luad | 227 | 0.803 | 0.828 | 0.971 | 0.910 to 1.033 | 1.030 |
| z_luad_stk11 | luad | 227 | 0.889 | 0.916 | 0.971 | 0.932 to 1.000 | 0.993 |
| z_luad_tp53 | luad | 227 | 0.806 | 0.797 | 1.011 | 0.958 to 1.066 | 1.001 |
| z_lusc_cdkn2adel | lusc | 107 | 0.812 | 0.714 | 1.138 | 1.020 to 1.298 | 1.081 |
| z_lusc_kmt2d | lusc | 107 | 0.575 | 0.563 | 1.023 | 0.836 to 1.261 | 1.038 |
| z_lusc_pik3caamp | lusc | 107 | 0.690 | 0.737 | 0.937 | 0.855 to 1.023 | 1.020 |
| z_lusc_sox2amp | lusc | 107 | 0.746 | 0.714 | 1.045 | 0.972 to 1.135 | 1.010 |
| z_paad_cdkn2a | paad | 140 | 0.623 | 0.610 | 1.021 | 0.861 to 1.208 | 1.006 |
| z_paad_kras | paad | 140 | 0.669 | 0.689 | 0.971 | 0.885 to 1.065 | 0.985 |
| z_paad_smad4 | paad | 140 | 0.559 | 0.477 | 1.171 | 0.985 to 1.397 | 0.976 |
| z_paad_tp53 | paad | 140 | 0.666 | 0.681 | 0.978 | 0.901 to 1.060 | 0.942 |
| z_stad_arid1a | stad | 147 | 0.807 | 0.801 | 1.007 | 0.943 to 1.081 | 0.986 |
| z_stad_pik3ca | stad | 147 | 0.763 | 0.735 | 1.038 | 0.942 to 1.161 | 0.977 |
| z_stad_tp53 | stad | 147 | 0.716 | 0.764 | 0.937 | 0.872 to 1.000 | 1.025 |
| z_ucec_arid1a | ucec | 238 | 0.807 | 0.790 | 1.021 | 0.973 to 1.073 | 0.968 |
| z_ucec_ctnnb1 | ucec | 238 | 0.889 | 0.882 | 1.007 | 0.968 to 1.050 | 1.012 |
| z_ucec_kras | ucec | 238 | 0.752 | 0.730 | 1.030 | 0.965 to 1.103 | 1.020 |
| z_ucec_pik3ca | ucec | 238 | 0.571 | 0.571 | 1.000 | 0.905 to 1.103 | 1.022 |
| z_ucec_pten | ucec | 238 | 0.781 | 0.794 | 0.983 | 0.938 to 1.029 | 0.999 |
| z_ucec_tp53 | ucec | 238 | 0.769 | 0.788 | 0.975 | 0.917 to 1.038 | 1.008 |

All rows, 95 percent intervals and TCGA scores for each task are in the json (S10). Figure: figures/v222_outside/fig_v222_outside.png and .pdf, one CSV per panel in the same folder.

## 3. Secondary readings (never change the verdict)

| reading | ratio | 90 percent interval | TOST p |
|---|---|---|---|
| S1 margin 0.93 (band 0.93 to 1.075) | 1.0114 | 1.0003 to 1.0225 | below 0.0001 |
| S3 pooled with the 10 v220 tasks (descriptive, v220 was already seen) | 1.0156 | 1.0022 to 1.0291 | 0.0010 |
| S4 quantile mapping instead of moment matching | 1.0081 | 0.9963 to 1.0201 | 0.0002 |
| S6 precision weights | 1.0028 | 0.9948 to 1.0108 | below 0.0001 |
| S8 same tasks in TCGA (10 folds, cohort clusters) | 1.0050 | 0.9913 to 1.0189 | 0.0003 |
| S9 without the kidney grade task | 1.0126 | 1.0020 to 1.0233 | 0.0002 |
| S7 MRNA against INT (inner-CV pick among LE, ENET, XGB, L2C, chosen on TCGA) | 1.0051 | 0.9795 to 1.0313 | 0.0065 |
| S7 MRNA against the best other row picked after seeing the outside scores (descriptive) | 0.9537 | 0.9406 to 0.9670 | not a test |

S5, leave one cohort out, TOST p: hnsc 0.0007, kirc 0.0007, luad 0.0013, lusc 0.0002, paad 0.0002, stad 0.0007, ucec 0.0012. Every one stays below 0.05.

S8, mean macro-F1 over the 30 tasks, TCGA then outside: LE 0.741 then 0.722, ENET 0.754 then 0.743, XGB 0.728 then 0.704, MRNA 0.745 then 0.729, L2C 0.744 then 0.720. The share of the TCGA score kept outside is 0.97 to 0.99 for the eight rows (MRNA 0.98, LE 0.97).

### Driver claim outside TCGA (S2), with the ENET spread

On the 29 driver tasks, equal-weight late fusion lost more than elastic net: mean regret 0.041 for LE and 0.020 for ENET (regret is the best of the five rows minus the row). One-sided Wilcoxon p = 0.0380, CR2 by cohort p = 0.0128. By the pre-set bar (both p below 0.05) this replicates.

Read it with the ENET spread. ENET uses an unseeded solver, so two runs of the same code give different scores. On the fold-0 reproduction check, the run-to-run difference of ENET had a standard deviation of 0.018 per task, a mean absolute value of 0.0060, and a largest value of 0.077. Only 5 of 30 tasks differed at all. The mean gap between LE and ENET (0.020) is larger than this per-task spread, and about six times the spread expected for a mean over 29 tasks (0.0033). But the Wilcoxon p of 0.038 is close to the bar, so this claim is weaker than the primary test. No ENET difference smaller than the spread above is read as real.

## 4. Checks and what changed

- Reproduction on TCGA fold 0 (two runs on the same card): LE, XGB, MRNA and L2C equal on all 30 tasks. ENET differed on 5 tasks (z_hnsc_notch1 0.077, z_ucec_ctnnb1 0.050, z_kirc_grade 0.022, z_luad_tp53 0.022, z_luad_kras 0.010). Accepted as in v220 (rule A8), no code change. The primary test uses only MRNA and LE.
- The 30 TCGA sets were rebuilt on ARC from the public sources and matched the Deepmed2 sets array by array (30 of 30), because the link between the Mac and Deepmed2 was too slow to copy them. Source md5 sums matched too. Details are in the freeze.
- Harmonisation kept at least 14,951 shared genes and 282,714 shared probes in every pair, and the largest outside-to-TCGA mRNA correlation after per-gene scaling was 0.79, so no patient repeats.
- The class-shuffle test of v220 was not repeated: almost all tasks are driver labels, so it has no power.
- Jobs: fits 943817 to 943819 and 943827, TCGA 10-fold scores 943820 to 943826 and 943828, reproduction 940294 to 940297, all COMPLETED, no resubmission.

## 5. Limits

- The tasks are almost all driver labels (mutation or copy number). This test cannot check the class map outside TCGA again.
- Tasks in one cohort share patients, so they are not independent. The cohort clusters cover this in part. The three head and neck tasks use the same 105 patients.
- Mutation calls come from different pipelines on the two sides, TCGA head and neck includes HPV-positive tumours and CPTAC head and neck does not, and methylation is 450K in TCGA and EPIC outside.
- Kidney outside cases are the GDC diagnosis "Renal cell carcinoma, NOS", which is the CPTAC-3 clear cell cohort. GDC has no clear-cell term.
- Three cohorts planned in the pre-registration (brain, skin, leukaemia) dropped out because TCGA had fewer than 150 patients with all three omics (139, 77 and 0). The test used 7 cohorts, not 10, and was still testable (at least 20 tasks and 6 cohorts).
- Earlier phases looked at CPTAC lung adenocarcinoma, kidney, uterus, stomach and head and neck with older pipelines (disclosed in the plan). None used the five rows in their current form or these label rules.
- Equivalence here means the mean ratio lies within 5 percent of 1. Single tasks vary more (ratios 0.937 to 1.171).

## 6. Sentence for the paper

On 30 new tasks in 7 cohorts outside TCGA, gene expression alone matched three-omic late fusion within a 5 percent margin (ratio 1.011, 90 percent interval 1.0003 to 1.0225, equivalence p = 0.0002).

## Correction 2026-12-25

Section 5 says that brain, skin and leukaemia dropped out with 139, 77 and 0 TCGA patients with all three omics. These counts are wrong. The right counts are 0 (brain, GBM), 71 (skin, SKCM) and 0 (leukaemia, LAML). They come from the frozen count file `docs/transfer_v222/counts_tcga_v222.json` (field `complete_case`, commit b7400a6). All three are still below the limit of 150, so the three cohorts still drop out and no result changes. The line in `docs/FREEZE_v222_outside.md` that says "139 or fewer" is left as written.
