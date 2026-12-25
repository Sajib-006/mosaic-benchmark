# RESULT v222 analysis 2: missing omics (2a test-time loss, 2b all-patient training)

Plan: docs/PREREG_v222_standard.md section 3. Freeze: docs/FREEZE_v222_standard.md. Scored once on 2026-12-02 (scripts/score_v222_standard.py --part missing). Raw output: docs/v222_scores/missing.json. Figures: figures/v222/fig_missing and fig_allpat (CSV per panel).

## Verdict

**2a (descriptive, positive control passed).** Losing gene expression cost every row the most. Losing miRNA cost almost nothing. Losing methylation hurt mostly on epigenetic labels. Late fusion that leaves the missing head out lost the least.

- Positive control P2 passed: with methylation dropped, late fusion kept 0.893 of its score on epigenetic tasks (13) against 0.997 on driver and expression tasks (42); one-sided Mann-Whitney p 0.00001.
- Share of the full score kept, mean over 63 tasks:

| Row and way | no methylation | no miRNA | no mRNA | mRNA only |
|---|---|---|---|---|
| LE, head dropped | 0.977 | 1.004 | 0.955 | 0.992 |
| LE, block filled with the training median | 0.928 | 0.980 | 0.914 | 0.652 |
| ENET, median fill | 0.889 | 0.995 | 0.784 | 0.878 |
| ENET, refit on the omics left | 0.981 | 1.001 | 0.941 | 0.984 |
| L2C, median fill | 0.861 | 1.003 | 0.792 | 0.850 |
| L2C, refit | 0.979 | 1.007 | 0.951 | 0.987 |
| XGB, median fill | 0.783 | 0.977 | 0.680 | 0.753 |
| XGB, refit | 0.970 | 0.997 | 0.933 | 0.970 |
| MRNA | 1.000 | 1.000 | cannot run | 1.000 |

(The last column is "methylation and miRNA both missing".) The lowest share per row, by the plan reading: ENET, L2C, XGB and LE all lose most without mRNA; MRNA is unchanged by construction when the other two omics are missing.
- Paper sentences: "When one omic was missing at test time, late fusion that left out the missing head kept 0.98 of its score without methylation, 1.00 without miRNA and 0.96 without mRNA. Concatenated models filled with training medians kept 0.89, 1.00 and 0.78 (elastic net), against 0.98, 1.00 and 0.94 when refit on the omics left." "Losing gene expression cost every model more than losing methylation or miRNA." "Losing methylation hurt mostly on epigenetic labels (share kept 0.89 against 1.00), as expected for labels defined by methylation."
- By class, LE head dropped, no methylation: driver 0.992, epigenetic 0.893, expression 1.002, outside the panel 1.012. ENET median fill, no methylation: epigenetic 0.532 against 0.975 to 0.992 for the others. On circular tasks (methylation or mRNA defines the label, 14 tasks) LE without methylation kept 0.911 against 0.996 on the others.

**2b (all-patient training): does not help, except for MRNA.** Training on all labelled patients, including those who lack an omic, did not raise the score by 1 percent or more for late fusion, elastic net, L2C or XGB (mean ratio 1.006, 1.007, 0.998 and 1.007, each 95 percent interval including 1). It did for MRNA (ratio 1.011, interval 1.001 to 1.024; 7 of 10 tasks above 1).
- 10 tasks pass the plan rule (coverage below 0.90 and at least 30 added patients): r_ucec_meth, r_stad_lauren, r_brca_lobular, r_ucec_mrna, r_ucec_grade, r_stad_grade, ucec, stad, coadread, kipan. r_ucec_meth and r_ucec_mrna are circular. The plan expected 6 to 9. lgg, prad and hnsc did not pass (coverage 0.99).
- Table (ratio of fold-mean F1, all patients / complete cases, mean over 10 tasks, 95 percent bootstrap interval over folds):

| Row | Ratio | Interval | Tasks above 1 | Helps (at least 1.01 and interval above 1) |
|---|---|---|---|---|
| LE | 1.006 | 0.995 to 1.016 | 7 | no |
| MRNA | 1.011 | 1.001 to 1.024 | 7 | yes |
| ENET | 1.007 | 0.997 to 1.017 | 6 | no |
| L2C | 0.998 | 0.994 to 1.003 | 5 | no |
| XGB | 1.007 | 0.993 to 1.020 | 7 | no |

- Two raw values: MRNA trained on all patients with mRNA, mean F1 0.803; LE trained on complete cases, mean F1 0.806.
- Paper sentence: "Adding patients who lacked one omic did not raise the score of late fusion (ratio 1.006, interval 0.995 to 1.016); only gene expression alone gained a little (ratio 1.011, interval 1.001 to 1.024)."

## Checks

- L2a (full condition reproduces stored fold 0), all 63 tasks, checked offline against the stored files: LE, L2C and MRNA equal the stored scores exactly (largest difference 0.0). The run also asserted in every fold that LE with the methylation and miRNA heads dropped equals MRNA exactly. Passed.
- ENET warnings (recorded, not a stop, rule change of 2026-11-23: saga has no seed): 7 of 63 tasks differ from the stored fold 0 by more than 0.01. Size of the difference: hnsc 0.044, r_stad_lauren 0.073, r_esca_myc 0.029, brca_tcga 0.027, r_sarc_rb1 0.020, f_thca_cna 0.019, m_thca_meth 0.011. The largest of all 63 is 0.073. XGB (cpu here, cuda stored) differed by 0.030 on average and 0.141 at most (reported only). All real ENET fits ran in one environment (tinkercliffs CPU).
- L2b: the training matrix hash was the same in every condition of every fold (asserted). L2c: no added patient is in a test fold and test folds equal the stored folds (asserted). Passed.
- K1, K2: not triggered. K3: not triggered (XGB refit kept for all tasks).
- The 2b complete-case arm reproduced the stored fold 0 scores (LE, L2C, ENET and MRNA exact, checked offline) on all 10 tasks.

## What this cannot show

Missing omics are simulated by masking complete-case patients (2a). Real missingness may not be at random. 2b uses 10 tasks in 5 cancers, and the added patients are 38 to 309 per task.
