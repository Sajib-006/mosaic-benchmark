# RESULT v222 analysis 1: learning curves

Plan: docs/PREREG_v222_standard.md section 2. Freeze: docs/FREEZE_v222_standard.md (commit 5337e36). Scored once on 2026-12-02 with scripts/score_v222_standard.py (--part curves). Raw output: docs/v222_scores/curves.json. Figure: figures/v222/fig_curves (CSV per panel next to it).

## Verdict

**NOT SETTLED.** Gene expression alone (MRNA) and equal-weight late fusion (LE) stayed close at every training size, but the tie could not be shown at 10 and 25 percent of the training fold.

- The ratio of MRNA to LE was 1.031 at 10 percent, 1.026 at 25, 1.024 at 50, 1.009 at 75 and 1.014 at 100 percent (18 tasks, 9 cancers). The ratio never went below 1.
- The tie test (margin 0.95 to 1.053, 90 percent interval, cancer clusters) passed at 50, 75 and 100 percent and failed at 10 and 25 percent. It failed because the upper end of the interval was above 1.053 (1.064 and 1.058), not because MRNA was worse.
- Trend: mean slope of the log ratio on log2 of the training size was -0.0060 per doubling (p 0.106). No clear trend.
- Sentence for the paper: "Gene expression alone and late fusion stayed close at all sizes (ratio 1.01 to 1.03), but the test could not show a tie at the smallest sizes."

## C1 tie at each size (MRNA / LE)

| Training size | Ratio | 90% interval | Tie p | Mean F1 MRNA | Mean F1 LE | Tie shown |
|---|---|---|---|---|---|---|
| 10% | 1.031 | 1.000 to 1.064 | 0.129 | 0.684 | 0.666 | no |
| 25% | 1.026 | 0.995 to 1.058 | 0.079 | 0.747 | 0.729 | no |
| 50% | 1.024 | 1.000 to 1.049 | 0.034 | 0.787 | 0.768 | yes |
| 75% | 1.009 | 0.983 to 1.035 | 0.008 | 0.801 | 0.792 | yes |
| 100% | 1.014 | 0.991 to 1.037 | 0.007 | 0.811 | 0.800 | yes |

Test: TOST on the mean log ratio over 18 tasks, margin log(1/0.95), CR2 standard error with cancer as cluster (9 clusters, 8 degrees of freedom), alpha 0.05 for each side. Every size was scored (K2 did not trigger: no 10 percent cell was dropped). Power was about 0.4 to 0.8 (plan section 2.4), so the misses at 10 and 25 percent are weak evidence.

## C3 against the inner-CV pick (INT, no hindsight)

MRNA / INT was 0.956 (10%), 0.960 (25%), 0.971 (50%), 0.976 (75%) and 0.982 (100%). The tie test passed at 50 percent (p 0.047), 75 percent (p 0.002) and 100 percent (p 0.0005), and failed at 10 and 25 percent (lower side, p 0.41 and 0.24). The slope was 0.0083 per doubling (p 0.32).

## C4 deep rows (descriptive, 4 tasks: kipan, lgg, ucec, f_blca_tp53)

Ratio of the deep row F1 to the best tuned simple row (inner-CV pick), mean over the 4 tasks:

| Row | 10% | 25% | 50% | 75% | 100% |
|---|---|---|---|---|---|
| MMDynamics | 0.936 | 0.949 | 0.975 | 0.974 | 0.979 |
| TabPFN-Wide | 0.932 | 0.951 | 0.935 | 0.944 | 0.961 |
| CMGL | 0.874 | 0.917 | 0.919 | 0.942 | 0.953 |

Sentence for the paper: "At 10 percent of the training data the deep models kept 0.87 to 0.94 of the best tuned simple model's score, against 0.95 to 0.98 at full size." No pass bar. All deep cells ran on one card type (falcon A30).

## C5 by mechanism class (ratio MRNA / LE, descriptive)

| Class (tasks) | 10% | 25% | 50% | 75% | 100% |
|---|---|---|---|---|---|
| driver (6) | 1.035 | 1.053 | 1.057 | 1.045 | 1.036 |
| expression (7) | 1.017 | 0.999 | 1.003 | 0.976 | 0.994 |
| epigenetic (2) | 0.977 | 0.980 | 0.978 | 0.972 | 0.982 |
| outside the panel (3) | 1.098 | 1.067 | 1.043 | 1.041 | 1.037 |

The gap above 1 comes from copy-number and mutation (driver and outside) labels. On expression labels the two rows are equal at every size.

## Leak checks and rules

- L1a: kept rows are inside the outer training rows and test rows equal the stored folds (asserted in code for every cell). Passed.
- L1b shuffled-label control (r_hnsc_cdkn2a, 25 percent, folds 0 to 2, training labels shuffled). Reading fixed before any real score and confirmed by the lead: the fold mean of every row is within 0.05 of its chance value. The largest fold-mean gap was 0.049 (best_simple), all rows scored 0.46 to 0.51 against chance 0.46 to 0.53. The largest single-fold gap was 0.145 (test n about 100, standard error near 0.05 per fold). Passed under the fold-mean reading.
- L1c at 100 percent, fold 0, all 18 tasks: LE, L2C, SVM and MRNA equal the stored scores exactly (largest difference 0.0). ENET: 17 of 18 within 0.01; one miss, m_blca_pap, 0.0154 (a recorded warning under the rule change of 2026-11-23, saga has no seed). XGB (cpu here, cuda in the stored runs) differed by 0.020 on average and 0.074 at most (reported only).
- L1d: in every cell the mRNA head of the late-fusion code equals the MRNA row (asserted to 1e-12). No assertion failed.
- K3 not triggered (the longest task took 4 h 23 min against an estimate of 2.3 h, under twice the estimate). K4 not triggered (TabPFN-Wide took at most 220 s per cell and ran on all cells).

## What this cannot show

Two repeats of 5-fold CV, 18 tasks in 9 cancers, and mostly copy-number and grade labels. Small sizes are noisy. The 100 percent cell was recomputed on CPU, so it is not the stored GPU number.
