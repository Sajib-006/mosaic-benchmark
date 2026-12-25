# F result (fresh benchmark, 11 cohorts, scored once on 2026-11-05)

Source: artifacts/bench_v208/F_score.log and F_result.json (server), commits 02c463b (record before scoring) and a2f5bfd (crash fix).
Protocol: docs/FREEZE_v208.md. Folds 0 to 9, bagged test predictions, macro-F1. Gain = method minus tuned late fusion (LE). Regret = best single row (hindsight) minus method.

## Verdict for the frozen ensemble P3-X: fails all three keep rules
- F-K1 safety: fail. Gains per set: -0.036, +0.012, -0.018, +0.003, +0.005, +0.007, -0.019, -0.004, +0.036, -0.004, -0.019. Three sets fall more than 0.015 below LE.
- F-K2 regret: fail. Median regret 0.023 (rule 0.010); worst 0.051.
- F-K3 gain: fail. Mean gain -0.003, Wilcoxon p 0.71 (cancer level p 0.78).
- Per FREEZE_v208: K1 fails, so this is a negative result for the ensemble. F is used up for combiner tuning.

## Per set (LE, best single row and who it is)
| Set | LE | Best single | Best row |
|---|---|---|---|
| f_thca_hist | 0.567 | 0.581 | ridge (concat, bagged) |
| f_thca_cna | 0.695 | 0.729 | ridge (concat) |
| f_lihc_grade | 0.438 | 0.470 | CMGL (bagged) |
| f_lihc_cna | 0.664 | 0.702 | XGBoost |
| f_sarc_hist | 0.711 | 0.731 | XGBoost |
| f_sarc_tp53 | 0.691 | 0.721 | elastic net |
| f_paad_grade | 0.424 | 0.439 | XGBoost (full) |
| f_paad_tp53 | 0.778 | 0.817 | TabPFN (bagged) |
| f_blca_tp53 | 0.825 | 0.866 | elastic net |
| f_cesc_grade | 0.621 | 0.626 | XGBoost |
| f_cesc_pik3ca | 0.678 | 0.678 | LE (bagged) |

## What it shows (the benchmark claim, confirmed on 11 new cohorts)
- No single method wins: 6 different methods are best across 11 sets; LE is best on 1.
- No combiner tested is safe everywhere: every combiner row loses more than 0.015 to LE on at least one set (P1, P2-X, P3-X, P4-X, P6-X, P7-X, P6-6, S1, S3).
- The gap between LE and the hindsight best is small on most sets (0.005 to 0.041), so choosing the right method per cohort matters but no rule found here makes that choice reliably.
- Crash notes (rule of the addendum item 3): MMDynamics probabilities were non-finite for f_paad_grade fold 1 (28 of 138 OOF rows, 35 of 35 test rows) and for f_sarc_hist full-refit test rows in 6 folds; they were set to the training class frequencies.

## mRNA-only reference row (pre-registered; artifacts/bench_v208/F_mrna_only.log)
Tuned mRNA-only logistic regression vs late fusion, as run by the same harness (pilot_harness_v204; its late fusion row is the harness's own run, so it differs slightly from the LE values above):
| Set | mRNA-only | Late fusion | Difference |
|---|---|---|---|
| f_thca_hist | 0.552 | 0.574 | -0.022 |
| f_thca_cna | 0.749 | 0.705 | +0.044 |
| f_lihc_grade | 0.413 | 0.444 | -0.032 |
| f_lihc_cna | 0.701 | 0.672 | +0.029 |
| f_sarc_hist | 0.702 | 0.710 | -0.008 |
| f_sarc_tp53 | 0.686 | 0.707 | -0.021 |
| f_paad_grade | 0.436 | 0.434 | +0.002 |
| f_paad_tp53 | 0.755 | 0.801 | -0.047 |
| f_blca_tp53 | 0.821 | 0.800 | +0.021 |
| f_cesc_grade | 0.629 | 0.597 | +0.032 |
| f_cesc_pik3ca | 0.661 | 0.666 | -0.005 |
mRNA alone is better on 5 of 11 and worse on 6; mean difference about -0.001. This repeats the old-cohort finding (5 better, 5 worse) on 11 new cohorts: adding methylation and miRNA does not help on average.
