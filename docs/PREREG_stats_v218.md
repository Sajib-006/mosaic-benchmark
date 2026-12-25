# Pre-registration v218: noise test and secondary metrics from stored predictions

Written before any v218 number was computed. No model is refit and nothing is tuned. Inputs are stored fold scores and stored predictions only (server artifacts bench_v193, bench_v204, bench_v208). The user approved reading fold-level scores of the held-out f_* tasks for this analysis only.

## Task groups
- Design: complete sets in bench_v193/simple with no noise, lf or truncmeth suffix (old sets such as brca, brca_tcga, coadread, hnsc, kipan, lgg, prad, rosmap, stad, ucec) and the d_* sets.
- Held-out: the 11 f_* tasks.
- Panel: the 15 m_* tasks of v214.

## Rows
Per task, every stored row that has a macro-F1 for all folds of that task: late_equal (LE), late_stack, l2_concat, enet_concat, svm_rbf, xgboost, mrna_only_lr, and mmdynamics, cmgl, tabpfnwide, mogonet where complete. best_simple is left out (it is a picker over rows). For f_* tasks the ten cached experts (bagged and full test predictions, bench_v208/cache) are added, as in the F result. LE is always the stored late_equal row. Folds: 10 per task (repeats 0 and 1 of 5-fold CV) for most tasks, 25 (five repeats) where stored. All numbers are fold macro-F1 on the test fold.

## A2 noise test
(a) Corrected resampled t-test (Nadeau and Bengio, test/train ratio = 1/(k-1) = 0.25 for 5-fold) of the best row against LE, per task. "Best row" is the row with the highest mean macro-F1 over all folds (hindsight). This choice is biased toward a win, so the test is a lower bound on how much the winner is luck. The null for the test is two-sided (gap = 0). Holm correction across tasks within each group, alpha 0.05. Also report the 95 percent corrected interval of the gap. Statistic: t = mean(d) / sqrt((1/n + 0.25) * var(d)), df = n-1, d = per-fold best minus LE. If the best row is LE the task has gap 0 and p = 1.
(b) Cross-repeat oracle. Split folds by repeat (folds 5r to 5r+4). Pick the best row on the pick repeats, score it on the other repeats. For tasks with 25 folds: pick on repeats 0 and 1, score on repeats 2 to 4. For tasks with 10 folds (only two repeats): pick on repeat 0 and score on repeat 1, then the reverse, and average the two. Compare the held-out score of the picked row with LE on the same folds ("honest gain") and with the same-fold oracle ("same-fold regret" = best row on the scoring folds minus picked row). Report mean honest gain over LE per group, the number of tasks where the picked row beats LE, and a sign test. Repeats share patients, so these are not independent. This is stated, not corrected.
(c) Expected regret under the null that all rows equal LE. Per task and fold, permute the row labels of the scores within the fold (10,000 permutations, seed 2026) so every row has the same distribution. Regret of the oracle = mean over folds of the best row mean minus LE mean (the best-vs-LE gap). Report observed gap, null mean and 95th percentile, and the p value (share of null gaps at least as large). Pooled over a group: mean gap over tasks, same permutations. Because the null shuffles labels within a fold, it keeps fold difficulty and removes row quality.

## What counts as "the winners are within noise"
Group level: observed mean gap is at or below the 95th percentile of the null mean gap (p at least 0.05) AND (b) the mean honest gain of the picked row over LE is not above zero by a sign test at 0.05. Task level: a winner is "real" only if the Holm adjusted p of (a) is below 0.05 AND the per-task null p of (c), Holm adjusted, is below 0.05. Any task that passes is listed by name. If some tasks pass, we say so and do not claim the winners are all noise.

## A3 secondary metrics
From stored probabilities, per task, per row, over all test folds (pooled per fold, then averaged over folds): balanced accuracy, macro one-vs-rest AUROC, macro one-vs-rest AUPRC, log-loss, expected calibration error (15 equal-width bins on the top-class probability). Probabilities are the stored pred_fold csv probabilities (simple, deep), prob_fold npy (mrna_only_lr; truth taken from the simple row of the same fold and index), and cache npz te_bag and te_full (f_* experts). Probabilities are clipped at 1e-15 for log-loss only. Rows with non-finite probabilities are reported as is (metric NaN, count of non-finite rows kept in the table), not repaired. Classes absent from a test fold are skipped in the macro average. Macro-F1 comes from the stored folds.csv.
Rank agreement: per task, Kendall tau-b between the row ranking by mean macro-F1 and the ranking by each other metric (log-loss and ECE with sign flipped so higher is better). Rows with NaN in a metric are dropped for that task and metric. Also report whether the top row by macro-F1 is also top by each metric, and the share of tasks where the top rows agree. Summary: median tau per metric and group.

## Outputs
artifacts/stats_v218/*.csv (server and Mac), figures/stats_v218/ (one noise figure, one agreement figure, CSV behind each panel), docs/RESULT_stats_v218.md, one ledger row.
