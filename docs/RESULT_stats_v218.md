# v218 result: noise test and secondary metrics from stored predictions

Pre-registration: docs/PREREG_stats_v218.md (committed before any number). Script: scripts/stats_v218.py. No model was refit. Tables: artifacts/stats_v218/. Figures: figures/stats_v218/.
Rows per task: 7 to 10 stored rows (29 on f_* tasks with the cached experts). LE is the stored late_equal row. On f_* tasks this LE differs a little from the P0 row of the v208 F result, so f_* gaps here can be smaller than the regret numbers in F_RESULT_v208.md. Gap values are raw macro-F1 differences between the best row and LE (best row is picked in hindsight, so every gap is at least 0).

## A2 (a) and (c): best row against LE, per group
| group | n_tasks | obs_mean_gap | null_mean_gap | null_p95 | obs_over_null_mean | null_p | honest_gain_mean | same_fold_regret_mean | picked_beats_LE | picked_loses_to_LE | sign_p_two_sided | n_task_holm_sig | n_task_real | within_noise |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| design | 16 | 0.047 | 0.019 | 0.026 | 2.530 | 0.000 | 0.043 | 0.005 | 10 | 6 | 0.454 | 1 | 1 | 0 |
| heldout | 11 | 0.025 | 0.036 | 0.048 | 0.680 | 0.960 | 0.006 | 0.025 | 8 | 3 | 0.227 | 1 | 1 | 1 |
| panel | 15 | 0.028 | 0.017 | 0.023 | 1.657 | 0.002 | 0.021 | 0.009 | 11 | 3 | 0.057 | 1 | 1 | 0 |

Reading: "null" means all rows have the same quality as LE (row labels shuffled within each fold, 10,000 shuffles, seed 2026). obs_over_null_mean is observed gap divided by the null mean gap. honest_gain_mean is the cross-repeat score of the row picked on other repeats, minus LE. same_fold_regret_mean is how much the picked row loses to the same-fold oracle. within_noise follows the rule in the pre-registration (1 = within noise).

## A2 per task (corrected resampled t-test, Holm within group, and null test)
| task | group | n_rows | n_folds | best_row | LE | best | gap | ci_lo | ci_hi | p_holm | null_mean | null_p95 | null_p_holm |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| brca | design | 10 | 25 | mmdynamics | 0.7498 | 0.7906 | 0.0408 | 0.0101 | 0.0715 | 0.1483 | 0.0150 | 0.0342 | 0.1500 |
| brca_tcga | design | 8 | 25 | cmgl | 0.8503 | 0.8571 | 0.0068 | -0.0304 | 0.0439 | 1.0000 | 0.0073 | 0.0168 | 1.0000 |
| coadread | design | 9 | 10 | mrna_only_lr | 0.8354 | 0.8373 | 0.0019 | -0.0670 | 0.0708 | 1.0000 | 0.0214 | 0.0502 | 1.0000 |
| d_blca_e2f3 | design | 7 | 10 | xgboost | 0.8293 | 0.8970 | 0.0677 | 0.0148 | 0.1207 | 0.2128 | 0.0176 | 0.0415 | 0.0026 |
| d_hnsc_egfr | design | 7 | 10 | xgboost | 0.7315 | 0.8936 | 0.1621 | 0.0708 | 0.2533 | 0.0485 | 0.0289 | 0.0693 | 0.0016 |
| d_lgg_codel | design | 7 | 10 | enet_concat | 0.9878 | 0.9890 | 0.0012 | -0.0072 | 0.0096 | 1.0000 | 0.0026 | 0.0066 | 1.0000 |
| d_lihc_8p | design | 7 | 10 | xgboost | 0.8847 | 0.9613 | 0.0766 | 0.0147 | 0.1385 | 0.2279 | 0.0127 | 0.0319 | 0.0016 |
| d_paad_cdkn2a | design | 7 | 10 | xgboost | 0.7109 | 0.8432 | 0.1323 | 0.0238 | 0.2408 | 0.2279 | 0.0372 | 0.0873 | 0.0120 |
| d_prad_rb1 | design | 7 | 10 | mrna_only_lr | 0.5713 | 0.6205 | 0.0492 | -0.0377 | 0.1360 | 1.0000 | 0.0271 | 0.0649 | 1.0000 |
| f_blca_tp53 | heldout | 29 | 10 | enet_concat | 0.7995 | 0.8656 | 0.0660 | 0.0396 | 0.0925 | 0.0035 | 0.0232 | 0.0438 | 0.0033 |
| f_cesc_grade | heldout | 29 | 10 | mrna_only_lr | 0.5966 | 0.6286 | 0.0319 | -0.0425 | 0.1064 | 1.0000 | 0.0338 | 0.0684 | 1.0000 |
| f_cesc_pik3ca | heldout | 29 | 10 | LE_bag | 0.6664 | 0.6776 | 0.0112 | -0.0385 | 0.0608 | 1.0000 | 0.0413 | 0.0846 | 1.0000 |
| f_lihc_cna | heldout | 29 | 10 | xgboost | 0.6719 | 0.7015 | 0.0296 | -0.0524 | 0.1117 | 1.0000 | 0.0351 | 0.0698 | 1.0000 |
| f_lihc_grade | heldout | 29 | 10 | CMGL_bag | 0.4444 | 0.4703 | 0.0260 | -0.0655 | 0.1175 | 1.0000 | 0.0303 | 0.0578 | 1.0000 |
| f_paad_grade | heldout | 29 | 10 | XGB_full | 0.4340 | 0.4387 | 0.0046 | -0.0830 | 0.0923 | 1.0000 | 0.0422 | 0.0844 | 1.0000 |
| f_paad_tp53 | heldout | 29 | 10 | TAB_bag | 0.8011 | 0.8174 | 0.0163 | -0.0563 | 0.0889 | 1.0000 | 0.0289 | 0.0547 | 1.0000 |
| f_sarc_hist | heldout | 29 | 10 | xgboost | 0.7098 | 0.7310 | 0.0212 | -0.0534 | 0.0959 | 1.0000 | 0.0551 | 0.1338 | 1.0000 |
| f_sarc_tp53 | heldout | 29 | 10 | enet_concat | 0.7070 | 0.7208 | 0.0138 | -0.0760 | 0.1036 | 1.0000 | 0.0513 | 0.1120 | 1.0000 |
| f_thca_cna | heldout | 29 | 10 | mrna_only_lr | 0.7047 | 0.7489 | 0.0442 | -0.0211 | 0.1095 | 1.0000 | 0.0275 | 0.0524 | 1.0000 |
| f_thca_hist | heldout | 29 | 10 | L2C_bag | 0.5738 | 0.5812 | 0.0074 | -0.0677 | 0.0825 | 1.0000 | 0.0317 | 0.0597 | 1.0000 |
| hnsc | design | 9 | 10 | mrna_only_lr | 0.8457 | 0.9088 | 0.0632 | 0.0218 | 0.1046 | 0.1013 | 0.0206 | 0.0465 | 0.0429 |
| kipan | design | 10 | 25 | svm_rbf | 0.9489 | 0.9753 | 0.0264 | 0.0085 | 0.0444 | 0.0849 | 0.0050 | 0.0113 | 0.0016 |
| lgg | design | 10 | 25 | svm_rbf | 0.6988 | 0.7168 | 0.0181 | -0.0286 | 0.0647 | 1.0000 | 0.0092 | 0.0207 | 0.7583 |
| m_blca_cdkn2a | panel | 7 | 10 | xgboost | 0.8593 | 0.9234 | 0.0641 | 0.0342 | 0.0939 | 0.0135 | 0.0158 | 0.0379 | 0.0042 |
| m_blca_pap | panel | 7 | 10 | svm_rbf | 0.6999 | 0.7155 | 0.0156 | -0.0422 | 0.0733 | 1.0000 | 0.0140 | 0.0334 | 1.0000 |
| m_hnsc_ccnd1 | panel | 7 | 10 | xgboost | 0.8672 | 0.9422 | 0.0750 | 0.0289 | 0.1211 | 0.0712 | 0.0151 | 0.0361 | 0.0015 |
| m_hnsc_grade | panel | 7 | 10 | mrna_only_lr | 0.5137 | 0.5239 | 0.0101 | -0.0492 | 0.0695 | 1.0000 | 0.0188 | 0.0446 | 1.0000 |
| m_hnsc_meth | panel | 7 | 10 | l2_concat | 0.8187 | 0.8956 | 0.0768 | 0.0078 | 0.1459 | 0.4284 | 0.0298 | 0.0734 | 0.5004 |
| m_kirp_type | panel | 7 | 10 | xgboost | 0.7615 | 0.7780 | 0.0165 | -0.0505 | 0.0835 | 1.0000 | 0.0159 | 0.0395 | 1.0000 |
| m_lgg_idh | panel | 7 | 10 | enet_concat | 0.9935 | 0.9968 | 0.0034 | -0.0104 | 0.0172 | 1.0000 | 0.0028 | 0.0065 | 1.0000 |
| m_lgg_tert | panel | 7 | 10 | enet_concat | 0.9424 | 0.9493 | 0.0069 | -0.0180 | 0.0317 | 1.0000 | 0.0065 | 0.0158 | 1.0000 |
| m_lihc_meth | panel | 7 | 10 | late_stack | 0.8110 | 0.8742 | 0.0632 | -0.0192 | 0.1455 | 1.0000 | 0.0290 | 0.0711 | 1.0000 |
| m_lihc_myc | panel | 7 | 10 | l2_concat | 0.6236 | 0.6423 | 0.0187 | -0.0365 | 0.0739 | 1.0000 | 0.0273 | 0.0654 | 1.0000 |
| m_pcpg_meth | panel | 7 | 10 | enet_concat | 0.8789 | 0.8978 | 0.0190 | -0.0430 | 0.0810 | 1.0000 | 0.0159 | 0.0384 | 1.0000 |
| m_prad_gleason | panel | 7 | 10 | LE | 0.5917 | 0.5917 | 0.0000 | 0.0000 | 0.0000 | 1.0000 | 0.0219 | 0.0514 | 1.0000 |
| m_prad_pten | panel | 7 | 10 | xgboost | 0.8384 | 0.8614 | 0.0230 | -0.0272 | 0.0732 | 1.0000 | 0.0170 | 0.0408 | 1.0000 |
| m_thca_meth | panel | 7 | 10 | late_stack | 0.8518 | 0.8816 | 0.0297 | -0.0144 | 0.0739 | 1.0000 | 0.0176 | 0.0427 | 1.0000 |
| m_thca_mrna | panel | 7 | 10 | LE | 0.8927 | 0.8927 | 0.0000 | 0.0000 | 0.0000 | 1.0000 | 0.0073 | 0.0171 | 1.0000 |
| prad | design | 9 | 10 | enet_concat | 0.8294 | 0.9331 | 0.1037 | -0.0031 | 0.2106 | 0.5009 | 0.0473 | 0.1076 | 0.5669 |
| rosmap | design | 10 | 25 | late_stack | 0.8163 | 0.8180 | 0.0017 | -0.0303 | 0.0336 | 1.0000 | 0.0131 | 0.0289 | 1.0000 |
| stad | design | 9 | 10 | LE | 0.8785 | 0.8785 | 0.0000 | 0.0000 | 0.0000 | 1.0000 | 0.0167 | 0.0413 | 1.0000 |
| ucec | design | 9 | 10 | LE | 0.8078 | 0.8078 | 0.0000 | 0.0000 | 0.0000 | 1.0000 | 0.0154 | 0.0360 | 1.0000 |

Tasks with the best row equal to LE: stad, ucec, m_prad_gleason, m_thca_mrna. Tasks that pass both tests (called real in the pre-registration): d_hnsc_egfr (design), f_blca_tp53 (held-out), m_blca_cdkn2a (panel). The null test alone (null_p_holm below 0.05) also flags d_blca_e2f3, d_lihc_8p, d_paad_cdkn2a, hnsc and kipan. For these the rows differ, but the t-test on 10 folds cannot say the single best row is better than LE.

## A2 (b): cross-repeat oracle
Per task values are in artifacts/stats_v218/a2_crossrepeat.csv. Group values are in the group table above (design 10 of 16 picked rows beat LE, held-out 8 of 11, panel 11 of 15; all sign tests above 0.05 except the panel at 0.057). Tasks with 10 folds use pick on repeat 0 and score on repeat 1, then the reverse, so two repeats only. Repeats share patients.

## A3: other metrics (median Kendall tau with the macro-F1 ranking, and share of tasks with the same top row)
| group | metric | n_tasks | median_tau | min_tau | share_same_top |
|---|---|---|---|---|---|
| design | bal_acc | 16 | 0.724 | 0.333 | 0.375 |
| design | auroc | 16 | 0.606 | -0.048 | 0.375 |
| design | auprc | 16 | 0.572 | -0.429 | 0.375 |
| design | logloss | 16 | 0.333 | -0.390 | 0.375 |
| design | ece | 16 | 0.127 | -0.333 | 0.500 |
| heldout | bal_acc | 11 | 0.869 | 0.589 | 0.364 |
| heldout | auroc | 11 | 0.344 | -0.111 | 0.091 |
| heldout | auprc | 11 | 0.412 | -0.176 | 0.273 |
| heldout | logloss | 11 | 0.064 | -0.266 | 0.091 |
| heldout | ece | 11 | -0.161 | -0.337 | 0.000 |
| panel | bal_acc | 15 | 0.810 | 0.429 | 0.467 |
| panel | auroc | 15 | 0.617 | -0.048 | 0.333 |
| panel | auprc | 15 | 0.524 | -0.143 | 0.333 |
| panel | logloss | 15 | 0.238 | -0.238 | 0.333 |
| panel | ece | 15 | 0.048 | -0.429 | 0.200 |
| all | bal_acc | 42 | 0.827 | 0.333 | 0.405 |
| all | auroc | 42 | 0.512 | -0.111 | 0.286 |
| all | auprc | 42 | 0.493 | -0.429 | 0.333 |
| all | logloss | 42 | 0.199 | -0.390 | 0.286 |
| all | ece | 42 | 0.054 | -0.429 | 0.262 |

Non-finite probabilities (reported as is, metric left empty for those rows): | row | task_folds | tasks |
|---|---|---|
| MM_bag | 1 | f_paad_grade |
| MM_full | 6 | f_sarc_hist |
| mmdynamics | 6 | f_sarc_hist |

## What it means for "no classifier wins every cancer"
- On the held-out f_* tasks the winners are within noise: the observed mean gap to LE is about 0.68 times what chance gives with 29 rows (null p 0.96). Only f_blca_tp53 passes both tests.
- On the design sets and the 15 panel tasks the gaps are 2.5 and 1.7 times the chance level (null p 0.0001 and 0.002), so some winners are real: d_hnsc_egfr, m_blca_cdkn2a and f_blca_tp53 pass both tests. Picking a row on other repeats still beat LE on 10 of 16, 8 of 11 and 11 of 15 tasks, with small average gains on held-out tasks.
- Most single winners are not separable from LE on 10 folds (39 of 42 tasks have Holm p above 0.05), but LE is best on only 4 of 42, so no fixed row wins every cancer under any reading.
- Other metrics agree on the macro-F1 order only in part: median tau is 0.83 for balanced accuracy, 0.51 for AUROC, 0.49 for AUPRC, 0.20 for log-loss and 0.05 for ECE. The same top row appears in about 0.26 to 0.41 of tasks, so "best classifier" depends on the metric.
- Limits: 10 folds from 2 repeats for most tasks, repeats share patients, hindsight best row is a biased pick.
