# Audit v226: stacking row under shuffled labels, effect on earlier claims, K2 oracle

This audit is for diagnosis only. It changes no frozen v225 rule and no v225 verdict. v225 stays KILL. No real label was scored with any new row. Files: scripts/audit_v226_*.py, tables in docs/v226/, predictions in artifacts/v226_audit/ (on the ARC project folder). Ledger rows E81 to E85.

## 1. Class shares of late_stack in the stored shuffled-label run (task 1)

Source: the 10 stored nc2 predictions (one task per cohort, repeat 0). Table: docs/v226/t1_class_shares.csv.

| Row | Share of positive calls | Mean macro-F1 | Folds (of 50) with one class on 90 percent or more of test patients |
|---|---|---|---|
| late_stack | 0.500 | 0.437 | 0 |
| ENET | 0.500 | 0.504 | 6 |
| L2C | 0.487 | 0.472 | 16 |
| LE3 | 0.482 | 0.465 | 17 |
| MRNA | 0.489 | 0.490 | 11 |
| XGB | 0.476 | 0.472 | 27 |
| XGB_M | 0.471 | 0.452 | 27 |

Always calling the majority class gives macro-F1 0.404 (mean over the 10 cohorts). So the first idea, that late_stack calls one class almost always, is wrong. It never does. It calls both classes about half and half. The mean share of true positives is 0.497, but it ranges from 0.19 to 0.79 across cohorts. A 50/50 caller on a skewed label loses macro-F1. Example: kirc has 79 percent positives and late_stack scored 0.374.

## 2. Spread of the shuffled-label score (task 2)

500 shuffles (50 per cohort, 10 cohorts, same task, same folds, same v225 code paths). Shuffle 0 of every cohort is the exact nc2 permutation and reproduces the stored values (late_stack 0.437, MRNA 0.490, LE3 0.465, L2C 0.472). Table: docs/v226/t2_shuffle_summary.csv and t2_shuffle_units.csv.

Mean macro-F1 over the 10 cohorts, computed for each of the 50 shuffles:

| Row | Mean | SD over shuffles | 2.5 to 97.5 percent | Share of shuffles below 0.45 | Share of folds with one class at 90 percent or more |
|---|---|---|---|---|---|
| late_stack | 0.479 | 0.018 | 0.441 to 0.508 | 0.10 | 0.015 |
| LE3 | 0.490 | 0.019 | 0.462 to 0.521 | 0.00 | 0.285 |
| MRNA | 0.492 | 0.019 | 0.455 to 0.522 | 0.00 | 0.286 |
| L2C | 0.493 | 0.020 | 0.453 to 0.529 | 0.02 | 0.256 |
| majority class | 0.404 | 0 | | | |
| random 50/50 caller (expected) | 0.476 | 0 | | | |

Reading. The mean of late_stack under random labels is 0.479, inside the band 0.45 to 0.55. It matches what a random 50/50 caller is expected to score on these cohorts (0.476). The value 0.437 seen in v225 is 2.3 SD below that mean. It is in the lowest 10 percent of draws, so it is a low draw, not a sign of a leak. In addition late_stack is lower than LE3 by 0.011 on average (SD 0.021 over shuffles, standard error 0.003), so the stacking row costs a little under noise. Other rows sit near 0.49, below 0.5 because the small class gets called too often. No row is above chance by a margin that would suggest a leak (none above 0.55 in any shuffle).

## 3. Does the same behavior sit behind the earlier claims (task 3)

3a. The v193 per_omic_stack code, run as it is (imported), on shuffled labels. Tasks: brca_tcga (5 classes), kipan (3), lgg (2). 5 shuffles x the first 10 folds each, 150 fold runs. Table: docs/v226/t3_v193_shuffled.csv.

| Task | late_stack macro-F1 | late_equal macro-F1 | majority class | Mean largest class share of stack calls | of equal calls | of true labels |
|---|---|---|---|---|---|---|
| brca_tcga | 0.141 | 0.194 | 0.141 | 0.30 | 0.61 | 0.54 |
| kipan | 0.299 | 0.336 | 0.216 | 0.43 | 0.53 | 0.49 |
| lgg | 0.498 | 0.496 | 0.334 | 0.55 | 0.55 | 0.54 |

The stack row is below the equal-average row by 0.029 on average (standard error 0.0045): by 0.053 on brca_tcga, 0.037 on kipan and 0.002 on lgg. It spreads its calls over classes more evenly than the label does, which costs macro-F1 under noise, mostly with several classes. This is the same direction as K4, so the v225 code and the v193 code share the behavior. It is a cost of the stacking meta model under noise, not a leak.

3b. Effect on stored real-label results (no refit, artifacts/stats_v218/a3_row_metrics.csv, 42 tasks; script scripts/audit_v226_claims.py, table docs/v226/t3_claims_effect.csv).

| Check | With late_stack | Without late_stack |
|---|---|---|
| Late fusion (LE) is best, 11 base classifiers | 7 of 42 | 8 of 42 |
| LE is best, all stored rows | 4 of 42 | 5 of 42 |
| Tasks where late_stack is the best row | 3 | not applicable |
| Mean score of the best row | difference 0.0009 (largest 0.029) | |
| Mean best-over-LE gap, design / held-out / panel | 0.0470 / 0.0248 / 0.0281 | 0.0469 / 0.0248 / 0.0257 |
| Best simple row is late_stack | 4 of 42 tasks, mean best simple 0.7948 | 0.7938 |
| late_stack minus LE on real labels, mean | +0.005 (design +0.018, held-out -0.018, panel +0.009) | |

Which claims. The numbers below use the v224 story lock numbering, with the old v222 numbers in brackets.
- C11 (no classifier wins every cancer; late fusion best on 7 of 42): touched a little. Without the stack row the count of 7 becomes 8 and 3 winners change. The claim stands.
- C12 (tuned simple models match deep models): touched very little (best simple row moves by 0.001). Stands.
- C13 (held-out winners within chance): the held-out and design gaps do not move. The panel gap falls from 0.0281 to 0.0257, so its ratio to the null (1.66) would fall a little. The null was not rerun here. Stands in direction, and the exact panel ratio would need a rerun.
- The old v222 C11 to C13 (methylation labels need methylation, late fusion loses to a sparse model on driver labels, MLH1 biology) do not use the stack row at all. Not touched.
Summary: the stack row is one of many rows in these claims, and the shuffled-label cost (about 0.03 in three tasks, 0.01 in the 10-cohort K4 set) is small beside the gaps the claims rest on.

## 4. K2 oracle check (task 4)

For the same 210 planted labels of v225 (same seeds, label hashes checked against the freeze), a plain logistic regression (balanced) was fit on the true planted directions. M oracle uses zM only. F oracle uses zM and zR. Detected means M / F below 0.95 (the v225 rule). Same 5-fold split and pooled macro-F1 as v225 (repeat 0). At u = 0 the extra column is a random protein-residual direction, so u = 0 gives the false alarm rate. Table: docs/v226/t4_oracle.csv.

| u | Dense: share detected | Sparse: share detected | Mean M / F ratio, dense | Mean M / F ratio, sparse | v225 models, pair B, dense / sparse |
|---|---|---|---|---|---|
| 0 | 0.000 | none | 1.002 | none | 0.100 / none |
| 0.25 | 0.467 | 0.367 | 0.952 | 0.962 | 0.233 / 0.167 |
| 0.5 | 0.867 | 0.967 | 0.884 | 0.867 | 0.133 / 0.167 |
| 0.75 | 0.900 | 1.000 | 0.833 | 0.818 | 0.233 / 0.333 |

Per cohort at u = 0.5 and 0.75 (both kinds, 6 labels each): detection share ranges from 0.67 (hnsc at 0.75) to 1.00. Cohorts at 1.00 at both u: gbm, kirc, lusc, ov. Others at 0.83 to 1.00, except hnsc 0.83 and 0.67. At u = 0 the share is 0.00 in every cohort. Averaging over 5 repeats instead of 1 changes the shares by at most 0.07.

## Verdicts

K4 cause. Not a leak, and not the one-class idea. Late_stack calls both classes about 50/50 (0 of 50 folds with one class), which costs macro-F1 on skewed labels. Over 500 shuffles its mean is 0.479 (SD 0.018 over shuffles), inside the band, and equal to the 0.476 that a random 50/50 caller is expected to get. The v225 value of 0.437 is a low draw (2.3 SD below, lowest 10 percent). The stack row also costs about 0.011 against LE3 under noise. The band of 0.45 to 0.55 was a little too tight for a 10-cohort mean with SD 0.018. The test probabilities were not more extreme than the inner out-of-fold ones (SD 0.247 for both). The frozen v225 verdict stays KILL.

Effect on earlier claims. The same cost shows in the v193 code (stack below equal-average by 0.029 on 3 shuffled TCGA tasks, 0.053 on brca_tcga). On stored real-label results the stack row decides 3 of 42 winners, changes the mean best score by 0.0009, and moves late-fusion wins from 7 to 8 of 42 once removed. C11, C12 and C13 stand. Only the panel part of C13 (gap 0.0281 to 0.0257) may shift slightly, and its null ratio was not rerun. Old C11 to C13 do not use the stack row.

K2 oracle. The planting is not too weak. With the true directions a plain logistic regression detects it in 0.87 to 1.00 of labels at u = 0.5 and 0.75 (0.00 at u = 0), against 0.13 to 0.33 for the v225 models. The models cannot read protein-only signal that is clearly present in about 100 patients with 10,000 or more protein features. The v225 reading of K2 stands.

## Task 5 (fix candidate, shuffled labels only)

Candidate: the meta model is still trained on inner out-of-fold head probabilities, but is applied to the mean of the three inner-fold head models' test probabilities (the same kind of probability it was trained on). Run on the same 500 shuffles. The 10-cohort mean: late_stack 0.479, candidate 0.484 (difference 0.005, SD 0.011 over shuffles), LE3 0.490. Calls per fold with one class stay near 0.01. The candidate closes about half of the gap to LE3 and not all of it. It is not worth a code change, and it was not scored on any real label. The two test-probability spreads were equal (0.247 and 0.247 SD), so the mismatch idea explains little.
