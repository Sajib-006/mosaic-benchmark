# Pre-registration v228: last test of the tie between gene expression and fusion at 4,000 patients

Status: plan, 2026-12-22. Written before any v228 fit exists. Step 0 (planted labels, folds, K6) and the descriptive check of section 2 were run before this text. No real label was scored by any v228 code.
Short name: one-shot tie test. This is the last experiment of this line. There is no second pilot and no v229.

## 0. Short answer

v227 was killed at its pilot (docs/RESULT_v227_pilot.md). Two rules fired. Pair A (MRNA against LE) had no power, and pair B at u = 0 passed the interval rule but failed the share rule by one unit out of 29.
v228 keeps the same data, code, folds and rows and changes the test in four ways:
1. The main test is pair B only (INT_M against INT) at 4,000 pooled patients, with a tie test (TOST) and a 5 percent margin. In the v227 pilot its power was 1.00.
2. The false-detection gate G1 uses the interval rule only (the upper end of the 90 percent interval of the mean gain at u = 0 must be below 5 percent). The share rule is dropped.
3. Planted labels are new (fresh seeds), with six values of u at 4,000 patients, so a frontier u* can be read per layer. Gains are corrected for the gain at u = 0.
4. Pair A, the slope over size and sizes 250 and 1,000 are descriptive only. They never change a verdict.
One scoring run. A failed gate gives no claim. Nothing is added after scoring.

## 1. What v227 found (background, from docs/RESULT_v227_pilot.md)

- Pair A, shuffled layers: MRNA / LE was 1.083, 1.221, 1.393 at 250, 1,000 and 4,000 patients. Cell SD of the log ratio at 4,000 was 0.226. Power of the tie test 0.004.
- Pair B, shuffled layers: INT_M / INT was 1.034, 1.033, 1.019. Cell SD 0.050, cancer SD 0. Power of the tie test 1.00. Power of the flat test 0.43.
- Planted labels, pooled, 4,000 patients, u = 1: model gain (log scale) 0.19 (methylation), 0.30 (miRNA), 0.43 (RPPA). Oracle gain 0.63 to 0.71. At u = 0.5 the model gain was 0.13 to 0.14. G2 passed everywhere. K3 and K4 did not fire.
- G1 for pair B at 4,000 pooled: mean gain 0.015, upper end of the interval 0.029 (below 0.0513), but 6 of 29 units (0.21) were above 5 percent, bar 0.20.

## 2. Descriptive check of the v227 loss of LE (no fit, no rule)

Why does LE lose more as the data grow when its three layer heads see shuffled layers? Possible cause: each noise head sees only the cancer-type block, so its probability follows the label rate of each cancer. LE then calls too many positives.
Script: scripts/le_centre_v228.py. It reads the stored v227 P1 head probabilities (8 labels, 64 cells in 18 cancer types, real mRNA head and three heads on shuffled layers) and recomputes both rows from the head logits. Output: docs/v228/le_centre_v228.json and le_centre_v228_cells.csv.
Variants: V0 stored rows. V1 each head logit minus its mean inside the cancer, mean over heads, positive call above 0. V3 same score, but the call threshold gives the true positive share of the cancer (descriptive, it reads the test base rate). MRNA is the single mRNA head in V1 and V3.

| Training patients | V0 MRNA / LE | V1 centred | V3 centred, true share called | Share of positive calls, LE (MRNA) |
|---|---|---|---|---|
| 250 | 1.083 | 0.978 | 1.073 | 0.31 (0.37) |
| 1,000 | 1.221 | 1.023 | 1.096 | 0.41 (0.35) |
| 4,000 | 1.393 | 1.035 | 1.073 | 0.52 (0.37) |

The true positive share is 0.28. The growth of the ratio from 250 to 4,000 patients is 1.29 in V0, 1.06 in V1 and 1.00 in V3.
Reading: the v227 loss of LE with size is a call-rate artifact. LE calls more and more patients positive (0.31 to 0.52 against a true share of 0.28), while its ranking inside each cancer stays about 7 to 10 percent behind the single mRNA head at every size. Pair A in v227 measured the call rate, not the readability of the layers. This is why pair A is descriptive in v228. It changes no rule. Pair B picks its row by inner macro-F1, which sets the call rate by inner validation, and its pilot SD was small.

## 3. Hypotheses and claims

- H1 (primary, real labels). At 4,000 pooled patients, with real layers, INT_M and INT tie within 5 percent: the mean log ratio y_B = log(s_INT_M / s_INT) lies inside plus or minus delta, delta = log(1 / 0.95) = 0.0513. Test: TOST (scripts/v227_lib.tost) with the CR2 standard error by cancer type, t with clusters minus 1 degrees of freedom, alpha 0.05 for each side.
- H2 (frontier, planted labels). For each layer, u* is the smallest planted layer-only share where the baseline-corrected pair B gain reaches 5 percent at 4,000 patients. It says how much layer-only signal the models need before fusion can show it.
- Joint reading: a tie in H1 means little if the models could not read planted layer-only signal. The claim "expression ties fusion, and layer-only signal above u* would have shown" needs the gates of section 7 to pass.

## 4. Data and design

Same data, patients (5,576 in 29 cancer types), blocks, caches, prefilter, rows, learner settings, folds and subsample orders as v227 (docs/PREREG_v227.md sections 4 and 5, with amendment A1). No file is rebuilt. K0 (17 labels, 114 cells in 21 cancer types) was settled in v227 step 0.
Rows, as v227: MRNA, ENET_M, L2C_M, XGB_M (group M) and LE, late_stack, ENET, L2C, XGB (group F). INT_M and INT are picked inside each fold by the best inner score. Oracle rows (group O) on planted labels only. A cell is a cancer type where each class has at least 20 scored patients. Score: macro-F1 of the out-of-fold calls of the cell, pooled over the folds, a zero becomes 0.01.
Gain = log(INT / INT_M) for pair B, log(LE / MRNA) for pair A, log(ORACLE_F / ORACLE_M) for the oracle.

Fits (scripts/fit_v228.py, built on scripts/fit_v227.py, same code for the rows):
- real: the 17 real labels of the v227 task list, sizes 250, 1,000, 4,000 (draw 0), 5 folds, groups M and F. The M rows of the 8 pilot labels at these sizes (draw 0) are the v227 P1 fits (real layers, same orders, same code). They are read, never refit.
- planted: 42 new labels (section 5), size 4,000, 5 folds, groups M, F, O.
- k4: shuffled labels (section 7), sizes 1,000 and 4,000, 3 permutations, folds 0 and 1.
Units: real 255, planted 210, k4 12.

## 5. Planted labels

Recipe of docs/PREREG_v227.md section 6.2, pooled arm, unchanged. The stored scaled mRNA matrix and the stored layer-only matrices R of v227 are reused (the ridge is not refit). Fresh seeds: 2027 + 8000 + running index (the v227 labels used 2027 + index below 8000, so no label repeats). Script: scripts/planted_v228.py.
- u in 0.125, 0.25, 0.375, 0.5, 1, three layers (methylation, miRNA, RPPA), two kinds (dense, sparse), draw 0: 30 labels.
- u = 0, three layers, two kinds, draws 0 and 1: 12 labels. At u = 0 the oracle's extra column is that label's stored z_R.
Only labels are planted. No feature value changes. K6 (XGB predicts z_R from the 5,000 genes, 5 folds, fires if mean R2 above 0.10 or any above 0.20) was run before the freeze on the 30 labels with u above 0: mean R2 -0.033, largest 0.163. K6 does not fire.
Folds: the v227 outer folds, one order per fold, label index 3000 + running index (scripts/folds_v228.py). Smallest class count in any 4,000 subsample: 1,168.

## 6. Statistics

H1. Per size (250, 1,000, 4,000), the cells of the 17 labels. y_B per cell. Primary: size 4,000, TOST. Words: TIE if the TOST p is below 0.05. FUSION AHEAD if the upper end of the 90 percent interval of the ratio INT_M / INT is below 0.95. MRNA AHEAD if the lower end is above 1.0526. Else NOT SETTLED. Sizes 250 and 1,000, pair A, and the slope of y on log2(size) per cell (mean slope with its CR2 standard error) are descriptive.
H2. For each planted unit (a cell of a label) the gain g is corrected: g_c = g minus the mean gain of the u = 0 units of the same cell (all layers, kinds and draws). The curve m(u) for one layer is the mean g_c over its units at each u, with m(0) = 0. u* is where the straight lines between the six u values first reach delta (scripts/scorelib_v227.crossing). u* is given only if the layer passes G2 and G1 passes. A 90 percent interval of u* comes from 2,000 resamples of cancer types (same resample for every u). Pair A, the oracle, and dense and sparse alone are reported as descriptive curves.

## 7. Gates and kill rules (applied once)

- G1, false detection at u = 0 (12 labels, 4,000 patients). The upper end of the 90 percent interval of the mean gain is below delta, for the oracle and for pair B. The share rule of v227 is dropped. Pair A is shown but not gated.
- G2, oracle gate at u = 0.5, unchanged from v227. Per layer, the lower end of the 90 percent interval of the mean oracle gain is above delta, and over the three layers at least 0.80 of the units are above delta. A failing layer gets no u*. Two or more failing layers: no claim.
- K3, empty frontier. At u = 1, if no layer has the lower end of the 90 percent interval of the mean corrected pair B gain above delta, K3 fires: the models cannot read even a fully layer-only label, so a tie in H1 is called unread.
- K4, shuffled labels, unchanged from v227 section 8.3 for the pooled arm: 3 permutations of the first pilot label, sizes 1,000 and 4,000, folds 0 and 1, all eleven rows, |D| at most 0.03. Any row outside: no claim.
- K5, compute. Fit seconds passing 100 CPU node-hours or 110 GPU-hours (sum of fit seconds, every worker counted as one card, reused v227 fits included): stop and report.
- K6, unchanged, settled before the freeze (section 5).
- Missing fits are run again with the same settings and never removed. If more than 2 percent of the units have no score after that, the H1 verdict word is NOT SETTLED.
- No rule, label, size, row, seed, margin or bar changes after the freeze. No second look.

## 8. Verdict words and paper sentences

| Outcome | Verdict | Sentence the paper may use |
|---|---|---|
| K4, K5 or K6 fires, or G1 fails, or G2 fails for two or more layers | NO CLAIM | None. v228 adds nothing. The v227 kill stands. |
| K3 fires | EMPTY FRONTIER | At 4,000 patients the models do not read a fully layer-only label, so the tie is not evidence about the layers. |
| Gates pass and H1 is TIE | READABLE, TIE | At 4,000 patients INT_M and INT tie within 5 percent. The same models read a planted layer-only share of u* (per layer) over the expression signal. So a layer-only share above u* is absent from these real labels. |
| Gates pass and H1 is FUSION AHEAD | READABLE, FUSION AHEAD | Fusion beats expression by more than 5 percent at 4,000 patients on real labels. |
| Gates pass and H1 is MRNA AHEAD | READABLE, MRNA AHEAD | Expression beats fusion by more than 5 percent at 4,000 patients. |
| Gates pass and H1 is NOT SETTLED | READABLE, NOT SETTLED | No claim on the tie. u* is reported. |

## 9. Compute

Measured v227 fit times (one fold, seconds): at 4,000 patients M 176 and F 395 on CPU, XGB_M 138 and XGB 252 on an A30. Expected: CPU about 51 node-hours (real about 16, planted about 34, k4 about 1). GPU about 40 hours. Caps: 100 CPU node-hours and 110 GPU-hours (K5). GPU queue check before submit: logs/gpu_queue_checks.md.

## 10. Leak and honesty checks

- Fit scripts never import the scorer and print no metric. The scorer refuses without Freeze 1, its hash in the ledger and every prediction file.
- Reused v227 fits (M rows of 8 labels) were made under the v227 pilot freeze with the same code (scripts/v227_lib.py and fit_v227.py hashes are in Freeze 1).
- Section 2 reads head probabilities of the v227 pilot only and it was run before this plan. It changes no rule.
- If any scoring crash occurs, the fix may not change a number or a rule. The new code hash goes in the result file.

## 11. Limits

One data set (TCGA, four layers). Planted labels cover only the way z_R is built. TOST at 5 percent cannot show a tie smaller than that margin. A tie here says nothing about layers in other tasks or very small cohorts. The result adds no new biology.
