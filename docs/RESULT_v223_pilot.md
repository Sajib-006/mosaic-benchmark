# Result of the v223 pilot

Date: 2026-12-02. Plan: docs/HYPOTHESES_PLAN_v223.md with Amendments A1 and A2. Frozen in docs/FREEZE_v223_pilot.md (Freeze 1 commit 8aa2dad, Freeze 2 commit a532950). The kill rules were applied once, as frozen, after all 78 cells and the boosted-tree check were done.

## Verdict: KILL

K1 and K2 both fire. K3 does not fire. By the order in the plan (K1 first), the action is: **the quantity is noise at this sample size. Stop v223 and keep the v222 paper.** The notes below say how far each number can be trusted.

| Rule | Frozen condition | Number | Result |
|---|---|---|---|
| K1 | split-half Spearman of per-label U below 0.2 in every group | highest group value 0.123 (cell lines, copy number); all 10 groups are between -0.235 and 0.123 | **fires** |
| K2 | pooled mediated share below 0.5 in any methylation, copy number or miRNA group | cell lines RRBS -0.223 (95% interval -0.853 to 0.120); cell lines miRNA -0.116 (-0.988 to 0.258); the other four core groups are 0.617 (cell line copy number), 0.998 (tumor 450K), 1.443 and 1.056 (tumor copy number and miRNA) | **fires** (two groups) |
| K3 | in every group, at most 5 percent of labels have U above the shuffled control | highest group share 0.078 (tumor 450K, 4 of 51 labels); the other nine groups 0.000 to 0.004 | **does not fire** |

Not part of the verdict (descriptive): K4 gives 4 labels in 3 clusters with U above the repeat array and the shuffle (the plan asks for at least 150 labels in 30 clusters, so H5 would be dropped). K5 gives a Spearman of 0.096 (RRBS) and -0.002 (Sanger MS protein) between boosted-tree U and ridge U on 200 CRISPR labels, below the 0.4 bar. The go rule is not reached.

## How to read the numbers

- The mediated share is 1 minus sum(U) / sum(T). In most groups sum(T) is very small, because a single layer next to the lineage explains little. Then the ratio is unstable. Where sum(U) is larger than sum(T), the kept share is above 1 and the mediated share is negative. Nothing is clipped. Counts of such values are in the second table.
- The shuffled layer gives about the same kept share as the real layer in the cell line RRBS, miRNA and Nusinow cells (1.33, 1.43 and 3.27 against 1.22, 1.12 and 3.66). So the K2 numbers there are the size of the estimator noise, not evidence that these layers hold signal beyond mRNA. K3 and K1 agree: no group has labels above the shuffle in more than 8 percent of labels (cell lines at most 0.4 percent), and the halves do not agree on which labels have a unique part.
- Every result is the "linearly readable" share. Ridge was the only learner (Freeze 1, rule 2). The planted checks show ridge is reliable on spread-out signal and unreliable on few-gene signal (next section).
- The sample sizes are small: 308 to 1,103 lines and 123 to 509 tumors per cell. Tumor cells have 1 to 71 labels each. The tumor groups have 32 to 215 labels.

## Groups

| System | Layer | Labels | Kept share (ΣU/ΣT) | 95% interval | Shuffled-layer kept share | Mediated share | Labels above shuffle (FDR 0.05) | Split-half rho |
|---|---|---|---|---|---|---|---|---|
| Cell lines | copy_number | 6682 | 0.383 | 0.333 to 0.441 | 0.321 | 0.617 | 0.000 (0) | 0.123 |
| Cell lines | rrbs | 6682 | 1.223 | 0.880 to 1.853 | 1.334 | -0.223 | 0.000 (0) | 0.070 |
| Cell lines | mirna | 6682 | 1.116 | 0.742 to 1.988 | 1.432 | -0.116 | 0.000 (0) | 0.055 |
| Cell lines | ms_nusinow | 6682 | 3.655 | 1.823 to 45.457 | 3.270 | -2.655 | 0.000 (0) | 0.043 |
| Cell lines | ms_sanger | 6682 | 0.491 | 0.411 to 0.586 | 0.438 | 0.509 | 0.000 (0) | 0.113 |
| Cell lines | rppa | 6682 | 0.376 | 0.322 to 0.442 | 0.295 | 0.624 | 0.004 (26) | 0.113 |
| Tumors | cn | 32 | -0.443 | -2.08e+11 to 0.070 | -1.030 | 1.443 | 0.000 (0) | -0.228 |
| Tumors | meth | 51 | 0.002 | -0.063 to 0.065 | -0.015 | 0.998 | 0.078 (4) | -0.235 |
| Tumors | mirna | 215 | -0.056 | -0.137 to -0.013 | -0.067 | 1.056 | 0.000 (0) | 0.110 |
| Tumors | rppa | 156 | -0.258 | -1.566 to -0.021 | -0.080 | 1.258 | 0.000 (0) | -0.129 |

Counts of labels outside 0 to 1 (T above 0.005 for the first two columns), pooled values reported as they are:

| System | Layer | Labels with share above 1 | Labels with share below 0 | Labels with T at or below 0 | Pooled share above 1 | Pooled share below 0 |
|---|---|---|---|---|---|---|
| Cell lines | copy_number | 118 | 495 | 2262 | False | False |
| Cell lines | rrbs | 98 | 349 | 3047 | True | False |
| Cell lines | mirna | 78 | 338 | 3154 | True | False |
| Cell lines | ms_nusinow | 227 | 310 | 3103 | True | False |
| Cell lines | ms_sanger | 198 | 518 | 2758 | False | False |
| Cell lines | rppa | 170 | 632 | 2327 | False | False |
| Tumors | cn | 0 | 2 | 15 | False | True |
| Tumors | meth | 0 | 15 | 9 | False | False |
| Tumors | mirna | 0 | 23 | 68 | False | True |
| Tumors | rppa | 0 | 18 | 58 | False | True |

## Sparsity tertiles (descriptive only)

The index is the share of squared univariate gene correlations that sits in the top 20 genes, from training rows only. It is low for all real labels (medians 0.012 to 0.035), so no tertile holds few-gene labels in the sense of the planted sparse labels (I did not compute the index on the planted labels, so the two scales are not tied). The tertile split shows no pattern that rescues a group: split-half rho is below 0.2 in all 30 tertiles, and the large kept shares are in tertiles where sum(T) is close to 0.

| System | Layer | Sparsity tertile | Labels | Median sparsity | Kept share | Mediated share | Above shuffle | Split-half rho |
|---|---|---|---|---|---|---|---|---|
| Cell lines | copy_number | high (few genes) | 2228 | 0.019 | 0.374 | 0.626 | 0.002 | 0.121 |
| Cell lines | copy_number | low (spread out) | 2228 | 0.012 | 0.286 | 0.714 | 0.000 | 0.075 |
| Cell lines | copy_number | middle | 2226 | 0.014 | 0.499 | 0.501 | 0.000 | 0.105 |
| Cell lines | rrbs | high (few genes) | 2227 | 0.017 | 0.816 | 0.184 | 0.000 | 0.054 |
| Cell lines | rrbs | low (spread out) | 2227 | 0.012 | 0.825 | 0.175 | 0.000 | 0.074 |
| Cell lines | rrbs | middle | 2228 | 0.014 | 4.811 | -3.811 | 0.000 | 0.052 |
| Cell lines | mirna | high (few genes) | 2227 | 0.017 | 0.931 | 0.069 | 0.000 | 0.047 |
| Cell lines | mirna | low (spread out) | 2228 | 0.012 | 0.504 | 0.496 | 0.000 | 0.029 |
| Cell lines | mirna | middle | 2227 | 0.014 | 15.538 | -14.538 | 0.000 | 0.079 |
| Cell lines | ms_nusinow | high (few genes) | 2228 | 0.018 | 53.245 | -52.245 | 0.000 | 0.047 |
| Cell lines | ms_nusinow | low (spread out) | 2228 | 0.012 | 1.427 | -0.427 | 0.000 | 0.053 |
| Cell lines | ms_nusinow | middle | 2226 | 0.014 | 7.89e+12 | -7.89e+12 | 0.000 | -0.003 |
| Cell lines | ms_sanger | high (few genes) | 2227 | 0.018 | 0.390 | 0.610 | 0.000 | 0.075 |
| Cell lines | ms_sanger | low (spread out) | 2228 | 0.012 | 0.372 | 0.628 | 0.000 | 0.102 |
| Cell lines | ms_sanger | middle | 2227 | 0.014 | 1.046 | -0.046 | 0.000 | 0.093 |
| Cell lines | rppa | high (few genes) | 2227 | 0.017 | 0.382 | 0.618 | 0.004 | 0.068 |
| Cell lines | rppa | low (spread out) | 2228 | 0.012 | 0.258 | 0.742 | 0.006 | 0.093 |
| Cell lines | rppa | middle | 2227 | 0.014 | 0.728 | 0.272 | 0.003 | 0.115 |
| Tumors | cn | high (few genes) | 11 | 0.018 | 8.4e+09 | -8.4e+09 | 0.000 | -0.260 |
| Tumors | cn | low (spread out) | 11 | 0.014 | -0.439 | 1.439 | 0.000 | -0.390 |
| Tumors | cn | middle | 10 | 0.016 | -0.302 | 1.302 | 0.000 | 0.164 |
| Tumors | meth | high (few genes) | 17 | 0.030 | -0.022 | 1.022 | 0.000 | -0.652 |
| Tumors | meth | low (spread out) | 17 | 0.015 | 0.035 | 0.965 | 0.000 | 0.078 |
| Tumors | meth | middle | 17 | 0.020 | -0.041 | 1.041 | 0.000 | -0.287 |
| Tumors | mirna | high (few genes) | 72 | 0.035 | -0.025 | 1.025 | 0.000 | 0.127 |
| Tumors | mirna | low (spread out) | 72 | 0.017 | -0.004 | 1.004 | 0.000 | 0.089 |
| Tumors | mirna | middle | 71 | 0.025 | -0.212 | 1.212 | 0.000 | 0.143 |
| Tumors | rppa | high (few genes) | 52 | 0.035 | -0.102 | 1.102 | 0.000 | -0.160 |
| Tumors | rppa | low (spread out) | 52 | 0.017 | -0.315 | 1.315 | 0.000 | -0.143 |
| Tumors | rppa | middle | 52 | 0.024 | -0.297 | 1.297 | 0.000 | -0.081 |

## Repeat measurement in tumors (H2, tumor cells only, Amendment A2.1)

| Tumor layer | sum(U) / sum(U of the repeat array) | Labels above repeat and shuffle | Clusters |
|---|---|---|---|
| cn | 1.026 | 0 | 0 |
| meth | -0.089 | 4 | 3 |
| mirna | 1.267 | 0 | 0 |
| rppa | 3.946 | 0 | 0 |

Sum(U) is negative in three of the four tumor groups, so these ratios of two negative sums are not readable. The cell line arm of H2 is not part of the pilot (Amendment A2.2).

## Planted checks (cited from Freeze 1)

- Principal-component labels, ridge: 0.074, 0.281, 0.475, 0.761, 0.925 for planted 0.1, 0.3, 0.5, 0.7, 0.9. This passes the lead's bar.
- Sparse 20-column labels, ridge (`planted_check_attempt1_sparse_columns.json`): 0.006, 0.039, 0.161, 0.556, 2.69.
- Sparse 20-column labels, boosted trees: 0.38, 0.55, 0.62, 0.87, 0.98.
Both learners fail on sparse labels. So the pilot cannot tell few-gene signal from noise with either learner, and this limit applies to every number above.

## Skipped tumor cells (22 of 48, 120-row rule)

| Cancer | Layer | Label families (binary, continuous) | Reason |
|---|---|---|---|
| COAD and READ | methylation (450K) | both | no 450K file for this cohort in the pilot (4 tumors with 450K and array) |
| GBM | methylation | both | 47 tumors with 450K and array, no 450K file in the pilot |
| GBM | miRNA | both | no miRNA data for GBM (0 tumors) |
| GBM | RPPA | both | 69 rows |
| LUSC | methylation | both | 20 tumors with 450K and array, no 450K file in the pilot |
| LUSC | RPPA | both | 82 rows |
| OV | methylation | both | 9 tumors with 450K (0 with array) |
| UCEC | copy number | both | 52 rows |
| UCEC | methylation | both | 1 tumor with 450K and array |
| UCEC | miRNA | both | 46 rows |
| UCEC | RPPA | both | 48 rows |

Only **UCEC** dropped out entirely: all four layers are skipped (53 tumors have the array, 52 or fewer per layer). GBM keeps only copy number. OV keeps miRNA, copy number and RPPA. LUSC keeps copy number and miRNA. COAD and READ keep miRNA, copy number and RPPA. BRCA keeps all four layers. No layer dropped out entirely: methylation (450K) runs in BRCA only (214 tumors with the array), so tumor methylation rests on one cancer. The skipped cells have rows below 120 or no layer data. Rows shown in Freeze 1 for the 450K cells (for example 4 and 20) were computed from the sample lists. On ARC the 450K file exists for BRCA only, so those cells have 0 rows. Neither count reaches 120.

## Deviations and limits

- Ridge only, with binary labels done by ridge on the 0/1 label plus a logistic calibration (a pilot simplification).
- The second RNA measurement in cell lines is not used (Amendments A1 and A2). The Zenodo copy of the GDSC array (382 lines) was found and not used. The full array needs the raw CEL files and R packages that could not be installed on ARC in one try (see STATUS).
- DepMap 24Q4 from figshare, not 26Q3 (bot check on the portal).
- Tumor driver labels use the Cell Model Passports driver list. Pathway and image-based labels were not built.
- The boosted-tree check (`v223_xgb.py`) crashed the first time on labels with missing lines. I fixed it to use only observed rows (new sha256 c2c33d2f40a82111bc94966345d69baa294e1d7fe126fd8d6fde312fc78892a4, the Freeze 1 list holds the old file). No rule or number of the ridge cells changed. K5 is not part of the verdict.
- Float32 mRNA arrays for tumors differ from the Deepmed2 copies in the last bits only (identical rounded to 4 decimals).

## What this means

The pilot cannot support the plan as written. The unique part of one layer given mRNA is not measured reliably at these sample sizes with a linear learner. Nothing in the pilot says that the seed idea is false. K2 fired through an unstable ratio, not through a clear unique signal. Per the plan, stop v223 and keep the v222 paper. If the lead wants to try again, the two limits to fix are few-gene labels (the estimator) and sample size (more lines and tumors per cell, and the full cell line array).

## Files

Tables and figure: `figures/v223_pilot/` (figure with panels a to d, one CSV per panel). Per label results: ARC `<cluster-root>/artifacts/v223/pilot/cells/` (56 label tables, 78 summaries). Summaries and K5 files are in `figures/v223_pilot/cells_summary/`.
