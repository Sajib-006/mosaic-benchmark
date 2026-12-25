# Result of v228 (last tie test at 4,000 patients)

Plan: docs/PREREG_v228.md. Freeze 1: docs/FREEZE_v228.md, sha256 931ad4f025f66c89bd6775ee2c552515b9deecfe2c46cb4c85bc3806c225e762.
Scored once on 2026-12-24 by scripts/score_v228.py. Numbers: docs/v228/scores_v228.json. Figure: figures/v228/v228_main.png (panel a real_tost_pair_B.csv, b planted_gain_by_u.csv, c u_star.csv).

## Verdict: READABLE FRONTIER, TIE

All gates pass. On the 17 real labels at 4,000 pooled patients, INT_M and INT tie within 5 percent.

## Checks before scoring

- Freeze hash matches and is in the ledger. All code and data hashes in the freeze match.
- All 2,118 expected fit files exist.
- Three array tasks hit the 5 hour wall limit (CPU real shard 3, XGB real shard 3, XGB planted shard 0). They were run again with the same code and settings and a longer limit (jobs 9778779, 1174491, 1174492). Finished folds were skipped. No rule or code changed.

## Primary test (H1), pair B

114 cells in 21 cancer types. Ratio is INT_M / INT. Below 1 means fusion is ahead.

| Training patients | Ratio | 90 percent interval | TOST p | Word |
|---|---|---|---|---|
| 250 (descriptive) | 1.017 | 1.006 to 1.028 | 1.5e-05 | TIE |
| 1,000 (descriptive) | 0.998 | 0.989 to 1.006 | 2.1e-09 | TIE |
| **4,000 (primary)** | **0.996** | **0.985 to 1.007** | **2.0e-07** | **TIE** |

Mean scores at 4,000: MRNA 0.693, LE 0.657, INT_M 0.694, INT 0.696.

## Gates

| Gate | Result | Number (bar) |
|---|---|---|
| G1 oracle, u = 0 | Pass | mean gain 0.0005, upper end 0.0013 (below 0.0513) |
| G1 pair B, u = 0 | Pass | mean gain 0.0087, upper end 0.0130 (below 0.0513). Share of units above 5 percent 0.087, not gated |
| G2 methylation, u = 0.5 | Pass | oracle gain 0.170, lower end 0.156 (above 0.0513) |
| G2 miRNA | Pass | 0.165, lower end 0.154 |
| G2 RPPA | Pass | 0.178, lower end 0.161. Share of all units above 5 percent 0.96 (at least 0.80) |
| K3, corrected gain at u = 1 | Does not fire | methylation 0.242 (lower end 0.212), miRNA 0.381 (0.347), RPPA 0.408 (0.381) |
| K4, shuffled labels | Does not fire | 22 rows, largest abs D 0.011 (band 0.03) |
| K5, compute | Does not fire | CPU 64.6 node-hours (cap 100), GPU 55.2 hours (cap 110). Sum of fit seconds, reused v227 fits included, killed units not counted |
| K6, planted part from mRNA | Does not fire | mean R2 -0.033, largest 0.163 |

## Frontier u* (planted labels, 4,000 patients, pair B, corrected for u = 0)

| Layer | u* | 90 percent bootstrap interval | Dense / sparse alone | Oracle u* | Pair A u* (descriptive) |
|---|---|---|---|---|---|
| Methylation | 0.42 | 0.37 to 0.47 | 0.33 / 0.53 | 0.14 | 0.52 |
| miRNA | 0.25 | 0.21 to 0.28 | 0.25 / 0.25 | 0.13 | 0.36 |
| RPPA | 0.24 | 0.21 to 0.28 | 0.22 / 0.26 | 0.14 | 0.35 |

The models need about 2 to 3 times the layer-only share that a reader with the true directions needs.

## Descriptive only

- Pair A (MRNA / LE): 1.013 at 250 (TIE), 1.042 at 1,000 (NOT SETTLED), 1.053 at 4,000 (NOT SETTLED). Section 2 of the plan shows that LE calls too many patients positive as the data grow.
- Slope of log(INT_M / INT) per doubling of size: -0.0054 (SE 0.0021). Pair A: 0.0097 (SE 0.0030).

## What the paper may say

At 4,000 patients INT_M and INT tie within 5 percent. The same models read a planted layer-only share of 0.42 (methylation), 0.25 (miRNA) and 0.24 (RPPA) over the expression signal. So a layer-only share above these values is absent from these real labels, on average over the 17 labels.

## Limits to state with that sentence

- The tie is a mean over 114 cells. It does not rule out layer signal in one label or one cancer type.
- u* holds for layer-only signal built the way the planted labels are built (dense or sparse directions of the part that a ridge on 5,000 genes cannot predict).
- Shares below u* would not be seen. The test says nothing about them.
- One data set (TCGA). No new biology. The v227 kill stands as reported. There is no v229.
