# Result of the v227 pilot (readability frontier)

Plan: docs/PREREG_v227.md with amendment A1. Freeze 1: docs/FREEZE_v227_pilot.md, sha256 c4735d2e957adcbfd0864a7ea5615cb019f5f70f8a2b191b0580ea722e915c68 (hash file and ledger value match).
Scored once on 2026-12-21 by scripts/score_pilot_v227.py. Numbers: docs/v227/pilot_scores_v227.json. Figure: figures/v227_pilot/pilot_v227.png (one CSV per panel next to it).

## Verdict: KILL

K1 and K2 fire. K3, K4 and K5 do not fire. K0 and K6 were settled before the freeze. By plan section 11 the main study does not start. No rule was changed.

| Rule | Result | Number |
|---|---|---|
| K1, power (pair A) | **Fires** | Power of the tie test at 4,000 patients 0.004 (bar 0.80). Power of the flat test 0.009 (bar 0.80) |
| K2, oracle gate and false detection | **Fires** | G1 fails for pair B in the pooled arm at 4,000: 6 of 29 units (0.21) have a gain above 5 percent (bar 0.20). G2 passes everywhere |
| K3, empty frontier | Does not fire | At 4,000 patients and u = 1, all three layers have a gain above 5 percent in both pairs |
| K4, shuffled labels | Does not fire | Every row inside its band (single cancers largest abs D 0.007, band 0.02 to 0.04; pooled largest abs D 0.011, band 0.03) |
| K5, compute | Does not fire | CPU 23.2 node-hours (cap 110). GPU 34.1 hours as the sum of fit seconds (cap 80) |

## Checks before scoring

- Freeze hash, ledger hash and the code hashes of fit_v227.py and v227_lib.py match the freeze.
- All expected prediction files exist: p1 800, p2s 2,800, p2p 280, p3s 700, p3p 24. All 23 CPU array jobs and 12 falcon A30 jobs ended COMPLETED.
- One crash fix with no rule change. The first scoring run stopped with a TypeError in scorelib_v227.py (gate_g2 had an unused second argument with no default) before it wrote any number. The argument now has a default. The hash of scorelib_v227.py went from bd542c80f25e5f0d08454752f1aa8aba5fff9380ad0569f10d898e2f1557f0d8 to 46be20435139f96ec7e1e150fa8bb24cb9f167355582073784dcdf2ccab20cfb. The score was then run once. Ledger row E98.

## K1: noise of the H2 test (P1)

P1 fits the mRNA-only rows on real layers and the fused rows on shuffled layers (NC1), 8 real labels, 64 cells in 18 cancer types.

| Training patients | MRNA / LE with shuffled layers | INT_M / INT with shuffled layers |
|---|---|---|
| 250 | 1.083 | 1.034 |
| 1,000 | 1.221 | 1.033 |
| 4,000 | 1.393 | 1.019 |

- Pair A: cell SD of the log ratio at 4,000 patients 0.226, cancer SD 0.162, slope SD 0.048. Equal-weight fusion with three noise heads loses more as the training set grows. The test cannot show a tie. The planned top-up of draws at 250, 500 and 1,000 does not change the SD at 4,000 (one draw), so it cannot rescue the tie test.
- Pair B: cell SD 0.050, cancer SD 0. Power of the tie test 1.00. Power of the flat test 0.43, below 0.80, so pair B would get no verdict word.
- H1b: power with 6 labels per cancer and layer is 0.77 for RPPA at 100 patients and above 0.93 for the other layers and sizes. Below 0.80 for one case makes H1b descriptive.

## K2 and K3: planted gate (P2)

Gain is the log of the fused score over the mRNA-only score (5 percent is 0.0513). Mean gain by planted share u, pair B (oracle in brackets):

| Arm and size | Layer | u = 0 | u = 0.5 | u = 1 |
|---|---|---|---|---|
| Pooled, 250 | methylation | -0.023 (0.001) | 0.116 (0.218) | 0.089 (0.588) |
| Pooled, 250 | miRNA | not run | 0.100 (0.174) | 0.221 (0.600) |
| Pooled, 250 | RPPA | -0.020 (-0.005) | 0.091 (0.198) | 0.303 (0.560) |
| Pooled, 4,000 | methylation | 0.008 (0.003) | 0.133 (0.212) | 0.187 (0.630) |
| Pooled, 4,000 | miRNA | not run | 0.125 (0.181) | 0.303 (0.654) |
| Pooled, 4,000 | RPPA | 0.023 (0.001) | 0.140 (0.187) | 0.433 (0.706) |
| Single cancer, 100 | methylation | -0.007 (0.002) | -0.006 (0.152) | not run |
| Single cancer, 100 | miRNA | not run | 0.037 (0.148) | not run |
| Single cancer, 100 | RPPA | 0.018 (-0.007) | 0.051 (0.163) | not run |
| Single cancer, 240 | methylation | -0.020 (0.001) | 0.036 (0.159) | not run |
| Single cancer, 240 | miRNA | not run | 0.073 (0.155) | not run |
| Single cancer, 240 | RPPA | 0.002 (-0.002) | 0.081 (0.168) | not run |

- The pilot has only u of 0, 0.5 and 1, so no u* is estimated. At 4,000 patients the model gain (log scale) is 0.19 to 0.43 at u = 1 and 0.13 to 0.14 at u = 0.5. A reader with the true directions gains 0.19 to 0.71.
- The ratio of fused to mRNA-only at u = 0.5 is 1.14 (methylation), 1.13 (miRNA) and 1.15 (RPPA) at 4,000 patients in pair B. In single cancers at u = 0.5 the gain reaches 5 percent only for RPPA at 100 and 240 patients and for miRNA at 240.
- G2 passes in every arm, size and layer (oracle share of units above 5 percent 0.97 to 1.00).
- G1: the oracle is clean everywhere (0 of units above delta). Pair A and pair B models pass except pair B at 4,000 pooled (share 0.21, mean gain 0.015, upper end of its interval 0.029, which is below 5 percent). The failure is the share rule by one unit.
- Pair A at u = 0 is negative at 250 patients (-0.054 for methylation), the noise-head cost.

## K4: shuffled labels (P3)

Single cancers (7 cancers, 5 permutations): deviation from chance between -0.007 and 0.006 for all 11 rows. Pooled (3 permutations, 1,000 patients): between -0.011 and 0.008. No row outside its band.

## What this means

- Planted signal that sits only in another layer is readable by the models in the pooled arm at 4,000 patients (K3 clear, gains of 0.19 to 0.43 at u = 1).
- The kill comes from two rules. Pair A has no power, because the shuffled-layer fused row falls far behind gene expression as the data grow. And pair B reads 6 of 29 false units at u = 0 in the pooled arm at 4,000 patients, one unit above the bar.
- Per plan section 11 there is no rescue: no change of labels, cells, rules, rows, settings, seeds, device, metric, statistic, margin or bar. A new plan would need a new pre-registration.
