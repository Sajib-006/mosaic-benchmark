# v221 result: A4b spike-in rerun, STOPPED by K1

## Verdict

- **Outcome E, STOPPED by K1 (pool too small).** The real calibration (Deepmed2, tmux mosaic_v221_calib, 2026-11-19 19:18 to 19:34, log
  logs/v221_calibrate.log) stopped in the first cohort. The HNSC epigenetic pool held **205 genes, below the K1 minimum of 300**. 1,146 genes
  had at least 3 visible promoter probes. The other pool rules (mean visible promoter beta below 0.2, a visible mRNA column with floor share
  at most 0.50) cut them to 205.
- By the plan (section 8, K1): stop before the freeze, no GPU, and any fix is a new draft. The lead decided not to draft v222, so the
  spike-in line ends here. No freeze was made (no docs/FREEZE_v221_A4.md), no row was fit, no GPU job ran, and ARC was not used.
- **Paper sentence (outcome E):** "We could not build a plant that passed the leak checks, so the spike-in check is reported only as the
  v219 limit." The v219 limit sentence stays: the frozen v219 simulation failed its bar because of a planting fault. Here the stop came from
  the pool rule (K1), not from a leak gate. Outcome E covers both.

## Gate table

What each check covered, and where it ran. Only the 12 HNSC driver tasks ran on real data, so those rows are descriptive.

| Check | Fake parent, A1.6 (code check) | Real data (descriptive, before K1) |
|---|---|---|
| G1 zero and bound indicators | 36 of 36 clean tasks pass | 12 of 12 HNSC driver tasks pass |
| G3 task-level probe (twin limits) | 36 of 36 clean tasks pass | 12 of 12 pass |
| G4 prefilter survival | 36 of 36 pass | 12 of 12 pass |
| G2 single-feature trees (descriptive only, A1.5) | fails on most clean tasks, as expected for real signal | 5 or 6 of 6 driver features over the parent + 0.03 in every task (real signal) |
| Null tasks (G1, G3; at most 1 G3 failure) | 3 of 3 pass | not reached |
| Positive control (v219 plant must be flagged) | 12 of 12 flagged | not reached |
| Null identity with v219 | passes | not reached |
| Calibration and rebuild unit checks | pass | 15 of 15 pass (12 tasks, 3 pairing checks) |

The fake-parent rows come from logs/v221_fake_gates_A16.log (HNSC only, n 200) and the 16 unit tests (logs/v221_unit_tests.log). They show
that the gates work as built: the clean rank-shift plant passes, null classes pass, and the v219 additive plant is caught. They are a check
of the code, not a result.

## Real HNSC driver tasks reached before K1 (descriptive)

Oracle AUC within 0.0005 of target in all 12 tasks. XGB and L2 are the small CPU probes of G3 on the 6 planted columns (out of fold, folds
0 to 4). The limit is the max over 50 random-class twins + 0.02.

| Task | Gene | Oracle AUC | XGB AUC | L2 AUC | XGB minus oracle (limit) | XGB minus L2 (limit) |
|---|---|---|---|---|---|---|
| sb_hnsc_driver_070_0 | C22orf26 | 0.700 | 0.628 | 0.724 | -0.072 (0.114) | -0.096 (0.147) |
| sb_hnsc_driver_080_0 | C22orf26 | 0.800 | 0.763 | 0.839 | -0.036 (0.114) | -0.076 (0.147) |
| sb_hnsc_driver_090_0 | C22orf26 | 0.900 | 0.907 | 0.936 | 0.007 (0.114) | -0.029 (0.147) |
| sb_hnsc_driver_097_0 | C22orf26 | 0.970 | 0.971 | 0.983 | 0.001 (0.114) | -0.012 (0.147) |
| sb_hnsc_driver_070_1 | C7orf31 | 0.700 | 0.729 | 0.750 | 0.029 (0.133) | -0.021 (0.125) |
| sb_hnsc_driver_080_1 | C7orf31 | 0.800 | 0.847 | 0.858 | 0.047 (0.133) | -0.012 (0.125) |
| sb_hnsc_driver_090_1 | C7orf31 | 0.900 | 0.939 | 0.946 | 0.039 (0.133) | -0.007 (0.125) |
| sb_hnsc_driver_097_1 | C7orf31 | 0.970 | 0.980 | 0.985 | 0.010 (0.133) | -0.005 (0.125) |
| sb_hnsc_driver_070_2 | TST | 0.700 | 0.682 | 0.728 | -0.018 (0.119) | -0.046 (0.126) |
| sb_hnsc_driver_080_2 | TST | 0.800 | 0.797 | 0.841 | -0.003 (0.119) | -0.044 (0.126) |
| sb_hnsc_driver_090_2 | TST | 0.900 | 0.922 | 0.935 | 0.022 (0.119) | -0.012 (0.126) |
| sb_hnsc_driver_097_2 | TST | 0.970 | 0.985 | 0.982 | 0.015 (0.119) | 0.002 (0.126) |

On the clean plant the tree probe never beats the linear probe by more than 0.002. In v219, XGB reached 0.98 on plants whose oracle AUC was
only 0.70. L2 sits above the oracle in some tasks because the 5 neighbour genes carry half-strength signal that the one-gene oracle does not use.

## What this means for the paper

- A4 (v219) stays a limit: it failed its bar because of a planting fault. A4b (v221) was stopped before any row was fit, because the HNSC
  epigenetic pool was too small under the visibility and floor rules. Neither run supports or rejects the class-to-row map.
- Do not cite the 12 driver gate rows as evidence about the map. They only show that the rank-shift plant had no tree-only artifact on
  those tasks.

## Run record

- Commits: 1522c95 (prereg draft), 2a5183e (Amendment A1, A1.1 to A1.6), 3aeec06 (C1 code freeze, docs/FREEZE_v221.md), and this result
  commit.
- Amendment path, all decided before any real calibration: A1.1 matched-null G2 failed clean plants (real signal beats its random-class
  parent). A1.5 made G2 descriptive and G3 a task-level gate with twin limits. A1.6 moved to 50 twins with limit max + 0.02, after 1 of 3
  fake nulls failed with 20 twins.
- Real calibration outputs (partial, at the K1 stop): docs/mech_v221/plant_spec_v221_K1stop.json (sha256 151a5987...bfc7) and
  docs/mech_v221/gates_v221_K1stop.json (sha256 35c5da5e...2d37). Log: logs/v221_calibrate.log.
- Label-free real-data finding kept for any later work: PRAD has 2,912 mRNA columns with exact zeros and a negative minimum (A1.2 froze them).
- Ledger E42 to E44.
