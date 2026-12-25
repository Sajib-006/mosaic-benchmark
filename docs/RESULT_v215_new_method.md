# v215 result: DoseSplit is killed by the frozen gate (2026-11-06)

Method: DoseSplit, a genome-ordered model for labels set by DNA copy number (plan: docs/PLAN_v215_new_method.md, gates in section 4.3).
Logged as the eighth pre-registered negative. No setting was changed after seeing any result.

## What was run
DoseSplit and DoseSplit with shuffled gene order (the control) on ARC CPU, folds 0 to 9, for 7 of the 10 development copy-number tasks.
Baselines (late fusion LE, best_simple) come from the earlier runs on Deepmed2.
All 14 ARC jobs finished. Three tasks were not run: d_lgg_codel, d_lihc_8p, d_paad_cdkn2a. Their sets could not be copied to ARC (Deepmed2 link far too slow). They cannot change the kill (see below).
Three d_* sets (HNSC EGFR, BLCA E2F3, PRAD RB1) were built on ARC from the m_* sets of the same patients: ids equal, only the label changed.

## Macro-F1, mean over 10 folds
| Task | DoseSplit | Shuffled | LE | best_simple | DS - best_simple |
|---|---|---|---|---|---|
| m_hnsc_ccnd1 | 0.8935 | 0.9326 | 0.8672 | 0.9385 | -0.0450 |
| m_blca_cdkn2a | 0.9082 | 0.9207 | 0.8593 | 0.9246 | -0.0164 |
| m_prad_pten | 0.8362 | 0.8614 | 0.8384 | 0.8602 | -0.0240 |
| m_lihc_myc | 0.6749 | 0.6136 | 0.6236 | 0.6091 | +0.0658 |
| d_hnsc_egfr | 0.8579 | 0.8824 | 0.7315 | 0.8949 | -0.0370 |
| d_blca_e2f3 | 0.8368 | 0.8949 | 0.8293 | 0.8846 | -0.0478 |
| d_prad_rb1 | 0.6572 | 0.5903 | 0.5713 | 0.5953 | +0.0619 |

## Gate
- G1 (needs mean gain of at least +0.010 over best_simple and ahead on at least 6 of 10): FAILED by count. DoseSplit is ahead on 2 of 7 (m_lihc_myc, d_prad_rb1). With 3 tasks left, at most 5 of 10 is possible, so 6 of 10 can no longer be reached. The three unscored tasks cannot change the kill. Interim mean gain on the 7: -0.0061.
- G2 (mean DoseSplit minus shuffled at least +0.008): interim value on the 7 scored tasks is -0.0045. Not met on the data seen.
- G3 (DoseSplit minus LE at least -0.015 on each): interim value passes on the 7 (worst is -0.0022 on m_prad_pten). Mean DoseSplit minus LE is +0.049.
G2 and G3 are interim values on the scored tasks only. The kill rests on G1 alone.

## Extra finding
Gene order does not help. The shuffled control is ahead of DoseSplit on 5 of 7 scored tasks. DoseSplit beats LE on average, but best_simple beats DoseSplit on 5 of 7 tasks. The gain over LE does not come from gene order.

## Files
Results: artifacts/bench_v215/{dosesplit,dosesplit_shuf}/<task>/ (also on ARC at <cluster-root>/artifacts/bench_v215). ARC jobs 8492949 to 8492962.
