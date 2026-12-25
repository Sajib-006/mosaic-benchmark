# Before scoring F once (2026-11-05)

- All 11 F sets complete: simple 10, MMDynamics 10, CMGL 10, cache 10 folds each; no zero-byte files (file counts only, no score read).
- F scoring was held for a possible PaD row (docs/PLAN_v210_interpretable_method.md section 6). PaD failed its pilot gates on the old sets (G1, G2, G3, G4 and G6 fail; artifacts/bench_v210/pad/logs/analysis.log), so no PaD row is added.
- The v211 screens (QAGG, EBSEL, ARB) were all killed at Stage 1 (docs/SCREEN_RESULT_v211.md). No new candidate is added.
- F is scored once with the frozen candidate P3-X and the keep rules of docs/FREEZE_v208.md, unchanged.
- PaD crash fix (rosmap has no mapped gene sets: one constant program column) changes no setting.
