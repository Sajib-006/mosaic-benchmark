# FREEZE v208 addendum: crash fixes during the blind F run (2026-11-04)

FREEZE_v208.md (commit d43ad8c) allows crash fixes that change no setting. Three crashes happened on ARC after the freeze. Each fix is a code or file repair; no expert, grid, seed, combiner, rule or task changed.
What was read to find them: stderr logs (tracebacks), `ls` and file sizes, file counts. No F fold score, prediction or result CSV was opened or printed.

| # | Crash (ARC, 6 h pieces) | Cause | Fix | Affects |
|---|---|---|---|---|
| 1 | `TypeError: Object of type int64 is not JSON serializable` at the end of a cache fold (f_sarc_hist, f_blca_tp53) | a fold resumed from a part checkpoint after a time-limit stop loads numpy integers into the info dict | `json.dumps(..., default=...)` converts numpy integers (expert_cache_v208.py) | only resumed folds; values unchanged |
| 2 | `EmptyDataError` in the cache step of f_lihc_grade | two result files were left at 0 bytes (simple pred_fold2.csv, MMDynamics pred_fold0.csv), written when a job stopped mid-write | the empty files and their rows in folds.csv were removed so those folds rerun with the same seeds | f_lihc_grade, 2 folds of baselines |
| 3 | `ValueError: Input contains NaN` in MMDynamics f_sarc_tp53 fold 1 (metrics step) | the run returned non-finite probabilities (training diverged) | rows with non-finite probabilities get the training class frequencies; logged as `nan_rows` in the baseline folds.csv and as a NOTE line in the cache log (run_deep_baselines_v193.py, expert_cache_v208.py) | MMDynamics on f_sarc_tp53 (baseline row and the MM expert); any other fold that diverges |

Rule for item 3, written before the rerun: it replaces only non-finite rows; finite predictions are never altered; the number of replaced rows is reported in the F result.
Code commit for the fixes: recorded in the server git log (message starts "v208 crash fixes").
The chain script prints "chain done" even when a step fails; completeness is judged by file counts (10 cache folds per set), not by that line.
