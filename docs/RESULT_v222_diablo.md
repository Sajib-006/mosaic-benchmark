# RESULT v222 analysis 5: DIABLO (mixOmics block.splsda)

Plan: docs/PREREG_v222_standard.md section 6. Freeze: docs/FREEZE_v222_standard.md. Scored on 2026-12-02 with scripts/score_v222_standard.py --part diablo, after the rerun described below. Raw output: docs/v222_scores/diablo.json. Figure: figures/v222/fig_diablo (CSV per panel).

## Verdict

**DIABLO ADDS NOTHING** (the safety rule fixed in the plan: mean ratio to best_simple below 1.0 and best on at most 2 of 42 tasks).

- Mean ratio of DIABLO F1 to the best tuned simple row: 0.825 over 42 tasks (median 0.821, range 0.528 to 1.030). Mean F1 0.643 against 0.782 for best_simple and 0.763 for late fusion.
- Mean ratio to late fusion (LE): 0.840. DIABLO was above best_simple on 2 tasks (m_blca_pap 1.030, m_kirp_type 1.013) and above LE on 3.
- DIABLO was best on 0 of 42 tasks against all stored rows of the task (simple rows, MRNA, and the deep rows that exist).
- Paper sentence: "DIABLO, a sparse multi-block method, reached 0.82 of the best tuned simple model's score on average and was best on none of the 42 tasks."
- Lowest ratios: d_hnsc_egfr 0.528, prad 0.617, f_thca_cna 0.617.

## Setup as run

42 benchmark tasks (also brca and rosmap), folds 0 to 9 (420 folds). Same training-only prefilter, then the top 2,000 features per block by training variance, then an inner stratified 3-fold search (seed 2026 plus fold) over ncomp 1 to 3 and keepX 10, 25, 50, 100 (same for all blocks, design 0.1) scored by macro-F1 of the max.dist weighted vote. mixOmics 6.34.0 on R 4.5.2 (tinkercliffs). Mean fold time 38.6 s, longest 108 s (kill rule: 30 minutes). No fold failed in the scored run.

## Self-test and a disclosed first pass

- Self-test (E59): shuffled labels on ucec, folds 0 to 2. F1 0.236, 0.236, 0.142 against chance 0.280, 0.217, 0.196. Fold mean 0.205 against 0.231 (difference 0.026), all folds ran. Passed under the fold-mean reading confirmed by the lead (the largest single fold gap was 0.054). The pass check itself first crashed on a launcher bug (bare `python` after `module load R`, no pandas); it was rerun on the existing artifact with the venv python, no refit.
- First real pass crashed: 359 of 420 folds failed (an rlang version clash on some nodes, and mixOmics stopping on zero-variance miRNA features inside inner folds). That pass was scored by mistake before the failures were noticed; its numbers (mean ratio 0.33) are not a result and were moved aside (docs/v222_scores/diablo_FIRSTPASS_CRASHED_not_a_score.json, artifacts/diablo_v222/runs_firstpass_crashed on ARC). Fixes, with no setting changed: the Rlib copy first in the R library path, and features with zero variance in the fitting set dropped in each fit (the same columns dropped from the new data). Crashed folds are rerun, never kept. All 420 folds then ran. Code hashes of scripts/diablo_v222.py, scripts/run_diablo_v222.R and scripts/arc_v222.slurm differ from the freeze for these reasons (listed in docs/STATUS_v222_standard.md).
- The headline number above comes from the complete rerun only.

## What this cannot show

DIABLO was run once with the plan grid, not tuned further. Zero-variance filtering inside each fit is our choice and may cost DIABLO a little. The comparison rows come from stored runs (cuda XGB) and not from the CPU reruns.
