# RESULT v222 analysis 3: runtime and memory (descriptive)

Plan: docs/PREREG_v222_standard.md section 4. Freeze: docs/FREEZE_v222_standard.md. Scored once on 2026-12-03 with scripts/score_v222_standard.py --part runtime. Raw output: docs/v222_scores/runtime.json. Figure: figures/v222/fig_runtime (CSV per panel next to it).

## Verdict

**Descriptive, no bar.** On one exclusive node, tuning and fitting one fold took 12 to 42 s for gene expression alone (MRNA) and 14 to 33 s for late fusion (LE, three omics). Concatenated rows and XGB cost more (ENET 38 to 135 s, XGB on CPU 111 to 533 s, XGB on cuda 113 to 180 s). The deep rows took 13 to 221 s on one A30 card and needed 0.05 to 20.8 GB of GPU memory.

- Paper sentence: "On one exclusive node, tuning and fitting a fold took 14 to 33 s for late fusion and 12 to 42 s for gene expression alone, against 13 to 221 s for the deep models, which needed up to 21 GB of GPU memory (TabPFN-Wide)."
- Time grows with training size for the tuned rows, mostly for XGB and elastic net. LE and MRNA are the cheapest tuned rows, and MRNA is not always cheaper than LE in one run (kipan: 36.6 s against 29.1 s; each cell is the mean of 2 folds, and one run has noise).
- DIABLO took 46 s per fold on ucec (the only task timed, see below).

## Seconds per fold (prefilter, tuning, one final fit and prediction; mean of folds 0 and 1)

| Row | f_paad_grade (173) | ucec (398) | kipan (641) | Where |
|---|---|---|---|---|
| LE (late fusion, with late_stack) | 17 | 26 | 29 | CPU node |
| MRNA | 12 | 20 | 37 | CPU node |
| ENET | 44 | 86 | 129 | CPU node |
| L2C | 27 | 60 | 34 | CPU node |
| SVM | 21 | 24 | 35 | CPU node |
| XGB, cpu | 137 | 485 | 349 | CPU node |
| XGB, cuda | 114 | 178 | 127 | GPU node |
| MMDynamics | 99 | 113 | 133 | GPU node |
| MOGONET | 106 | 106 | 113 | GPU node |
| CMGL | 19 | 21 | 23 | GPU node |
| TabPFN-Wide | 71 | 126 | 220 | GPU node |
| DIABLO | not timed | 46 | not timed | CPU node |

## Peak memory

- Resident memory (one process per row, includes loading the set): 1.7 GB (f_paad_grade), 3.7 GB (ucec) and 5.9 GB (kipan) for the CPU rows; 2.1, 4.1 and 6.2 GB for the GPU rows (the torch and CUDA libraries add about 0.35 GB). DIABLO on ucec: 3.8 GB (R child process).
- GPU memory (torch peak, and the nvidia-smi peak in brackets): TabPFN-Wide 5.6 (5.7), 12.1 (12.0) and 20.8 (20.3) GB on the three tasks; MMDynamics 0.29 to 0.30 (0.6 to 0.7) GB; MOGONET 0.07 to 0.09 (0.4) GB; CMGL 0.05 to 0.08 (0.3 to 0.4) GB; XGB on cuda 1.7 to 2.4 GB (nvidia-smi; torch shows 0 because XGB does not use it).

## How it was run (fixed in the freeze)

- Tasks f_paad_grade (173 patients), ucec (398) and kipan (641), folds 0 and 1, every row in its own process.
- CPU rows: one exclusive tinkercliffs normal_q node (job 9184178, host tc088), pinned to 16 cores (taskset 0-15), 16 threads. GPU rows: exclusive falcon A30 nodes, one card visible, 8 cores pinned, 8 threads (job 993445, host fal011, for XGB on cuda, MMDynamics, CMGL, TabPFN-Wide; job 998906, host fal013, for MOGONET). gpu-queue-pick surveys are in logs/gpu_queue_checks.md and logs/v222/gpuq_runtime*.txt.
- Check that the timed code is the benchmarked code: LE, L2C, SVM and MRNA equal the stored fold scores exactly (largest difference 1e-16) for all 3 tasks and 2 folds, and XGB on cuda equals the stored cuda score. ENET differs from the stored fold by 0.0175 on f_paad_grade (a recorded warning under the ENET rule; the other 5 cells match to 0.0). XGB on cpu differs from the stored cuda score by 0.011 to 0.111 (reported only).

## Deviations to know about

1. MOGONET failed in the first GPU job because the MOGONET code files were missing on ARC (my staging omitted them). They were staged and the MOGONET rows were rerun alone in a second exclusive A30 job (host fal013). Same card type, same code.
2. DIABLO was timed only on ucec. The runtime job ran before the DIABLO crash fixes (zero-variance miRNA features), so its f_paad_grade and kipan DIABLO rows failed and were not rerun. For the full DIABLO run, 420 folds on shared nodes took 39 s on average and 108 s at most (docs/RESULT_v222_diablo.md).
3. LE and late_stack share the three per-omic heads, so they are one timed row. best_simple is a sum of rows and is not timed.
4. Scaling on shared nodes (for scaling only, not for the paper's runtime): mean seconds per fold in the learning-curve runs at 10, 25, 50, 75 and 100 percent of the training fold: LE 14, 15, 16, 17, 21; ENET 8, 14, 23, 34, 45; L2C 6, 7, 13, 18, 24; SVM 3, 3, 4, 5, 7; XGB (cpu) 20, 32, 68, 115, 165; MRNA 1, 1, 2, 3, 5.

## What this cannot show

Two node types only, 2 folds and 3 tasks, one run per cell. The numbers are for these nodes and this code. The CPU rows use the plan's fixed search settings (20 settings, 3 inner folds), so the times reflect the plan and not the fastest possible code.
