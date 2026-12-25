# FREEZE v222 standard analyses (analyses 1, 2, 3 and 5)

Date: 2026-11-23. Plan: docs/PREREG_v222_standard.md (commit 0200494). Analysis 4 is frozen separately by the other agent (FREEZE_v222_outside.md) and is not touched here.
This file is committed before any real fit of analyses 1, 2, 3 and 5. Smoke tests used one task (f_paad_grade, folds 0 only) and their outputs were deleted; no score was read.

## Code (sha256, recorded by the freeze commit)
- 278b13aab4c3bb8b18b530316b11a31d0c0c8065c4a9f940205da2ca9c05ffa5  scripts/v222_common.py
- 9ef4e1f81878951a6976a7ae9bfe44cbbd88308cd81af67b2c8ff387f59d78e1  scripts/curves_v222.py
- 2d1adb9c05762383c07c76d98f4e046b1b70dc16291ddff304268b7173d132d6  scripts/missing_v222.py
- 411f5c256ccf12b53ecba8719f360908b095b1084efe81b4c6dac13de193f6d0  scripts/build_allpat_v222.py
- e05b86ff7564996e7cbaff8fe6f70e045354842167dca06ccabece1b1142e021  scripts/runtime_v222.py
- 64fe2a576691103fa3dcbba79e63f20fc3fced97aebb18bde2574ff866e89b3c  scripts/diablo_v222.py
- 139484b9a47a71cf003396f8345c7f79132c381096c451904bc5dd3d64e3c7b7  scripts/run_diablo_v222.R
- 2228058d15749ea82fb20268b3f110181eb60578d6416a1829e630d58e4d3a2d  scripts/score_v222_standard.py
- 4f3ced1bd3105e5e0fe7ad4106d6884f503949995e84ac6e59753d4dc002e993  scripts/arc_v222.slurm
- 1875be6638107e4e8ed5e89ea501d7b213bc500f931e73895ae2e43a5fdd44bd  scripts/arc_deep_v222.slurm
- 7edcffe75fc4702e90fd1b19618c4327f7cb26ae93708908c6cf0750a9abda77  scripts/arc_runtime_v222.slurm
- d42983afd86e3d3cbdf1fa40c7344b19ae42639443edce80f06c3cf2c363d0ee  scripts/arc_install_mixomics_v222.slurm
- cbef1bcaedb42f4a4272c7bef6a07323e5483db0625f25adccbfaa76dab6dae6  scripts/arc_login1_v222.sh
- 134f772becb1e4967fed2317cb5293472f32b189606e942d85b0cfda466ff7b2  scripts/v222_tasks_curves.txt
- c70fdee105c6e5d954c958a260f95ab689bdbeb3e66b1c703d16ba3b6f4f9135  scripts/v222_tasks_testtime.txt
- 81781d4695e9bafe645064c76feba1a32bcf8a2cfbecb845d6dab6dc59970e64  scripts/v222_tasks_allpat.txt
- 2a692c68c91c78f3ceb861ebd9cc9fdad198b4d685d8b3bd3e2e051a28e45686  scripts/v222_tasks_diablo.txt
- dd9aad092bd8d8b33dfc65319173f5fafd9e090bb389c680af34d60b20ea33ba  scripts/v222_tasks_shuffle.txt
- 90d9499b9e024aafe83bbdbd3c6b4a44587c4afefabeff611dfce96c1cdea86e  tests/test_v222.py
- 4618cc0401ff5b3b24c50d4939ef53f2752f50c792836bdbe28f65b598bd07e1  tests/test_v222_score.py

## Task lists
- Analysis 1 simple rows and MRNA, 18 tasks, folds 0 to 9, sizes 0.10, 0.25, 0.50, 0.75, 1.00: d_blca_e2f3, d_lgg_codel, d_lihc_8p, f_blca_tp53, kipan, lgg, m_blca_cdkn2a, m_blca_pap, m_hnsc_ccnd1, m_hnsc_grade, m_lgg_idh, m_prad_pten, r_brca_lobular, r_hnsc_cdkn2a, r_hnsc_sox2, r_stad_grade, r_ucec_grade, ucec
- Analysis 1 deep rows (MMDynamics, TabPFN-Wide, CMGL), 4 tasks: kipan, lgg, ucec, f_blca_tp53. One GPU card type for all deep cells (chosen by gpu-queue-pick for a SMALL job, then kept).
- Analysis 2a, 63 tasks (40 TCGA benchmark tasks without ROSMAP and the MOGONET brca set, plus the 23 v217 tasks), folds 0 to 4: see scripts/v222_tasks_testtime.txt
- Analysis 2b: tasks chosen by scripts/build_allpat_v222.py with the plan rule (coverage below 0.90 and at least 30 more labelled patients with mRNA). Built 2026-11-24 (labels and omics only), 10 tasks pass: r_ucec_meth (cov 0.678, +114 patients) ; r_stad_lauren (cov 0.803, +38 patients) ; r_brca_lobular (cov 0.687, +309 patients) ; r_ucec_mrna (cov 0.657, +110 patients) ; r_ucec_grade (cov 0.780, +112 patients) ; r_stad_grade (cov 0.825, +43 patients) ; ucec (cov 0.785, +109 patients) ; stad (cov 0.896, +40 patients) ; coadread (cov 0.769, +102 patients) ; kipan (cov 0.718, +248 patients). Counts in docs/allpat_v222/counts_allpat_v222.json; list in scripts/v222_tasks_allpat.txt. r_ucec_meth and r_ucec_mrna are circular. Not passing: lgg, prad, hnsc.
- Analysis 3: f_paad_grade (173), ucec (398), kipan (641), folds 0 and 1, rows LE (with late_stack, one shared run), ENET, L2C, SVM, XGB (cpu), XGB (cuda), MRNA, MMDynamics, MOGONET, CMGL, TabPFN-Wide, DIABLO if analysis 5 runs.
- Analysis 5: 42 benchmark tasks, folds 0 to 9: see scripts/v222_tasks_diablo.txt

## Class and circular tables (written rule, label definition only; no score)
driver: d_blca_e2f3, d_hnsc_egfr, d_paad_cdkn2a, d_prad_rb1, m_blca_cdkn2a, m_hnsc_ccnd1, m_lgg_tert, m_lihc_myc, m_prad_pten, prad, r_hnsc_cdkn2a, r_hnsc_sox2, r_blca_ccnd1, r_prad_myc, r_cesc_sox2, r_sarc_cdkn2a, r_lgg_cdkn2a, r_esca_cdkn2a, r_sarc_rb1, r_esca_myc
epigenetic: coadread, m_hnsc_meth, m_lgg_idh, m_lihc_meth, m_pcpg_meth, m_thca_meth, stad, ucec, r_sarc_meth, r_luad_meth, r_ucec_meth, r_blca_hyper, r_blca_hypo
expression: brca_tcga, f_cesc_grade, f_lihc_grade, f_paad_grade, f_sarc_hist, f_thca_hist, hnsc, kipan, lgg, m_blca_pap, m_hnsc_grade, m_kirp_type, m_prad_gleason, m_thca_mrna, r_lihc_mrna, r_cesc_hist, r_paad_hist, r_stad_lauren, r_brca_lobular, r_ucec_mrna, r_ucec_grade, r_stad_grade, brca
other: d_lgg_codel, d_lihc_8p, f_blca_tp53, f_cesc_pik3ca, f_lihc_cna, f_paad_tp53, f_sarc_tp53, f_thca_cna, rosmap
Circular (flagged in every table): brca_tcga, hnsc, m_hnsc_meth, m_lihc_meth, m_pcpg_meth, m_thca_meth, m_thca_mrna, r_blca_hyper, r_blca_hypo, r_lihc_mrna, r_luad_meth, r_sarc_meth, r_ucec_meth, r_ucec_mrna

## Choices made where the plan leaves room (fixed now, before any real fit)
1. Curves, y per (task, size) = mean over the 10 folds of log(F1 of MRNA / F1 of LE); a score of 0 is set to 0.01. CR2 cluster = cancer (KIPAN is one cancer, 9 clusters). TOST, margin log(1/0.95), alpha 0.05, df = clusters - 1.
2. Curves, outcome table checked in the order of plan section 2.5. Slope = OLS slope of y on log2(f) over scored sizes (at least 3 sizes) per task, mean over tasks, CR2 by cancer, two-sided t test.
3. Curves, L1d is asserted in every cell: the mRNA head of the late-fusion code (copy of per_omic_stack in v222_common.stack_with_heads) must equal the MRNA row to 1e-12.
4. Curves, INT = the row with the highest inner-CV macro-F1 among late_equal, enet_concat, xgboost, l2_concat in that fold (best_score_ of each search; OOF macro-F1 for late_equal).
5. Curves, a (task, size) is scored only if all 10 folds are present and every class has at least 5 kept patients in every fold (decided from labels before any fit; eligibility.json).
6. Curves, shuffled-label control L1b: r_hnsc_cdkn2a, size 0.25, folds 0 to 2, training labels shuffled among kept rows (seed 100 + fold); chance level = macro-F1 of the same predictions against test labels shuffled by the same generator.
7. Missing omics 2a, mask = test block set to the training median of the kept features (same value as the prefilter fill). drop = LE only. refit = ENET, L2C, XGB (cpu) refit on the omics left (drop_mrna refits on meth + mirna). MRNA unchanged when meth or mirna is missing, cannot run without mRNA.
   share kept = mean macro-F1 over folds in the condition / mean macro-F1 over folds of the same row, full. "Loses most when X is missing" = the condition with the lowest mean share kept per row, over the four conditions (and also reported over single-omic conditions).
   P2 is scored first; if it fails the scoring stops (K2) before any other 2a number is read.
8. Missing omics 2b, sets a_<task>.npz hold only the added patients; they are appended after the complete-case rows when loaded, so stored fold indices stay valid. LE heads each train on the patients that have that omic, MRNA on all patients with mRNA,
   concatenated rows use the training median fill. The complete-case arm is recomputed in the same job. Endpoint ratio all / cc of fold-mean macro-F1 per task; mean over tasks; 95 percent interval by a paired bootstrap over the 10 folds (10,000, seed 2026). "Helps" = mean ratio at least 1.01 and the lower end above 1.
9. DIABLO, tune.block.splsda reports error rates only, so the same grid (ncomp 1 to 3, keepX 10, 25, 50, 100 for all blocks, design 0.1) is searched with an own inner stratified 3-fold loop (seed 2026 + fold) that scores macro-F1 of the max.dist weighted vote. Ties go to fewer components, then fewer features. Folds 0 to 9 for all 42 tasks (also brca and rosmap).
   Best-on count: DIABLO fold-mean macro-F1 over folds 0 to 9 above the best of the stored rows of that task (simple rows, MRNA, and the deep rows that exist) over the same folds. Ratio to best_simple = ratio of fold means.
10. Runtime, every row runs in its own process; LE and late_stack share the per-omic heads, so they are one row ("late_fusion"); best_simple is the sum of the four tuned simple rows plus the stack and is derived, not timed. CPU rows run on one exclusive tinkercliffs node pinned to 16 cores (taskset 0-15); GPU rows on one exclusive falcon A30 node, one card visible and 8 cores pinned.
11. Compute rules from the plan: K3 for curves (first 3 tasks more than twice the estimate: folds 5 to 9 dropped for the rest before any score), K4 (TabPFN-Wide above 15 minutes per fold or out of memory), K3 for 2a (XGB refit dropped after 10 tasks if over twice the estimate). Decided by time only and logged in STATUS.
12. Pre-scoring rule change (lead decision, 2026-11-23): an ENET miss above 0.01 in the L1c and L2a checks is a recorded warning (WARN_enet, size reported in the result files), not a stop. LE, L2C, SVM and MRNA keep the exact 1e-6 stops. Reason: saga has no seed and is sensitive to threads and BLAS; v220 showed ENET matching exactly in one setting and moving in another. All real ENET fits run in one fixed environment, the tinkercliffs CPU jobs. (Deepmed2 smoke runs are not part of the record: f_paad_grade fold 0 ENET differed by 0.0175 there.)

## Scoring
One run per analysis with scripts/score_v222_standard.py (--part curves|missing|runtime|diablo), after all runs are COMPLETE and the leak checks have passed. Nothing in the rules above changes after a score is seen. A failed fit is rerun with the same settings.

## Smoke results before the freeze
- f_paad_grade fold 0: curves at 25 and 100 percent ran, the L1d assert passed, LE, L2C, SVM and MRNA equal the stored scores exactly at 100 percent. 2a fold 0 passed L2a (LE, L2C, ENET, MRNA equal stored; XGB cpu against stored cuda is reported only). 2b r_stad_lauren fold 0: the complete-case arm equals the stored scores for LE, L2C, ENET and MRNA; no added patient is in a test fold. Outputs deleted; no score was read.
- mixOmics failed to install on Deepmed2 (R 4.1.2, ggplot2 needs S7). It is checked on ARC. If it cannot be installed there either, the plan kill rule drops DIABLO and the drop is reported in one supplement line.
