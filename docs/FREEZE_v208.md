# FREEZE v208 (committed 2026-11-02 BEFORE any F chain was started)

Status at freeze (2026-11-02): fresh benchmark F is built (11 sets), no F baseline, expert or score exists. Stage 0 (four new experts on the 10 old sets) is complete on all 10 old sets.
Nothing below may be changed after the first F chain starts, except fixing a crash with a code fix that changes no setting (each fix logged with its commit).

## 1. Provenance
- Plan: docs/PLAN_v208_fresh_benchmark.md, commit 2c51d4b (task list, label rules, expanded library, choice rule, keep rules). Builder and caches: commit b360246; combiners: commit bb435c6.
- State at this freeze: `ls artifacts/bench_v208/` must show only `cache/` for the old sets, `build_fresh.log`, `smoke*` and `s0_*` logs. `ls artifacts/bench_v193/folds | grep ^f_` shows 11 fold json files only. No `artifacts/bench_v193/simple/f_*`, `deep/*/f_*` or `artifacts/bench_v208/cache/f_*` exists. Listing taken at freeze time:
- `ls artifacts/bench_v208`: build_fresh.log cache resume_test2.log resume_test.log s0_a.log s0_b.log smoke_rosmap.log stage0_choice.json stage0_choose_10sets.log stage0_choose_9sets.log
- `ls artifacts/bench_v208/cache`: brca brca_tcga coadread hnsc kipan lgg prad rosmap stad ucec (old sets only; no f_* directory)
- `ls artifacts/bench_v193/folds | grep ^f_`: f_blca_tp53 f_cesc_grade f_cesc_pik3ca f_lihc_cna f_lihc_grade f_paad_grade f_paad_tp53 f_sarc_hist f_sarc_tp53 f_thca_cna f_thca_hist (fold json files only)
- Count of any f_* entry in bench_v193/simple, bench_v193/deep/mmdynamics, bench_v193/deep/cmgl, bench_v208/cache and bench_v204/mrna_only_lr: 0.
- Code commit at freeze: 7f7cd88 (expert_cache_v208.py, combiners_v208.py, build_fresh_v208.py, fresh_chain_v208.sh, arc_fresh_v208.slurm).

## 2. Data (from docs/fresh/counts_fresh_v208.json)
11 sets, 6 cancers, pathology and DNA labels only (no expression, methylation, miRNA or integrative clusters): f_thca_hist 489/3, f_thca_cna 470/3, f_lihc_grade 346/3, f_lihc_cna 167/3, f_sarc_hist 230/4, f_sarc_tp53 231/2,
f_paad_grade 173/3, f_paad_tp53 169/2, f_blca_tp53 402/2, f_cesc_grade 244/2, f_cesc_pik3ca 278/2 (n/classes). mRNA 20,531 genes, miRNA 743, methylation about 394,000 to 395,500 probes; per-fold prefilter keeps the 20,000 most variable per omic.
Disclosed contamination (from the plan): bank labels were training targets of the v199 pretraining and v203 in-context learner; the patients' omics were used without labels in pretraining; PAAD was used in the earlier SIEVE phase with a different label; the expanded library was shaped by the sealed-set failure.

## 3. Library (10 experts) and protocol
LE, SVM, TAB, TW (5000 highest-variance columns per omic, chunked prediction), MM, CMGL (as frozen in FREEZE_v206) plus ENET (enet_concat), L2C (l2_concat), XGB (xgboost, GPU), LST (late_stack), each tuned inside every cross-fit part exactly as in run_simple_baselines_v193.
Cross-fit: 5 parts, split seed 2026 + fold + 7. Test predictions used by the combiner: bagged (mean of the 5 part models). Folds 0 to 9 of the shared 5 x 5 scheme (seed 2026).
Baselines run in the same locked batch on every F set: late_equal, late_stack, l2_concat, enet_concat, svm_rbf, xgboost, MMDynamics, CMGL, TabPFN-Wide (capped, from the cache) and mRNA-only tuned logistic regression (run after the freeze with the same harness; reported as a reference row).

## 4. Combiner (chosen by the pre-written rule of plan section 4.2 on the 10 old sets; Stage 0 numbers are post hoc)
CHOSEN: **P3-X** (anchor LE, 10 experts), by the rule of plan 4.2 applied to artifacts/bench_v208/stage0_choice.json (Stage 0 table, post hoc):
| Candidate | min gain vs LE over the 10 old sets | max regret to the strongest single method | eligible (min gain >= -0.005) |
|---|---|---|---|
| P3-X | -0.0004 | 0.0297 | yes |
| P7-X | -0.0022 | 0.0265 | yes |
| P6-X | -0.0146 | 0.0231 | no |
P3-X and P7-X are within 0.005 on max regret, so the simpler one (order P3-X, P7-X, P6-X) is taken. P7-X and P6-X are reported as reference rows.
Settings as in scripts/combiners_v208.py: temperature per expert by OOF log-loss (grid 0.3 to 6), simplex weights on OOF log-loss, shrinkage a in {0, .25, .5, .75, 1} by 5-fold CV over OOF rows with the one-standard-error rule; prediction = argmax of the blended calibrated bagged test probabilities.
Reference rows reported (not eligible as "the method"): P0 LE, P1 equal weights, P2-X, P4-X, the two candidates not chosen, S1 best single expert by OOF F1, S3 top-3 equal, P6-6 (the v206 frozen method on six experts), every single method and every expert (full and bagged).

## 5. Keep rules (fixed; F-K1 to F-K3 of the plan)
11 sets, folds 0 to 9, bagged predictions. Gain = method minus LE (late_equal). Regret = best of the single-method rows (hindsight) minus the method.
- F-K1 safety: gain >= -0.005 on at least 10 of 11 sets, >= -0.015 on every set, and no set significantly worse than LE (corrected resampled t-test, test/train ratio 1/4, one-sided, Holm over 11 sets, alpha 0.05).
- F-K2 regret: regret <= 0.020 on at least 10 of 11 sets, <= 0.030 on every set, median regret <= 0.010.
- F-K3 gain: mean gain >= +0.010 and a one-sided Wilcoxon signed-rank test of the 11 set-level gains with p < 0.05. Sensitivity (not a rule): the same on the 6 cancer-level averages.
Outcomes: pass (K1, K2, K3) = the recipe is reported as validated on 11 new cohorts; K1 and K2 pass, K3 fails = safety and regret claim only; K1 passes and K2 fails = safe but not near-best, the benchmark is the main result;
K1 fails = negative result, no further combiner tuning on F, F is used up. All single-method results enter the benchmark tables in every case.
Honest expectation written before the run: on the old sets the chosen combiner had max regret near 0.03, so F-K2 may fail; that outcome is acceptable and will be reported as such.

## 6. Never claimed
That the recipe beats the best published model by 0.02; that multi-omics beats tuned mRNA-only (it does not on average, see the mRNA-only control); robustness to real label noise; any runtime from the shared server; that F is an external cohort (it is TCGA); that F labels are subtypes in the PAM50 sense.
