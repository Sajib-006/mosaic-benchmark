# Consistency protocol for every number in the paper (written 2026-10-14)

Applies to all methods (simple baselines, published deep methods, ours) and all datasets.

## Accuracy runs (any hardware)
1. Same data files (`data/raw/bench_v192`, MOGONET release), same fixed folds (`artifacts/bench_v193/folds/*.json`).
2. Same preprocessing order inside each outer training part: median fill and top-20,000-variance prefilter per omic,
   then supervised selection inside the inner CV, then scaling with training statistics.
3. Same tuning budget: 20 settings per method, chosen by inner stratified 3-fold CV (macro-F1) on the training part.
   Deep methods: early stopping on an inner validation split (20% of the training part), never on the test fold.
4. Same metrics computed by the same function: accuracy, macro-F1, weighted F1, AUC (2 classes); mean and SE over 25 folds.
5. Every library version and the hardware are written to `environment.json` next to each result.
6. If a setting changes (device, solver, code fix), every dataset already run with the old setting is rerun.
   Example: XGBoost moved to GPU on 2026-10-14, so the finished CPU run of ROSMAP was kept aside
   (`rosmap_cpu_xgb`) and ROSMAP was rerun on GPU.

## Runtime (separate controlled run, the only source of runtime numbers in the paper)
The accuracy runs share a busy server (about 330 users, load near 20 on 20 cores), so their timings are not reported.
Runtimes come from one dedicated run:
1. One exclusive ARC node (`--exclusive`), the same node type for every method; CPU methods with a fixed 8 threads,
   GPU methods on the same single card type; nothing else running.
2. Measured per method on the same 5 outer folds of each development set: (a) one training run at the chosen settings,
   (b) prediction time per 100 test patients, (c) total tuning time with the 20-setting budget.
3. Reported as mean and SE over the 5 folds, with the node type, card type, thread count and library versions in the table caption.
4. Each method is timed twice; the run with a warm cache is used, and the cold run is noted if very different.

## Published deep baselines: exactly what was changed from the official code (2026-10-14)
Official model code is used unchanged (`external/mmdynamics`, `external/CMGL`, `external/TabPFN-Wide`, MOGONET in
`data/raw/mogonet_v178/MOGONET`). Only the data loading, the fold handling and the epoch choice are ours.
Environment: `venvs/bench193` (torch 2.5.1, torch_geometric 2.8.1, tabpfn 9.0.0, tabpfnwide 0.4.1); the existing `axiom` env is untouched.
Common: our folds; prefilter; ANOVA top-k per omic fit on training rows; min-max with training statistics (CMGL standardises itself);
settings and epochs chosen on an inner 20% validation split of the outer training part; final refit on all of the outer training part
(CMGL excepted, below); the outer test fold is used once.
| Method | Settings searched (max 20) | Epochs | Notes |
|---|---|---|---|
| MMDynamics | lr {1e-4, 3e-4, 1e-3} x hidden {256, 500, 1000} x dropout {0.3, 0.5} x features {500, 1000, 2000}, 20 of 54 drawn at random | up to 1500, checkpoint chosen every 50 on validation | official loss, StepLR 500 / 0.2, weight decay 1e-4; official runs 1000 to 2500 epochs |
| MOGONET | edges per node {2, 5, 10} x features {500, 1000, 2000} (9 settings); GCN widths as the official code sets per dataset (ROSMAP 200-200-100, others 400-400-200) | 300 pretrain + up to 700 joint, chosen on validation | official: 500 + 2500. Official inverted class weights are kept as released. |
| CMGL | none beyond its own k-nearest-neighbour search {7, 11, 15, 19, 23} on its validation split; 1000 features per omic | its own early stopping (patience 50, up to 500) | trained on 80% of the outer training part, validated on the other 20%, not refit on all of it |
| TabPFN-Wide | none (in-context) | none | wide-v2-5k weights, all 3 x 20,000 prefiltered features, no selection |
Not run on the test fold: no method sees outer-test labels for any choice. Runtime numbers still come only from the controlled run.
