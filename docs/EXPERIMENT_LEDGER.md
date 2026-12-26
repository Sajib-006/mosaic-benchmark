# Experiment ledger (trimmed)

One row for each test in the paper table "Tests with rules fixed before scoring".
Test names and verdicts are those of the paper. Ledger IDs are the entry numbers of the
project ledger. IDs restart for some early stages. Hashes are copied unchanged from the
ledger entries. Plan and freeze commits are listed with dates in `GIT_LOG.txt`.

| Stage | Test | Verdict | Ledger IDs | Result file | Hashes in the ledger entries |
|---|---|---|---|---|---|
| v208 | Frozen ensemble (P3-X) on 11 held-out sets | Failed all three keep rules | none | F_RESULT_v208.md | none |
| v210 | PaD, interpretable model with gene-set priors, 10 sets | Stopped by the safety gate G1 | E01, E02, E03, E04, E05, E06, E07, E08, E09 | PILOT_RESULT_v210.md | none |
| v211 | ARB-LST, anchored residual boosting, 10 sets | Stopped at stage 1 | E01, E02, E03, E04, E05, E06, E07 | SCREEN_RESULT_v211.md | 438c8582f3a74fb0868b46e63e6c97542113fdee59ab1ee91445c65333a2c6c7 |
| v211 | QAGG, Q-aggregation, 10 sets | Stopped by the safety rule (colorectal) | E01, E02, E03, E04, E05, E06, E07 | SCREEN_RESULT_v211.md | 438c8582f3a74fb0868b46e63e6c97542113fdee59ab1ee91445c65333a2c6c7 |
| v211 | EBSEL, empirical Bayes selection, 10 sets | Stopped by the safety rule (colorectal) | E01, E02, E03, E04, E05, E06, E07 | SCREEN_RESULT_v211.md | 438c8582f3a74fb0868b46e63e6c97542113fdee59ab1ee91445c65333a2c6c7 |
| v213 | DFF, driver-first gate, 10 sets | Dropped (rules K0a and K0c) | E10, E11 | PILOT_RESULT_v213_driverfirst.md | none |
| v213 | Three early biology checks (glioma, CPTAC-3 endometrial, MSKCC prostate) | Glioma and endometrial checks passed. Prostate check failed: AUROC 0.90 (bar 0.95), ERG-high group 39.3% (bar 40 to 60%) | none | BIO_FINDINGS_v212.md | none |
| v214 | BRM, biology-routed model choice, 15 tasks | Killed (K2, safety failed on 2 tasks) | none | RESULT_v214_biology_routing.md | none |
| v215 | DoseSplit, copy-number labels, 7 of 10 tasks run | Stopped by the gain rule G1 | E12 | RESULT_v215_new_method.md | none |
| Biology B1 | Six tests (B1a to B1f) | 4 passed (B1a to B1d), 2 failed (B1e near miss, B1f not testable) | E13 | RESULT_bio_v216.md | none |
| Biology B2 | Overlap, Polycomb, prediction of where methylation helps | Polycomb passed, overlap and prediction failed | E15 | RESULT_bio_v216.md | none |
| Biology B3 | Purity and error (B3a), methylation-alone AUC after purity adjustment (B3b) | B3b passed, B3a failed | E14 | RESULT_bio_v216.md | none |
| Biology B4 | Shared errors at boundary tumors | Passed (25 of 29 testable tasks; partly by construction) | E17 | RESULT_bio_v216.md | none |
| Biology B5 | Survival (B5a, B5b) | Both failed | E16 | RESULT_bio_v216.md | none |
| Biology B6 | Silencing index against the gain of late fusion | Failed | E18 | RESULT_bio_v216.md | none |
| v217 | Expanded panel, primary class-shuffle test, 23 tasks | Confirmed, p = 0.00036 | E20, E21, E22, E23, E24, E25, E26 | RESULT_v217_mechanism_panel.md | 2a60820, 457d569 |
| v217 | Secondary readings: original map (p = 0.015, bar 0.01), non-circular methylation share (bar not met), tier A, cancer level, leave-one-cancer-out | Reported as secondary, none changes the verdict | E20, E21, E22, E23, E24, E25, E26 | RESULT_v217_mechanism_panel.md | 2a60820, 457d569 |
| v218 | Noise test and secondary metrics from stored predictions | Held-out winners within noise | E19 | RESULT_stats_v218.md | none |
| v219 | Non-circular epigenetic check | Not testable (1 of 4 tasks needed) | E27, E28, E29, E29b, E30 | RESULT_v219.md | none |
| v219 | Planted-signal simulation | Failed its bar (fault in how the signal was planted) | E31, E32, E32b, E33 | RESULT_v219.md | none |
| v220 | Transfer of the class rule outside TCGA, 10 tasks | Not shown, p = 0.44 | E34, E35, E36, E41, E37, E38, E39, E40 | RESULT_v220_transfer.md | c8d1311cc26812ee53e1e91983fb4391b228cf6c8823c6ae8b87cd8e8e84fa93, b81e4bd |
| v221 | Second planted-signal simulation | Stopped before any fit | E42, E43, E44 | RESULT_v221_A4b.md | 2a5183e |
| v222 | Learning curves, 18 tasks | Not settled | E45, E46, E47, E61 | RESULT_v222_curves.md | none |
| v222 | Missing omics at test time, 63 tasks | Positive control passed | E48, E61 | RESULT_v222_missing.md | none |
| v222 | All-patient training, 10 tasks | Does not help | E49, E61 | RESULT_v222_curves.md | none |
| v222 | DIABLO, 42 tasks | Adds nothing | E59, E60, E61 | RESULT_v222_diablo.md | none |
| v222 | Outside equivalence test, 30 tasks | Equivalent | E51, E52, E53, E54, E55, E56, E57, E58 | RESULT_v222_outside.md | e709cf6b603b1d047904d194c421a242f9690f925f5d2ad4e98393d5c7a36197 |
| v222 | Runtime and memory, 3 tasks | Descriptive, no bar | E50, E61 | RESULT_v222_runtime.md | none |
| v223 | Pilot of a label-level measure of signal beyond gene expression | Stopped by kill rule K1, measure not repeatable, no claim | E64, E65, E66, E67, E68, E69, E70 | RESULT_v223_pilot.md | none |
| v225 | Pilot of a protein layer test in CPTAC cohorts, 48 tasks | Stopped by its rules (K1, K2, K4), main test not run, no claim | E73, E74, E75, E76 | RESULT_v225_pilot.md | 5e06162b8a34ba767161b3d5a6ffc92261207355d8ee9767dd1ec67b9cc29c27 |
| v227 | Pilot of the planted-signal test, 8 labels | Stopped by its rules (K1, K2), design changed before the main test (v228), no claim | E88, E89, E90, E91, E92 | RESULT_v227_pilot.md | c4735d2e957adcbfd0864a7ea5615cb019f5f70f8a2b191b0580ea722e915c68 |
| v228 | Tie on pooled driver labels and smallest detected planted share | Tie at 4,000 patients, all gates passed | E107, E108, E109 | RESULT_v228.md | 931ad4f025f66c89bd6775ee2c552515b9deecfe2c46cb4c85bc3806c225e762 |
