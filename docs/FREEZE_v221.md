# FREEZE v221 A4b code (commit C1)

Written 2026-11-18. This file pins the code before the real calibration job, before any gate runs on real data and before any row is fit. Plan: docs/PREREG_v221_A4b.md with Amendment A1 (A1.1 to A1.6), committed together with this file. The plant file and gate file are pinned later in docs/FREEZE_v221_A4.md (C2), only if the gates and controls pass under A1.6.

## Files
- scripts/spike_v221.py: rank-shift plant (section 4 with A1.2 frozen cells), pools (changes 5 to 8), calibration, gate runner, null identity check, build() with guards.
- scripts/gates_v221.py: G1 (unchanged), G2 (A1 matched null, descriptive only under A1.5), G3 (task-level gate, twin limits under A1.5 and A1.6), G4 (unchanged), G5 (reported).
- scripts/score_spike_v221.py: --readability and --score (sections 6 and 8).
- scripts/arc_spike_v221.slurm: as v219 with sb_ names and logs/v221_* logs.
- scripts/bench_data_v193.py: one new branch `sb_` before the `s_` branch; nothing else changed.
- tests/test_spike_v221.py: T1 to T14 on a fake parent.

## Choices made while writing the code (no plan setting changed)
1. Driver neighbours keep the v219 definition (5 nearest positioned columns). A driver gene enters the pool only if the gene and all 5 neighbours are visible (change 5 covers every planted column) and the gene's floor share is at most 0.02.
2. Floor share (changes 7, 8) = share of cells equal to the column min or exactly 0 (the cells frozen under A1.2).
3. Epigenetic pool: the beta below 0.2 rule uses the mean of the visible promoter probes (the probes the oracle uses). The gene's mRNA column must be visible with floor share at most 0.50 (the echo is planted there). K1 counts the final pool; the count of genes with 3 visible probes at any beta is also stored.
4. Out of fold = predictions pooled over the test parts of folds 0 to 4, one AUC. Tree and probe AUCs are not folded; indicator and rank AUCs are folded. NaN cells are filled with the fold's training median before a tree or probe is fit.
5. G1 reference R = max folded AUC over the 200 reference features where the indicator is not constant; 0.5 if none.
6. G4 is checked per omic, with tolerance max(2, 2 percent of that omic's planted features).
7. G3 twin limits are computed per task group (cohort x mechanism x replicate), because the group fixes the columns; the twins are the 50 random class draws of the cohort. Null tasks use their 200 random columns. The L2 side reads "XGB AUC minus L2 AUC" against the twins' maximum of the same difference + 0.02.
8. G2 is computed for every planted task and every null task (descriptive). It is not computed for the v219 positive-control tasks, where only G1 and G3 count.
9. The negative control uses 200 random mRNA columns with SD above 1e-6 (seed 2026 + 1000 + 10 x cohort index + replicate).
10. The null identity check compares the class-1 ids, the y hash in the v219 plant file, the fold hash, and the test patients of folds 0 to 4 stored in the v219 pred files.

## Hashes (sha256)
- scripts/spike_v221.py 79205675f6c97ef5456205646359c7885de9d16bacebfdba10d773ae7db1611c
- scripts/gates_v221.py c96f2c91457fa6db5b9cb0ad14c20cdf5ab82d2f105b499c6658505ff36e25c3
- scripts/score_spike_v221.py ff86e5daf2cd041713a84a9aebb8c7d4a329a3f041dfcf63a7e6496811257558
- scripts/arc_spike_v221.slurm 382bea87e80c39352eb9c279565e5bb9a95dd438d91829f2a12f1eb33a8df6f9
- scripts/bench_data_v193.py 2798f56e0d9f2817dc566943cf73a1010cbf3ce656b2407d669fde60286263b3
- tests/test_spike_v221.py e4f0f3310d48ed50dea5abf2257695490eb9554259f57120b93852372f512eb9
- scripts/bench_data_v193.py: the ARC copy differs only in the ROOT path line (as v219); the sb_ branch is added there at submit time.

## Checks on the fake parent before this commit (Deepmed2, 2026-11-18)
- Unit tests T1 to T14: 16 passed (logs/v221_unit_tests.log, 1 h 15 min).
- Fake gate run under A1.6 (logs/v221_fake_gates_A16.log, hnsc only, n 200): all 36 clean tasks pass G1, G3 and G4. All 3 null tasks pass G3
  (largest: s_hnsc_null_000_1, XGB minus L2 0.119 against a limit of 0.146). The positive control flags 12 of 12 v219 tasks.
- Earlier fake runs that led to A1.4 to A1.6 are kept: logs/v221_fake_gates.log (old G2), logs/v221_fake_gates_A1.json (A1.1), logs/v221_fake_gates_A15.log (20 twins).
- Label-free real-data check: PRAD (r_prad_myc) has 2,912 mRNA columns with exact zeros and a negative minimum; A1.2 freezes those zeros.
