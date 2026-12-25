# FREEZE v219 A4 (spike-in plants)

Frozen at commit C4, 2026-11-14, before any A4 row is fit. Plan: docs/PREREG_v219.md section 2. Pass bar, grid, rows, folds and map as in PREREG_v219 2.1 (from PREREG_v217 5.5).

## Plant file
- artifacts/spike_v219/plant_spec.json (copy in docs/mech_v219/plant_spec_v219.json), sha256 667ce7719aedf3782d42ac3f5375a9d6d7d246c704df7b3638863de04f44c848
- Made by the CPU calibration job 8698884 (failed, wrong column type) and then 8702141 (tinkercliffs normal_q, 2 min 42 s), log docs/mech_v219/calibrate_v219.log.
- 117 tasks (108 planted + 9 null), 36 groups (cohort x mechanism x replicate). All 117 oracle AUCs are within 0.005 of target (bisection to 0.0005). All 117 unit tests pass: the plant is rebuilt on a copy and gives the same oracle AUC and label hash; null classes give mean random-gene AUC 0.48 to 0.51.
- Driver strengths (delta in SD units) come out near the normal-shift values 0.74, 1.19, 1.81, 2.66. No echo drop m is negative.

## Clarifications made while building (no setting changed)
1. The mRNA columns of the parent sets are HGNC symbols. Positions come straight from the frozen gene_table() (BioMart sha256 4120b842...d9444, verified on ARC). A first draft linked Entrez ids by mistake; that job failed in 12 s with an empty gene pool and was fixed before any plant was drawn.
2. Promoter probes: the `promoter` flag of data/raw/pad_v210/cpg_gene_map.tsv.gz (sha256 ba5359f0...fea) joined to genes by symbol.
3. Genes for the program plant must have mRNA SD above 1e-6 (not in the plan text; avoids a plant that cannot move).
4. Driver pool: middle 50 percent of median and of SD over all mRNA columns, positioned, 5th nearest neighbour within 2 Mb (as the plan). The echo drop m is bisected on the mRNA-only oracle using the unplanted mean and SD as the z reference.
5. The BioMart archive release is not written in any v215 file we found. The hash pins the file.
6. A null task is the parent with random classes only.

## Hashes (sha256)
- scripts/spike_v219.py c20e7fa13272acbd585ba5114f733bdd36357b74e1f7328fc498be9185786d46
- scripts/bench_data_v193.py (with the s_* and n_* branches; the ARC copy differs only in the ROOT path line) efffc5ada35672337c7dbab21395c0d28d000cf52b0a85b5f8787587cfdd9534
- scripts/score_spike_v219.py a89ceca64e07f790e8704cdcf8933407386f6fa267aebbb7b78186cd10f1ffe3
- scripts/arc_spike_v219.slurm 8fe839f34d3cc7b606d6771df0577f9b2ff25aaec31ce27c36a7fa3390c00ea1
- tests/test_spike_v219.py e53de1c3c74fd0a6b71de16499ece10455b2b72d5a48c7458b4473f6c1189439

## No rescue after this commit
No change of plants, strengths, seeds, rows, folds, device or bar. Crash fixes that change no setting are allowed and are logged with their commit.
