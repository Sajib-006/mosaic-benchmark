# FREEZE v219 (Part 1 and A4 rules)

Frozen at commit C1, 2026-11-14, before any set is built and before A4 calibration. The plan is docs/PREREG_v219.md (with the lead review section).

## Rules frozen
- Kept list: one task, n_hnsc_nsd1f (HNSC NSD1, 228 patients, mut 32, wt 196). SETD2 not marked. HPV and BRAF not added.
- Part 1 verdict: NOT TESTABLE (1 task, minimum 4). NSD1 is a descriptive single-task check (no p value, no pass or fail, never pooled).
- Primary rule for any later round: PREREG_v219 section 1.6.
- Rows, folds 0 to 9, seed 2026, macro-F1, regret, device cuda on falcon A30: as v217.
- A4 rules: PREREG_v219 sections 2.1 to 2.5. A4 plants and seeds are frozen later at C4 (docs/FREEZE_v219_A4.md).

## Hashes (sha256)
- scripts/check_labels_v219.py 6da780d4c81fd3b5f2534d66d7f03a970972a789eeefb1220eb1939593202412
- scripts/power_v219.py ca56be38edd738fcdf282845be9e3d3cabae016d3a132492f2fe7b89a61ea4b6
- docs/mech_v219/label_check_v219.json 3b565c9ef6ebf3be22088918b0a15fd53cea12dfceafa729b9d709a0bb8cee9d
- docs/mech_v219/overlap_v219.json 199b5239d16bddac7374d803fcac50b51a9335bbcc3477899c8cc2c45b504783
- artifacts/bench_v219/nsd1_fresh_labels.csv e3220dc3f9e88fb9cca416b9240bc14a3f3649edc712bf302500e482df38a648
- artifacts/bench_v219/have3_ids.csv f92fa36c02b3ea6bfe2b86382efbfb805638d24726d83fbfe94cb92249c384b0
- data/raw/dose_v215/biomart_grch37_genes.tsv 4120b842d0a409348873f2e4efa4b25cd58d2ae22df119145774df08a17d9444
- data/raw/dose_v215/cytoBand.txt.gz f9b82309b2bca1eb9d91a5cb2c6aa0528351158e6e20b51d82cca36d01735cba
- scripts/dosesplit_lib_v215.py f8f9f511081df37682702ce09fa1e433b9f10837748cb2da4a58fd8489b313bf
- scripts/bench_data_v193.py (before the A4 loader branch) 7e6aac7cd9ee0fc38a17ba852c73da169bb4d17b0285ebafea827acc8c7d711c
- scripts/build_mech_v217.py 9d92391e71d45fce6ab6e81405f1217541d37d72d969e317dc72d9776b4184c2
- scripts/run_simple_baselines_v193.py 8871eee7973cecfb3f064938dd73d1c5cb8768c61afb896ef0dd0f7fa2123baf
- scripts/pilot_harness_v204.py 88d48953930f52aee85ffff933faa0e90bd547e5e13813d105fd338e1e6486ef
- scripts/pad_features_v210.py b1045ed57447c81cfdf34904bf9670332efce911f1f54101d4cdcfec73c23106
- scripts/arc_mech_v217.slurm b6c0d298977afb524640b8048519356548f1a7549120565f24e05fd56350370a
- docs/mech_v217/class_map_v217.json 0c4cf171300af6e6fcde399e4dc88b396ccf98fdf7721c86163e74aae528d0d0
- docs/PREREG_v219.md: the version in commit C1 (a file cannot hold its own hash)

## Ledger
E27 (label-only check and this freeze).
