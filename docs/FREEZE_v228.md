# Freeze 1 of v228 (code, data, labels, rules)

Date: 2026-12-22. Plan: docs/PREREG_v228.md. Written before any v228 fit exists. After this file no rule, label, size, row, seed, margin or bar changes. No second pilot, no v229.

## 1. Rules fixed here
1. Everything in docs/PREREG_v228.md sections 3 to 8 is part of this freeze. Key numbers: delta = log(1 / 0.95) = 0.0513. Primary test: pair B (INT_M / INT), 4,000 pooled patients, TOST alpha 0.05, CR2 by cancer type. G1 interval rule only. G2 and K4 and K6 as v227. K3 on the baseline-corrected gain at u = 1.
2. Units: real 255, planted 210, k4 12. The M rows of the 8 pilot labels at sizes 250, 1000, 4000 (draw 0) are read from artifacts/v227/p1.
3. K6 before this freeze: mean R2 -0.033, largest 0.163, fires False (30 labels with u above 0).
4. Descriptive LE check (section 2 of the plan): docs/v228/le_centre_v228.json, sha256 1d82a10b858ec19753540df9df915a0803f97ca01a6d35dc3fc8cf33f7b85033.
5. Tests: scripts/test_v228.py printed ALL PASSED. The fit script refuses without this file, its .hash file, and the hashes of fit_v228.py, fit_v227.py and v227_lib.py inside this file.
6. Scoring: scripts/score_v228.py, once, after every prediction file exists.

## 2. Code hashes (sha256)

| File | sha256 |
|---|---|
| scripts/arc_cpu_v228.slurm | ef2770a5f6f318b1a6223811253c6aaa555bc5d742de998d7b304dbdd44aa54a |
| scripts/arc_prep_v228.slurm | 56d271ca24a259a1b62036e4e9dace298f20b5c212effed81aba5c45020f7177 |
| scripts/arc_xgb_v228.slurm | 73100ffced5d4a66b7bb95c419b01b89b8fbf60eba134b38f7b9ee8ee5bc125d |
| scripts/fit_v227.py | 08a97b2e440c5572f3d5e82684598bfaebab11576b3f04f42f42f7eda1ad9655 |
| scripts/fit_v228.py | f9dc96c9ccb5206c0db13e649fd8af4553528f3bfea9cc7be6d2f921d8c2b2c3 |
| scripts/folds_v228.py | 547cdc1fafd87ebe24e5329b643e58a857ad62b4d2eb3b458bf79d658e6b08a4 |
| scripts/freeze_v228.py | ae15e2c0f74c9bfe0416b0e6a8318ff93889362d0f46b0d700454646f6083d18 |
| scripts/k6_v228.py | ffa777eac62dfa43d05289403ffc6ce7647fadf6e6f3010abe69fabcfac43a3b |
| scripts/le_centre_v228.py | b07b39c7125d6fcbe4ca55c9edb56eff1c116e3ae12160a467a9ccf6bfb48beb |
| scripts/planted_v228.py | e052760524d831fd298b7d5d729b0d19a4a177b2159af1323147d43c2bf609e7 |
| scripts/score_v228.py | 8ccd3621be7783f64900e8eaaa5bcae4fd3769c400a85bba4355a82e52cf1d3d |
| scripts/scorelib_v227.py | 46be20435139f96ec7e1e150fa8bb24cb9f167355582073784dcdf2ccab20cfb |
| scripts/scorelib_v228.py | 8c8d577a54b7aab0152d31152b775f7491ae273ecc2a141678bc97aa7ed41f85 |
| scripts/test_v228.py | 9e3f0ce412c3038eac0b7ce33cd46234b3449b0b208df13a02a9ac5c6e76f813 |
| scripts/v227_lib.py | 9b639603aca9a2e577ed5ad5b43bac1ecc3ad1ba6e4301c6ffac33eb11dbf048 |

## 3. Data hashes
- docs/v228/planted_v228.json: 17055bd95b6a43ce8aee4a0e1ee2d829c9ea1612d2d2d6293affb75007914c64
- docs/v228/fold_hashes_v228.json: 36083f08a9223066c665ac11ef1ef9012b43b6353be0651851c3fb47a89280f4 (smallest class count in any 4,000 subsample 1168, nested True)
- docs/v228/k6_tcga_v228.json: 9182a792e16219a2daa2a189b6f380c578f2ef0ff289675dcfad408dc1fadb8a
- data/processed/v228/planted_tcga.npz: 5c9c8c0257e5b693e190f44f2ff46fcd011a0f4084a9dcf5657de804c79723e8
- v227 data files (unchanged, reused): docs/v227/fold_hashes_v227.json 9938059d00cec2e34daeb389dbf25f33c75501f1b6aa2d254af9f407dba7e26d, docs/v227/tasklist_v227.json 262201e5b0acef08a030c6c953d004107b95b08faa18344e5209a5725ebaca68, data/processed/v227/permutations_v227.npz 3b8277f4a1374625db83964323e824c3b7b6918c26de0ad9574f65f731f6ea2d, docs/v227/SHA256SUMS_v227.txt 5e0aa6b68a900d6341c7cd7b0e84da94d15103a18dd12d7ce4e3e30977020ae8
- docs/PREREG_v228.md: a4e52026bbb6cb911c886f87c2aa8216aaa50784434019e5e8d0d4827125a900

## 4. Planted labels (42)

| Label | u | Layer | Kind | Draw | Seed | y hash |
|---|---|---|---|---|---|---|
| pooled__all__meth_u0125_dense_d0 | 0.125 | meth | dense | 0 | 10027 | 6ec7ea429121016d |
| pooled__all__meth_u0125_sparse_d0 | 0.125 | meth | sparse | 0 | 10028 | 770fcbac9b68a79c |
| pooled__all__meth_u0250_dense_d0 | 0.25 | meth | dense | 0 | 10029 | 5dc18c161f8c6b69 |
| pooled__all__meth_u0250_sparse_d0 | 0.25 | meth | sparse | 0 | 10030 | 5f493ec5ed153c4f |
| pooled__all__meth_u0375_dense_d0 | 0.375 | meth | dense | 0 | 10031 | 62070f0b14f6cdab |
| pooled__all__meth_u0375_sparse_d0 | 0.375 | meth | sparse | 0 | 10032 | d5f3adb6e97c451d |
| pooled__all__meth_u0500_dense_d0 | 0.5 | meth | dense | 0 | 10033 | 7c4c3612a6cfe5c3 |
| pooled__all__meth_u0500_sparse_d0 | 0.5 | meth | sparse | 0 | 10034 | 98846144842fb7fd |
| pooled__all__meth_u1000_dense_d0 | 1.0 | meth | dense | 0 | 10035 | ce5bd2056526d2d6 |
| pooled__all__meth_u1000_sparse_d0 | 1.0 | meth | sparse | 0 | 10036 | dc8ca32627f6649d |
| pooled__all__mirna_u0125_dense_d0 | 0.125 | mirna | dense | 0 | 10037 | d19b96d32e9b2846 |
| pooled__all__mirna_u0125_sparse_d0 | 0.125 | mirna | sparse | 0 | 10038 | 4af711f48315e31d |
| pooled__all__mirna_u0250_dense_d0 | 0.25 | mirna | dense | 0 | 10039 | 29656a1f1c2f98ef |
| pooled__all__mirna_u0250_sparse_d0 | 0.25 | mirna | sparse | 0 | 10040 | 0abcdf6419b83940 |
| pooled__all__mirna_u0375_dense_d0 | 0.375 | mirna | dense | 0 | 10041 | 66aaa1ef0d4e2e8f |
| pooled__all__mirna_u0375_sparse_d0 | 0.375 | mirna | sparse | 0 | 10042 | 1a68f69b70d2f6b9 |
| pooled__all__mirna_u0500_dense_d0 | 0.5 | mirna | dense | 0 | 10043 | 6a92063ed708848e |
| pooled__all__mirna_u0500_sparse_d0 | 0.5 | mirna | sparse | 0 | 10044 | fe0da0be4364273c |
| pooled__all__mirna_u1000_dense_d0 | 1.0 | mirna | dense | 0 | 10045 | 8f828da1ac4406df |
| pooled__all__mirna_u1000_sparse_d0 | 1.0 | mirna | sparse | 0 | 10046 | c26bb7b6a18ed110 |
| pooled__all__rppa_u0125_dense_d0 | 0.125 | rppa | dense | 0 | 10047 | 03b5a6aa61488c7c |
| pooled__all__rppa_u0125_sparse_d0 | 0.125 | rppa | sparse | 0 | 10048 | 9caf27198f387807 |
| pooled__all__rppa_u0250_dense_d0 | 0.25 | rppa | dense | 0 | 10049 | 18ff1a72d4bd35ff |
| pooled__all__rppa_u0250_sparse_d0 | 0.25 | rppa | sparse | 0 | 10050 | 8b5d3230cc1712af |
| pooled__all__rppa_u0375_dense_d0 | 0.375 | rppa | dense | 0 | 10051 | 458fd591aa44a72a |
| pooled__all__rppa_u0375_sparse_d0 | 0.375 | rppa | sparse | 0 | 10052 | 1f5f54dea189be46 |
| pooled__all__rppa_u0500_dense_d0 | 0.5 | rppa | dense | 0 | 10053 | c1ffd574eabd70c2 |
| pooled__all__rppa_u0500_sparse_d0 | 0.5 | rppa | sparse | 0 | 10054 | 5862ed4820850446 |
| pooled__all__rppa_u1000_dense_d0 | 1.0 | rppa | dense | 0 | 10055 | e9b7f9a455486302 |
| pooled__all__rppa_u1000_sparse_d0 | 1.0 | rppa | sparse | 0 | 10056 | c96b9d4b6c7d377b |
| pooled__all__meth_u0000_dense_d0 | 0.0 | meth | dense | 0 | 10057 | b9a91062c31a5f6f |
| pooled__all__meth_u0000_dense_d1 | 0.0 | meth | dense | 1 | 10058 | ed2acddf9b1d43db |
| pooled__all__meth_u0000_sparse_d0 | 0.0 | meth | sparse | 0 | 10059 | c4ec15aad46be336 |
| pooled__all__meth_u0000_sparse_d1 | 0.0 | meth | sparse | 1 | 10060 | 312c487d89224bc0 |
| pooled__all__mirna_u0000_dense_d0 | 0.0 | mirna | dense | 0 | 10061 | ec97fec467575b36 |
| pooled__all__mirna_u0000_dense_d1 | 0.0 | mirna | dense | 1 | 10062 | d117a012b3ccb1eb |
| pooled__all__mirna_u0000_sparse_d0 | 0.0 | mirna | sparse | 0 | 10063 | 25e7a7051c0feb99 |
| pooled__all__mirna_u0000_sparse_d1 | 0.0 | mirna | sparse | 1 | 10064 | 03d3ad79706d2223 |
| pooled__all__rppa_u0000_dense_d0 | 0.0 | rppa | dense | 0 | 10065 | 2d00edabdc1ebbeb |
| pooled__all__rppa_u0000_dense_d1 | 0.0 | rppa | dense | 1 | 10066 | 3cbe9098158d00eb |
| pooled__all__rppa_u0000_sparse_d0 | 0.0 | rppa | sparse | 0 | 10067 | a47a67a91a882854 |
| pooled__all__rppa_u0000_sparse_d1 | 0.0 | rppa | sparse | 1 | 10068 | dd1466e78bc354fc |
