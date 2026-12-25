# Freeze 1 of v225: pilot (code, data, tasks, rules)

Date: 2026-12-03. Plan: docs/PREREG_v225.md (commit a3d2b53). Step 0: docs/STEP0_v225.md (commit e090929). Ledger row E73.
Written before any pilot statistic exists. After this file no rule below changes (plan section 10: no rescue after Freeze 2, and the pilot rules are fixed here).

## 1. Rules fixed here that the plan left open (confirmed by the lead on 2026-12-03)

1. Labels come from the release's own BCM mutation, gistic copy-number and clinical tables. Reason: the old sample ids of breast, colon, ovary and lung adenocarcinoma (for example 01BR001) do not join cleanly with cBioPortal. Check only: six driver labels agree with cBioPortal in 94 to 99 percent of patients (docs/STEP0_v225.md section 9).
2. Rule 4 cap: first passing tasks in a label-free order. The order is the candidate order of plan sections 4.1 and 4.2 (as in the COHORT table of scripts/labels_v225.py). Never a model score. Tasks dropped by the cap: z_luad_nodal, z_lusc_nodal, z_paad_nodal.
3. Layers: the BCM pipeline set (RNA, proteome, phosphoproteome) of the PDC pan-cancer release. Folds: RepeatedStratifiedKFold 5 x 5, seed 2026, per task.
4. NC1 permutation: one permutation per task of the patient rows of the proteome and the phosphoproteome (the same permutation for both), seed 2026 plus the task index in docs/v225/tasklist_v225.json, drawn before the fold split. mRNA and labels keep their rows.
5. Row details not fixed by the plan: ENET uses random_state 2026 (the saga solver is random). LE3 is the mean of the three head probabilities. late_stack, ENET, L2C and XGB are as in scripts/run_simple_baselines_v193.py (20 settings, inner 3-fold, macro-F1). INT picks the row with the best inner score inside each outer fold (ties: first in the order LE3, late_stack, ENET, L2C, XGB). INT_M the same in the order MRNA, ENET_M, L2C_M, XGB_M. The inner score of LE3 and late_stack is the macro-F1 of the inner out-of-fold probabilities.
6. XGB rows run on cuda (falcon A30), all other rows on CPU. The same device for a real row and its shuffled twin.
7. Pilot P1 fits MRNA, ENET_M, L2C_M, XGB_M (real layers) and LE3, late_stack, ENET, L2C, XGB with the proteome and phosphoproteome shuffled (NC1), repeats 0 and 1, all 48 tasks. No fused row with real layers is fitted on a real label.
8. K1 numbers. y_A = log(s_MRNA / s_LE3_shuf), y_B = log(s_INT_M / s_INT_shuf) per task (s = pooled macro-F1 of one repeat, mean over repeats 0 and 1, zero set to 0.01). Task SD = pooled within-cohort SD of y. Cohort SD = square root of max(0, variance of cohort means minus within variance times the mean of 1 over the cohort task counts). Power of the low-side test (H0: ratio at or below 0.95) at a true ratio of 1.0, by 20,000 simulations with the real task counts per cohort, CR2 standard error and t with cohorts minus 1 df (v225_lib.power_low_side, same form as scripts/power_v222.py). K1 fires if power is below 0.70 for pair A or for pair B. The power at twice the cohort SD is reported next to it and is not a rule.
9. K2 numbers. Planted labels (docs/PREREG_v225.md 7.2): 210 labels (10 cohorts, u in 0, 0.25, 0.5, 0.75, kinds dense and sparse with u = 0 only once, 3 draws), seeds 2026 plus the running index of fit_v225.planted_specs, hashes in docs/v225/planted_hashes_v225.json. Rows MRNA, LE3, INT_M and INT with real layers, repeat 0. Detected means INT_M / INT below 0.95. G1: share detected at u = 0 is at most 0.20 (30 labels). G2: share detected at u = 0.5 dense is at least 0.80 (30 labels). K2 fires if G1 or G2 fails.
10. K4: shuffled labels, one per cohort (the first task of the cohort in the task list, labels permuted with seed 2026 plus the cohort index), repeat 0, rows MRNA, ENET_M, L2C_M, XGB_M, LE3, late_stack, ENET, L2C, XGB, INT_M, INT. The mean pooled macro-F1 over the cohorts must lie in 0.45 to 0.55 for every row. K4 fires if one row lies outside.
11. K0 and K6 were checked once in step 0 (no fire). K3 dropped no cohort. K5: CPU 400 node-hours, GPU 130 hours.
12. Verdict: GO only if none of K0, K1, K2, K4, K6 fires. Else KILL. Applied once.

## 2. Code hashes (sha256)

| File | sha256 |
|---|---|
| scripts/v225_lib.py | e227072e4e025003fdceb5fdbc1974c0192e7993054620648377f0841d3b0f8b |
| scripts/fit_v225.py | b07de7020b4142048fd187aeb062b5766cdbd7ba6429781cee5ebb1000a5f5ce |
| scripts/score_pilot_v225.py | b3c6f06eae67fd144c938f1f38a521ec7b326672e7a1e1513ad6bac2a641733d |
| scripts/test_v225.py | ad9eb79c4dad5652fa57f3bfa9bdf1a403570232d93883258d25217a929173c0 |
| scripts/labels_v225.py | 4772c8fb94d234e2aeafc99d1d60fe90694dc3ed1a71c6c62eb589bae424accc |
| scripts/plex_table_v225.py | 7e3ec934eb5fac83d406fe4dc4e32257f7a96ef79342ba8122a8b7b8a831876c |
| scripts/plexleak_v225.py | 9f88518915d6bf9f9b0a5b30144b38fefef0015d6002c131086ade0567c2745b |
| scripts/build_cache_v225.py | db3a20f0899b0afebba7b5637e0fc3a27dfb310d9ed486523ee0b0ff65970b08 |
| scripts/freeze_v225.py | d64a66fc99c485a7c0192ed2e77fc4f25130f45f1f527d3b3551026aba1d0182 |
| scripts/time_v225.py | 642f24c8b6dfdca58a377d0645ba3fd79f3e55dc7654c301e966036d34fe63a5 |
| scripts/dl_pdc_v225.sh | cf25019054b50a57d8fd1ffdfd6ec3ace2dfd76d3b1d298ba1168edcad107a0a |

Unit tests: 11 tests in scripts/test_v225.py (test rows do not change the fit, LE3 without protein heads equals MRNA, missing-value rule on training rows only, shuffle seeded and mRNA kept, shuffled labels give chance, planted label properties, zero score set to 0.01, INT pick, TOST equals the v222 function, variance parts and power, folds equal the plan folds). All pass.

## 3. Data hashes

- Raw files: docs/v225/SHA256SUMS_v225.txt (b3c0f08c9f582efb0c29ead7560d47634460479432d9cd58ab3087589105519a).
- Per-cohort cache files (patients x features): data/processed/v225/SHA256SUMS:
  917c7b5559be086de5a718c58ac72ef5db40501725bfb393034213b47a84e86d  luad.npz
  799cfa70cdde6a5962f5418af499d44cd732f9340a35bdb3f7d61fe62019688b  lusc.npz
  a657b7ffa7e689d0de81fe3aa87288bf6203c93ca27af716b613000028d4fcc0  kirc.npz
  16aed3a43c956eb9eb4f20ad1dda979f989b8b7c20283e6ce35beb804e69421f  gbm.npz
  5757edcf50283c1a787ffa2486b76219fd9e0d474f1cf1d8a3d784e6e3bd8224  ucec.npz
  0cd50c6c9853e7af3593c9fb9fab1eeafdbfd68677a792d9180d679bfed0d742  hnsc.npz
  64bbb3f06aba2483965099f11d3a7f6c445c62fd72ddf8c728d359e6a7c2ea49  paad.npz
  42a679167dd772ba468c49b05a982438f675ed343d3718ef40977a2056503a54  brca.npz
  5b2538c32f8eb52a82a8d1af29cce9adcc93268fe74bbebbd18bc67d42a11bd7  coad.npz
  5d95d3f1fb92a07417d52da45ff108a744649e394faa5d9a1d03433877422038  ov.npz
- Task list: docs/v225/tasklist_v225.json (4088d832ec9e7bb80ff9daff816cf572cd9ca22cc9eac3ebfc01201591b3b002), with one sha256 per label file inside.
- Plex table: docs/v225/plex_table_v225.tsv (62b9923b370d251847e175afbb7c69a615e313f8e17dbb40fd3f697d9365d7fb). Plex check: docs/v225/plexleak_v225.json (30d65651bce43890f276a2d02f01a248baaaa7b94c3e0fdff534543cc315fd24).
- Fold hashes per task (repeats 0 and 1): docs/v225/fold_hashes_v225.json (7ca1599090214c99832d76a6e30f59f7966016f7a5d65a87201a9aad85659b69).
- Planted label hashes: docs/v225/planted_hashes_v225.json (0e4bfec989d1e75540985ca44f20dd289eaf79bd19c7e7a00e9fd4e6ae6a68b1).

## 4. Task list (48 tasks)

| Task | Cohort | Kind | n | Positive / negative |
|---|---|---|---|---|
| z_luad_tp53 | luad | driver | 104 | 60 / 44 |
| z_luad_kras | luad | driver | 104 | 34 / 70 |
| z_luad_egfr | luad | driver | 104 | 37 / 67 |
| z_luad_nkx21amp | luad | driver | 105 | 20 / 85 |
| z_luad_grade | luad | clinical | 104 | 39 / 65 |
| z_luad_stage | luad | clinical | 106 | 20 / 86 |
| z_lusc_sox2amp | lusc | driver | 108 | 40 / 68 |
| z_lusc_kmt2d | lusc | driver | 108 | 25 / 83 |
| z_lusc_pik3caamp | lusc | driver | 108 | 35 / 73 |
| z_lusc_grade | lusc | clinical | 105 | 46 / 59 |
| z_lusc_stage | lusc | clinical | 105 | 22 / 83 |
| z_kirc_vhl | kirc | driver | 103 | 81 / 22 |
| z_kirc_pbrm1 | kirc | driver | 103 | 47 / 56 |
| z_kirc_grade | kirc | clinical | 103 | 48 / 55 |
| z_kirc_stage | kirc | clinical | 103 | 43 / 60 |
| z_gbm_egframp | gbm | driver | 99 | 47 / 52 |
| z_gbm_cdkn2adel | gbm | driver | 99 | 47 / 52 |
| z_gbm_pten | gbm | driver | 99 | 32 / 67 |
| z_gbm_tp53 | gbm | driver | 99 | 32 / 67 |
| z_ucec_pten | ucec | driver | 95 | 75 / 20 |
| z_ucec_tp53 | ucec | driver | 95 | 22 / 73 |
| z_ucec_ctnnb1 | ucec | driver | 95 | 32 / 63 |
| z_ucec_arid1a | ucec | driver | 95 | 47 / 48 |
| z_ucec_pik3ca | ucec | driver | 95 | 48 / 47 |
| z_ucec_kras | ucec | driver | 95 | 32 / 63 |
| z_ucec_grade | ucec | clinical | 94 | 23 / 71 |
| z_hnsc_fat1 | hnsc | driver | 107 | 27 / 80 |
| z_hnsc_notch1 | hnsc | driver | 107 | 28 / 79 |
| z_hnsc_cdkn2a | hnsc | driver | 107 | 28 / 79 |
| z_hnsc_ccnd1amp | hnsc | driver | 108 | 36 / 72 |
| z_hnsc_stage | hnsc | clinical | 108 | 76 / 32 |
| z_hnsc_nodal | hnsc | clinical | 83 | 48 / 35 |
| z_paad_smad4 | paad | driver | 105 | 20 / 85 |
| z_paad_cdkn2a | paad | driver | 105 | 24 / 81 |
| z_paad_grade | paad | clinical | 105 | 27 / 78 |
| z_paad_stage | paad | clinical | 101 | 33 / 68 |
| z_brca_tp53 | brca | driver | 121 | 53 / 68 |
| z_brca_pik3ca | brca | driver | 121 | 41 / 80 |
| z_brca_mycamp | brca | driver | 112 | 21 / 91 |
| z_brca_stage | brca | clinical | 109 | 33 / 76 |
| z_brca_nodal | brca | clinical | 107 | 55 / 52 |
| z_coad_apc | coad | driver | 96 | 73 / 23 |
| z_coad_tp53 | coad | driver | 96 | 64 / 32 |
| z_coad_kras | coad | driver | 96 | 37 / 59 |
| z_coad_pik3ca | coad | driver | 96 | 26 / 70 |
| z_coad_stage | coad | clinical | 96 | 47 / 49 |
| z_coad_nodal | coad | clinical | 96 | 45 / 51 |
| z_ov_mycamp | ov | driver | 78 | 26 / 52 |
