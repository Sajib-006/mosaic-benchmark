# v217 result: expanded mechanism panel

Verdict: **CONFIRMED (PASS)**. Primary test: mean regret of the mapped row 0.0123, mean over 100,000 class shuffles 0.0366 (the mapped rows have 66 percent lower regret than shuffled classes), one-sided p = 0.00036 (bar 0.01).

Map from the 24 earlier tasks (frozen): driver to ENET, epigenetic to L2C, expression to MRNA. New tasks scored: 23 ({'driver': 10, 'epigenetic': 5, 'expression': 8}).

## 1. Per-task table (mean macro-F1 over folds 0 to 9)

| task | class | cancer | map row | LE | ENET | XGB | MRNA | L2C | best | map regret | circular | tier |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| r_hnsc_cdkn2a | driver | HNSC | ENET | 0.821 | 0.887 | 0.879 | 0.870 | 0.792 | ENET | 0.000 | 0 | A |
| r_hnsc_sox2 | driver | HNSC | ENET | 0.706 | 0.760 | 0.695 | 0.757 | 0.721 | ENET | 0.000 | 0 | A |
| r_blca_ccnd1 | driver | BLCA | ENET | 0.745 | 0.848 | 0.865 | 0.813 | 0.725 | XGB | 0.017 | 0 | A |
| r_prad_myc | driver | PRAD | ENET | 0.679 | 0.658 | 0.586 | 0.685 | 0.683 | MRNA | 0.027 | 0 | A |
| r_cesc_sox2 | driver | CESC | ENET | 0.620 | 0.637 | 0.621 | 0.668 | 0.616 | MRNA | 0.030 | 0 | A |
| r_sarc_cdkn2a | driver | SARC | ENET | 0.711 | 0.800 | 0.689 | 0.741 | 0.703 | ENET | 0.000 | 0 | A |
| r_lgg_cdkn2a | driver | LGG | ENET | 0.844 | 0.849 | 0.834 | 0.856 | 0.820 | MRNA | 0.007 | 0 | A |
| r_esca_cdkn2a | driver | ESCA | ENET | 0.821 | 0.880 | 0.900 | 0.828 | 0.777 | XGB | 0.020 | 0 | A |
| r_sarc_rb1 | driver | SARC | ENET | 0.652 | 0.686 | 0.570 | 0.644 | 0.643 | ENET | 0.000 | 0 | A |
| r_esca_myc | driver | ESCA | ENET | 0.575 | 0.610 | 0.539 | 0.643 | 0.547 | MRNA | 0.034 | 0 | A |
| r_sarc_meth | epigenetic | SARC | L2C | 0.861 | 0.858 | 0.863 | 0.834 | 0.896 | L2C | 0.000 | 1 | A |
| r_luad_meth | epigenetic | LUAD | L2C | 0.695 | 0.827 | 0.790 | 0.576 | 0.849 | L2C | 0.000 | 1 | A |
| r_ucec_meth | epigenetic | UCEC | L2C | 0.743 | 0.759 | 0.795 | 0.649 | 0.799 | L2C | 0.000 | 1 | B |
| r_lihc_mrna | expression | LIHC | MRNA | 0.910 | 0.931 | 0.917 | 0.946 | 0.938 | MRNA | 0.000 | 1 | A |
| r_cesc_hist | expression | CESC | MRNA | 0.896 | 0.884 | 0.893 | 0.891 | 0.875 | LE | 0.005 | 0 | A |
| r_paad_hist | expression | PAAD | MRNA | 0.690 | 0.674 | 0.697 | 0.652 | 0.692 | XGB | 0.045 | 0 | A |
| r_stad_lauren | expression | STAD | MRNA | 0.847 | 0.829 | 0.831 | 0.824 | 0.828 | LE | 0.022 | 0 | B |
| r_brca_lobular | expression | BRCA | MRNA | 0.872 | 0.884 | 0.901 | 0.857 | 0.872 | XGB | 0.044 | 0 | B |
| r_blca_hyper | epigenetic | BLCA | L2C | 0.726 | 0.755 | 0.782 | 0.567 | 0.815 | L2C | 0.000 | 1 | A |
| r_blca_hypo | epigenetic | BLCA | L2C | 0.768 | 0.818 | 0.806 | 0.635 | 0.828 | L2C | 0.000 | 1 | A |
| r_ucec_mrna | expression | UCEC | MRNA | 0.873 | 0.916 | 0.906 | 0.924 | 0.926 | L2C | 0.003 | 1 | B |
| r_ucec_grade | expression | UCEC | MRNA | 0.581 | 0.541 | 0.591 | 0.563 | 0.558 | XGB | 0.028 | 0 | B |
| r_stad_grade | expression | STAD | MRNA | 0.679 | 0.688 | 0.685 | 0.696 | 0.694 | MRNA | 0.000 | 0 | B |

## 2. Per-class summary

| class | row | n | mean regret | share best or within 0.005 | share best |
|---|---|---|---|---|---|
| driver | LE | 10 | 0.058 | 0.000 | 0.000 |
| driver | ENET | 10 | 0.013 | 0.400 | 0.400 |
| driver | XGB | 10 | 0.057 | 0.200 | 0.200 |
| driver | MRNA | 10 | 0.025 | 0.500 | 0.400 |
| driver | L2C | 10 | 0.072 | 0.100 | 0.000 |
| epigenetic | LE | 5 | 0.079 | 0.000 | 0.000 |
| epigenetic | ENET | 5 | 0.034 | 0.000 | 0.000 |
| epigenetic | XGB | 5 | 0.030 | 0.200 | 0.000 |
| epigenetic | MRNA | 5 | 0.185 | 0.000 | 0.000 |
| epigenetic | L2C | 5 | 0.000 | 1.000 | 1.000 |
| expression | LE | 8 | 0.019 | 0.250 | 0.250 |
| expression | ENET | 8 | 0.019 | 0.000 | 0.000 |
| expression | XGB | 8 | 0.010 | 0.500 | 0.375 |
| expression | MRNA | 8 | 0.018 | 0.375 | 0.250 |
| expression | L2C | 8 | 0.015 | 0.250 | 0.125 |

## 3. Secondary endpoints (never change the verdict)

### S6 splits (class-shuffle test, 20,000 shuffles, seed 2026)

| Subset | tasks | mapped regret | mean shuffled | p |
|---|---|---|---|---|
| all (check, 20,000 shuffles) | 23 | 0.0123 | 0.0364 | 0.00040 |
| non-circular | 16 | not computed (too few tasks per class) | | |
| tier A only | 17 | 0.0109 | 0.0326 | 0.00300 |

Cancer level (13 cancers as units, mean regret per cancer under the map, 20,000 shuffles of class labels across tasks): mean 0.0150, p = 0.00500.

Leave-one-cancer-out p (20,000 shuffles each): min 0.00010, max 0.00475 (cancer BLCA).

Share of tasks where the mapped row is best or within 0.005 of best: driver 0.40, epigenetic 1.00, expression 0.38. Mean regret next to the map: mapped 0.0123, always LE 0.0488, best_simple (inner-CV pick) 0.0107, always LE 0.0488, always ENET 0.0199, always XGB 0.0350, always MRNA 0.0573, always L2C 0.0366.

### S3 original v214 map (driver ENET, epigenetic LE, expression MRNA) on v214 15 plus new tasks

Mean regret 0.0247, mean shuffled 0.0356, p = 0.01515 (bar for the word supports: 0.01). On the new tasks alone with the v214 map: see below.

The v214 map on the new tasks alone: mean regret 0.0294, mean shuffled 0.0392, p = 0.10444.

### S4 pooled with the new map (old 9 + v214 15 + new; descriptive, the map was learned on the first 24)

Mean regret 0.0101, mean shuffled 0.0319, p = 0.00001.

### S5 map-free leave-one-task-out

Mean regret of the row picked from the other new tasks of the same class: 0.0094, mean shuffled 0.0289, p = 0.00015 (100,000 shuffles).

### S1 methylation share vs gain (LE / MRNA macro-F1 ratio)

- new non-circular tasks (bar: rho at least 0.5 and p below 0.05): 16 tasks, Spearman rho 0.035, one-sided permutation p 0.4508
- all new tasks (flagged: includes circular): 23 tasks, Spearman rho 0.523, one-sided permutation p 0.0054

### S2 pooled share test (descriptive)

- old + v214 + new: 46 tasks, Spearman rho 0.606, one-sided permutation p 0.0001
- non-circular subset of the pool: 34 tasks, Spearman rho 0.324, one-sided permutation p 0.0318

## 4. Notes

Tasks in the frozen list: 23; scored: 23. Tier B tasks: ['r_ucec_meth', 'r_stad_lauren', 'r_brca_lobular', 'r_ucec_mrna', 'r_ucec_grade', 'r_stad_grade']. Circular tasks: 7.
## 5. Reading (added after the single scoring run; no number was recomputed)

- The primary bar was met on the pre-set frozen test: p = 0.00036 against the bar 0.01, on 23 new tasks, with a map fixed before any new task was built. Mean regret of the mapped row was 0.0123, and 0.0366 under shuffled classes.
- Wording gate (prereg 4.3): the non-circular test could not be run as designed, because all 5 epigenetic tasks are methylation clusters (circular). So the claim must read: the class predicts the winning row, and for epigenetic labels this rests on methylation-defined clusters.
- Where the effect comes from: epigenetic (L2C best on 5 of 5 tasks, regret 0.000 each) is the main part. Driver (ENET best or within 0.005 on 4 of 10) and expression (MRNA on 3 of 8) fit the map only partly; MRNA and XGB win as often as the mapped row. A rule of "inner-CV pick" has similar mean regret (0.0107) to the map (0.0123), so the paper must not say the class rule beats choosing by cross-validation.
- Secondaries (never change the verdict): S3 the original v214 map on v214 plus new tasks p = 0.015 (bar for the word supports 0.01, not met); the v214 map on the new tasks alone p = 0.104. S5 map-free leave-one-task-out p = 0.00015. S1 on the 16 new non-circular tasks: Spearman 0.035, p 0.45, bar 0.5 not met; on all 23 new tasks 0.523 (circular tasks included); pooled over 46 tasks 0.606. Tier A only p = 0.003. Cancer level p = 0.005 (13 cancers). Leave-one-cancer-out p from 0.0001 to 0.0048.
- Limits: 7 of 23 tasks are circular, 6 are tier B (partial omics coverage), and several tasks share patients within a cancer.
