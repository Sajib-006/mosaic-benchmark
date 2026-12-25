# v214 result: biology-routed model choice (BRM) on the 15-task mechanism panel

One scoring run of `scripts/brm_score_v214.py` with the rules frozen in `docs/PLAN_v214_biology_routing.md` section 4. No route, task or threshold was changed after scoring.

## 1. Main rule (BRM), 15 tasks

Verdict: **KILL**. B3 class-shuffle test (10,000 shuffles, seed 2026): BRM mean regret 0.0174, mean over shuffles 0.0287, p = 0.0271, rule met: True.

| Item | Value |
|---|---|
| Mean regret (BRM / LE / ENET / XGB / MRNA / L2C) | 0.0174 / 0.0245 / 0.0168 / 0.0217 / 0.0448 / 0.0169 |
| B1 mean regret below every fixed row and at least 0.005 below LE | False |
| B2 BRM minus LE on the 10 non-LE tasks: wins / losses / ties | 5 / 5 / 0, sign test p = 0.6230, Wilcoxon p = 0.2783, rule met: False |
| Wins / losses vs best fixed row (ENET) | 3 / 5 |
| B4 safety: max BRM regret 0.077 (limit 0.050), worst BRM minus LE -0.022 (limit -0.030) | False; violations ['m_lihc_meth', 'm_hnsc_meth'] |
| Tasks with BRM regret at most 0.010 | 8 of 15 |
| Routed row within 0.005 of the best class-mean row, by class | {'driver': True, 'epigenetic': False, 'expression': False} |
| Kill K1 / K2 / K3 | False / True / False |

## 2. Variant BRM-b (pathology labels to LE), secondary, never counts for pass or kill

Verdict: **KILL**. 

| Item | Value |
|---|---|
| Mean regret (BRM / LE / ENET / XGB / MRNA / L2C) | 0.0160 / 0.0245 / 0.0168 / 0.0217 / 0.0448 / 0.0169 |
| B1 mean regret below every fixed row and at least 0.005 below LE | True |
| B2 BRM minus LE on the 6 non-LE tasks: wins / losses / ties | 4 / 2 / 0, sign test p = 0.3438, Wilcoxon p = 0.1562, rule met: False |
| Wins / losses vs best fixed row (ENET) | 4 / 5 |
| B4 safety: max BRM regret 0.077 (limit 0.050), worst BRM minus LE -0.009 (limit -0.030) | False; violations ['m_lihc_meth', 'm_hnsc_meth'] |
| Tasks with BRM regret at most 0.010 | 8 of 15 |
| Routed row within 0.005 of the best class-mean row, by class | {'driver': True, 'epigenetic': False, 'expression': False} |
| Kill K1 / K2 / K3 | False / True / False |

## 3. Per-task table (mean macro-F1 over folds 0 to 9)

| task | class | route | LE | ENET | XGB | MRNA | L2C | svm_rbf | late_stack | best_simple | best | BRM regret | circular |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| m_hnsc_ccnd1 | driver | ENET | 0.867 | 0.927 | 0.942 | 0.904 | 0.886 | 0.873 | 0.918 | 0.939 | XGB | 0.015 | 0 |
| m_blca_cdkn2a | driver | ENET | 0.859 | 0.918 | 0.923 | 0.874 | 0.861 | 0.858 | 0.877 | 0.925 | XGB | 0.005 | 0 |
| m_prad_pten | driver | ENET | 0.838 | 0.858 | 0.861 | 0.852 | 0.811 | 0.782 | 0.857 | 0.860 | XGB | 0.003 | 0 |
| m_lihc_myc | driver | ENET | 0.624 | 0.614 | 0.554 | 0.626 | 0.642 | 0.579 | 0.604 | 0.609 | L2C | 0.028 | 0 |
| m_lgg_tert | driver | ENET | 0.942 | 0.949 | 0.949 | 0.927 | 0.944 | 0.946 | 0.946 | 0.946 | ENET | 0.000 | 0 |
| m_lgg_idh | epigenetic | LE | 0.993 | 0.997 | 0.992 | 0.989 | 0.997 | 0.992 | 0.994 | 0.995 | ENET | 0.003 | 0 |
| m_pcpg_meth | epigenetic | LE | 0.879 | 0.898 | 0.877 | 0.836 | 0.896 | 0.888 | 0.892 | 0.889 | ENET | 0.019 | 1 |
| m_thca_meth | epigenetic | LE | 0.852 | 0.836 | 0.845 | 0.795 | 0.853 | 0.839 | 0.882 | 0.857 | L2C | 0.001 | 1 |
| m_lihc_meth | epigenetic | LE | 0.811 | 0.850 | 0.859 | 0.711 | 0.864 | 0.867 | 0.874 | 0.872 | L2C | 0.053 | 1 |
| m_hnsc_meth | epigenetic | LE | 0.819 | 0.845 | 0.869 | 0.699 | 0.896 | 0.884 | 0.869 | 0.878 | L2C | 0.077 | 1 |
| m_blca_pap | expression | MRNA | 0.700 | 0.667 | 0.680 | 0.698 | 0.673 | 0.715 | 0.692 | 0.684 | LE | 0.002 | 0 |
| m_prad_gleason | expression | MRNA | 0.592 | 0.568 | 0.514 | 0.569 | 0.566 | 0.492 | 0.527 | 0.573 | LE | 0.022 | 0 |
| m_kirp_type | expression | MRNA | 0.761 | 0.765 | 0.778 | 0.754 | 0.772 | 0.768 | 0.761 | 0.761 | XGB | 0.024 | 0 |
| m_hnsc_grade | expression | MRNA | 0.514 | 0.484 | 0.458 | 0.524 | 0.516 | 0.460 | 0.488 | 0.504 | MRNA | 0.000 | 0 |
| m_thca_mrna | expression | MRNA | 0.893 | 0.883 | 0.884 | 0.884 | 0.883 | 0.890 | 0.891 | 0.886 | LE | 0.009 | 1 |

## 4. Class table (the main value of the run)

| class | row | n | mean regret | mean gain over LE | share best |
|---|---|---|---|---|---|
| driver | LE | 5 | 0.038 | 0.000 | 0.000 |
| driver | ENET | 5 | 0.010 | 0.027 | 0.200 |
| driver | XGB | 5 | 0.018 | 0.020 | 0.600 |
| driver | MRNA | 5 | 0.027 | 0.010 | 0.000 |
| driver | L2C | 5 | 0.035 | 0.003 | 0.200 |
| epigenetic | LE | 5 | 0.031 | 0.000 | 0.000 |
| epigenetic | ENET | 5 | 0.016 | 0.014 | 0.400 |
| epigenetic | XGB | 5 | 0.013 | 0.017 | 0.000 |
| epigenetic | MRNA | 5 | 0.096 | -0.065 | 0.000 |
| epigenetic | L2C | 5 | 0.000 | 0.030 | 0.600 |
| expression | LE | 5 | 0.005 | 0.000 | 0.600 |
| expression | ENET | 5 | 0.024 | -0.019 | 0.000 |
| expression | XGB | 5 | 0.034 | -0.029 | 0.200 |
| expression | MRNA | 5 | 0.011 | -0.006 | 0.200 |
| expression | L2C | 5 | 0.015 | -0.010 | 0.000 |

## 5. Splits (main rule)

| Subset | tasks | BRM regret | LE regret | ENET | XGB | MRNA | L2C | verdict | B1 | B2 (wins/losses, p) | B4 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| non-circular | 10 | 0.0103 | 0.0218 | 0.0160 | 0.0255 | 0.0193 | 0.0241 | SAFE AND BETTER ON AVERAGE, NOT SIGNIFICANT | True | 5/4 p=0.500 | True |
| without LGG IDH | 14 | 0.0184 | 0.0260 | 0.0180 | 0.0229 | 0.0474 | 0.0180 | KILL | False | 5/5 p=0.623 | False |

Cancer level (mean of BRM minus LE per cancer, 8 units): BLCA +0.028, HNSC +0.023, KIRP -0.008, LGG +0.003, LIHC -0.005, PCPG +0.000, PRAD -0.001, THCA -0.004. Wins 3, losses 3, sign test p = 0.656.

Inside the expression class (mean regret):

| Group | tasks | MRNA | LE | ENET | XGB | L2C |
|---|---|---|---|---|---|---|
| pathology (histology, grade, Gleason) | 4 | 0.0122 | 0.0067 | 0.0273 | 0.0406 | 0.0167 |
| mRNA cluster | 1 | 0.0086 | 0.0000 | 0.0101 | 0.0085 | 0.0099 |

## 6. Reported rows

BRM mean regret 0.0174; best_simple (inner-CV pick among the simple rows) mean regret against the five-row best 0.0090; oracle 0 by definition. best_simple is lower than BRM: inner-CV choice is enough on these tasks and the biology rule is only an explanation.
