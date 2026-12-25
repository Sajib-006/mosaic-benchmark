# Task list v222 analysis 4 (counts only)

30 tasks in 7 cohorts. Testable under K0 (at least 20 tasks and 6 cohorts): True.

| task | cohort | label | TCGA n | outside n | classes scored (outside counts) |
|---|---|---|---|---|---|
| z_luad_tp53 | cptac3_luad | mut TP53 | 448 | 227 | {'mut': 109, 'wt': 118} |
| z_luad_kras | cptac3_luad | mut KRAS | 448 | 227 | {'mut': 68, 'wt': 159} |
| z_luad_egfr | cptac3_luad | mut EGFR | 448 | 227 | {'mut': 68, 'wt': 159} |
| z_luad_stk11 | cptac3_luad | mut STK11 | 448 | 227 | {'mut': 33, 'wt': 194} |
| z_luad_keap1 | cptac3_luad | mut KEAP1 | 448 | 227 | {'mut': 24, 'wt': 203} |
| z_luad_cdkn2adel | cptac3_luad | del CDKN2A | 448 | 226 | {'del': 34, 'not': 192} |
| z_lusc_cdkn2adel | cptac3_lusc | del CDKN2A | 356 | 107 | {'del': 23, 'not': 84} |
| z_lusc_sox2amp | cptac3_lusc | amp SOX2 | 356 | 107 | {'amp': 30, 'not': 77} |
| z_lusc_kmt2d | cptac3_lusc | mut KMT2D | 346 | 107 | {'mut': 23, 'wt': 84} |
| z_lusc_pik3caamp | cptac3_lusc | amp PIK3CA | 356 | 107 | {'amp': 26, 'not': 81} |
| z_kirc_pbrm1 | cptac3_kirc | mut PBRM1 | 257 | 221 | {'mut': 69, 'wt': 152} |
| z_kirc_setd2 | cptac3_kirc | mut SETD2 | 257 | 221 | {'mut': 28, 'wt': 193} |
| z_kirc_bap1 | cptac3_kirc | mut BAP1 | 257 | 221 | {'mut': 29, 'wt': 192} |
| z_kirc_grade | cptac3_kirc | grade  | 296 | 203 | {'G2': 114, 'G3': 68, 'G4': 21} |
| z_ucec_pten | cptac3_ucec | mut PTEN | 400 | 238 | {'mut': 186, 'wt': 52} |
| z_ucec_tp53 | cptac3_ucec | mut TP53 | 400 | 238 | {'mut': 60, 'wt': 178} |
| z_ucec_ctnnb1 | cptac3_ucec | mut CTNNB1 | 400 | 238 | {'mut': 65, 'wt': 173} |
| z_ucec_arid1a | cptac3_ucec | mut ARID1A | 400 | 238 | {'mut': 128, 'wt': 110} |
| z_ucec_pik3ca | cptac3_ucec | mut PIK3CA | 400 | 238 | {'mut': 101, 'wt': 137} |
| z_ucec_kras | cptac3_ucec | mut KRAS | 400 | 238 | {'mut': 64, 'wt': 174} |
| z_stad_tp53 | cptac3_stad | mut TP53 | 366 | 147 | {'mut': 65, 'wt': 82} |
| z_stad_arid1a | cptac3_stad | mut ARID1A | 366 | 147 | {'mut': 36, 'wt': 111} |
| z_stad_pik3ca | cptac3_stad | mut PIK3CA | 366 | 147 | {'mut': 29, 'wt': 118} |
| z_hnsc_fat1 | cptac3_hnsc | mut FAT1 | 490 | 105 | {'mut': 24, 'wt': 81} |
| z_hnsc_notch1 | cptac3_hnsc | mut NOTCH1 | 490 | 105 | {'mut': 27, 'wt': 78} |
| z_hnsc_cdkn2a | cptac3_hnsc | mut CDKN2A | 490 | 105 | {'mut': 26, 'wt': 79} |
| z_paad_tp53 | cptac3_paad | mut TP53 | 169 | 140 | {'mut': 95, 'wt': 45} |
| z_paad_smad4 | cptac3_paad | mut SMAD4 | 169 | 140 | {'mut': 22, 'wt': 118} |
| z_paad_kras | cptac3_paad | mut KRAS | 169 | 140 | {'mut': 116, 'wt': 24} |
| z_paad_cdkn2a | cptac3_paad | mut CDKN2A | 169 | 140 | {'mut': 29, 'wt': 111} |

Per cohort: cptac3_hnsc 3, cptac3_kirc 4, cptac3_luad 6, cptac3_lusc 4, cptac3_paad 4, cptac3_stad 3, cptac3_ucec 6

## Candidates that did not enter and why

- z_luad_nkx21amp: cohort already has 6 tasks
- z_lusc_nfe2l2: outside rule failed: classes kept ['wt'], outside counts {'wt': 98, 'mut': 9}
- z_lusc_tp53: outside rule failed: classes kept ['mut'], outside counts {'mut': 99, 'wt': 8}
- z_kirc_kdm5c: TCGA rule failed (n 242, k 1, dropped {'mut': 15})
- z_kirc_cdkn2adel: TCGA rule failed (n 297, k 1, dropped {'del': 9})
- cptac3_gbm: cohort dropped: TCGA complete case 0 < 150
- cptac3_skcm: cohort dropped: TCGA complete case 71 < 150
- cptac3_laml: cohort dropped: TCGA complete case 0 < 150
- z_stad_cdh1: outside rule failed: classes kept ['wt'], outside counts {'wt': 138, 'mut': 9}
- z_hnsc_tp53: outside rule failed: classes kept ['mut'], outside counts {'mut': 91, 'wt': 14}
- z_hnsc_pik3ca: outside rule failed: classes kept ['wt'], outside counts {'wt': 95, 'mut': 10}
