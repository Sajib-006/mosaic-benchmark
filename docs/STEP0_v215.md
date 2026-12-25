# v215 Step 0 result (2026-11-05)

Script: scripts/step0_v215.py. Data: v214 copy-number tasks and d_lgg_codel (development only). Numbers: docs/dose_v215/step0_v215.json, log logs/step0_v215.log.
Primary setting fixed before the run: K = 5, c = 1. Gene map: Ensembl GRCh37 (HGNC symbol), arms from UCSC hg19 cytoBand, arm calls from the Taylor 2018 table (GDC).

| Task | label gene AUC | 15-gene bin AUC at the locus (K5, c1) | median arm Spearman (K5, c1) |
|---|---|---|---|
| m_hnsc_ccnd1 | 0.931 | 0.941 | 0.656 |
| m_blca_cdkn2a | 0.961 | 0.812 | 0.712 |
| m_prad_pten | 0.936 | 0.782 | 0.326 |
| m_lihc_myc | 0.766 | 0.844 | 0.658 |
| d_lgg_codel (1p, 19q arm means) | no gene | 1p 0.731, 19q 0.648, sum 0.706 | 0.404 |

- (a) bin AUC at least gene AUC: 2 of 4 tasks. Needed 3. Fails.
- (b) median arm Spearman over all arms of the 5 tasks: 0.594. Needed 0.5. Passes.
- (c) LGG codeletion by 1p and 19q arm means: 0.706 at K = 5 (needed 0.95). Fails at the primary setting. With K = 0 it is 0.994 (1p 0.997, 19q 0.952); with K = 15 it is 0.552. The first principal components take the codeletion signal out of the dosage block, which is why K = 0 must stay in the grid. PC scores still go to the program block, so nothing is lost.

Other settings (K0 c1, K15 c1, K5 c3) are in the json. Bin AUC beats gene AUC on 2 of 4 tasks in each setting.

Decision: the written stop rule is "stop if (a) and (b) both fail". (b) passes, so the rule does not stop the project. A full Go (all three) is not met at the primary setting. We continue to development and let the gate G1 to G3 decide. This is logged as a partial Go.
