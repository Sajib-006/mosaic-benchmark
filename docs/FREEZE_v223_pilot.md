# Freeze for the v223 pilot

Date: 2026-11-25. Written before any real label is scored by the pilot. Plan: docs/HYPOTHESES_PLAN_v223.md (commit 042c5ac) with Amendment A1 (65550ac) and Amendment A2 (a28f714). Step 0: docs/STEP0_v223.md (commit 17ae3db, notes in a28f714).

## What was looked at before this freeze (full disclosure)

- Two smoke cells were fitted and read once to test the code: tcga_GBM_cn_bin and dm_ms_nusinow_metabolite (Deepmed2, folder artifacts/v223/smoke, not used). A report run on those two cells printed a kill-rule line that has no meaning for two cells. These two cells are fitted again in the pilot with the same seed. No other real label was scored.
- The planted check (labels built from feature values, no real label) was run three times. The first run (sparse 20-column labels, ridge) failed. It is kept as `artifacts/v223/pilot/planted_check_attempt1_sparse_columns.json` and is part of this freeze and of RESULT (see Planted check).

## Where it runs

- Cell line cells and tumor cells: ARC tinkercliffs CPU (SLURM array, scripts/arc_v223.slurm). Reason: Deepmed2 gave my jobs about 12 percent of a core at nice 10 and the pilot needs about 30 core-hours.
- Public sources were fetched directly on ARC where ARC can reach them. Figshare blocks ARC with a bot check, so the DepMap 24Q4 files and the PRISM matrix were downloaded on the Mac and copied to ARC.
- Order of work (set by the lead): the tumor cells are submitted first. The cell line cells are submitted after the cell line array hashes are added in a second freeze commit. No kill-rule statistic is computed and no score is looked at until every cell is done.

## Design as run

**Cells.** One cell is a system, a layer and a label family. Tumor cells: cohorts BRCA, OV, GBM, COAD and READ together (COADREAD), LUSC and UCEC; layers methylation (450K), miRNA, copy number (gene-level GISTIC) and RPPA; two cells per cohort and layer (binary labels, continuous labels). Rows are primary tumors with RNA-seq, the layer and the Agilent array (the repeat measurement R). A cell with fewer than 120 rows is not run. Cell line cells: layers copy number, RRBS, miRNA, RPPA, MS protein (Sanger set and Nusinow set); families CRISPR dependency, PRISM drug, GDSC1 drug, GDSC2 drug and metabolite; rows are lines with DepMap mRNA, CRISPR and the layer. There is no repeat measurement for cell lines in the pilot (Amendment A2.1). The full list is `scripts/v223_tasks_pilot.txt` (78 cells). The label list of every cell is frozen in `artifacts/v223/pilot/frozen_labels.json` (sha256 below).

**Estimator** (`scripts/v223_lib.py`, `scripts/v223_cell.py`). B = lineage only (cancer type is constant inside a tumor cell, so B is the mean). M = gene-level mRNA (log2 TPM plus 1 for cell lines, log2 RSEM plus 1 for tumors). S(F) is the out-of-fold gain over B: gain in R squared for continuous labels, drop in log-loss divided by the log-loss of B for binary labels. T = S(B+X), U = S(B+M+X) minus S(B+M), kept share = sum(U) / sum(T) (pooled), mediated share = 1 minus kept share. Linear kernel ridge with one penalty per block (lineage block weight 10, M and X blocks standardised on training rows and scaled to total variance 1), penalty chosen per label by exact leave-one-out inside the training rows. The joint model is the candidate with the best leave-one-out error among: the B+M fit, kernel sums with the X block weight 0.1, 0.3 or 1.0, and fixed-weight mixes (0.5 and 0.75) of the B+M and B+X predictions. A candidate replaces the B+M fit only when it beats it by more than one paired standard error. Binary labels: ridge on the 0/1 label followed by a two-parameter logistic calibration fitted on the training leave-one-out scores (a pilot simplification of logistic ridge). Folds: 5, grouped by patient (cell lines) or by tissue source site (tumors). Control: U_perm from 5 shuffles of X inside lineage and fold. Repeat control: U_rep with the Agilent array in place of X (tumor cells only). Tumor 450K: top 30,000 columns by training variance, chosen inside each fold. Reliability: the whole fit is repeated inside two disjoint halves of the rows (grouped, seed fixed) and the Spearman correlation of per-label U between halves is taken. Intervals: two-way bootstrap (200 resamples of row groups and label clusters, label clusters from k-means on the label matrix).

**Kill rules, applied once, after every cell is done** (`scripts/v223_report.py`). A group is a system and a layer (all cells of that layer in that system pooled).
- K1 fires if the split-half Spearman of per-label U is below 0.2 in every group.
- K2 fires if the pooled mediated share is below 0.5 in any group of methylation (RRBS or 450K), copy number or miRNA. The leak checks used are L1 (lineage in the base), L5 (U_perm) and L7 (tumor folds by tissue source site). The RRBS batch check is not available (no batch table).
- K3 fires if, in every group (protein included), the share of labels with U above the shuffled control is at most 0.05. "Above the shuffled control": one-sided p value of U against the pooled sample of all U_perm values of the group, Benjamini-Hochberg at 0.05.
- K4 and K5 are reported and do not decide the verdict. K4: labels (and clusters) with U above U_rep and above the shuffled control, tumor cells. K5: Spearman of U between the ridge fit and a boosted-tree fit on 200 CRISPR labels of the RRBS and the Sanger MS cells (labels frozen).
- Go rule: K1 to K3 not met, and H2 reads clearly (tumor cells, pooled U / U_rep per layer) or protein beats its repeat control.


## Rules set after the planted check and before any real label is scored

These rules were set by the lead after the first planted check and before any real label is scored.
1. Planted check pass bar: relative error at most 20 percent for planted shares of 0.3 and above, and absolute error at most 0.05 at 0.1.
2. The sparse failure is a finding. The sparse 20-column labels were rerun with the boosted-tree learner the plan lists (5 levels, 60 labels per level). Trees also fail the bar on sparse labels (table below). So the pilot runs with ridge only, every result is worded as the "linearly readable" share, and the limit is stated in RESULT. For each real label a label sparsity index (share of squared univariate gene correlations that sits in the top 20 genes, from training rows only, mean over folds) is stored, and the statistics are also reported by sparsity tertile within each system and layer. That split is descriptive only and does not change any kill rule.
3. Any estimated share above 1 or below 0 is reported as it is and counted (per cell, pooled and per label). Nothing is clipped.
4. `artifacts/v223/pilot/planted_check_attempt1_sparse_columns.json` is kept and cited in this freeze and in RESULT.
5. Data copies on ARC are float32. Each file has a sha256 and each array is hashed on both sides (`artifacts/v223/pilot/array_hashes_deepmed2.json` and `array_hashes_arc.json`, compared before the cell line fits).
6. BRCA 450K: the cBioPortal file for BRCA is truncated at the source (6,597 of 396,065 probes, 47,149,656 bytes). Deepmed2 holds a rebuilt file (`brca_hm450.txt`, from the Xena PanCanAtlas 450K file, script extract_brca_meth_v198.py) and the old file as `brca_hm450.truncated_source.txt`. On ARC the same rebuild was run again. The truncated file is never used. The two rebuilt copies are named by their sha256 below. Found before any score.


## Real counts (Amendment A1.5)

Real numbers after step 0 and the amendments (the plan's estimates are in docs/STEP0_v223.md).

| Item | Plan estimate | Real count |
|---|---|---|
| CRISPR dependency labels (at least 20 dependent and 20 not, lines with mRNA and CRISPR) | 3,000 to 7,000 | 3,661 |
| RNAi labels (same rule, DEMETER2, lines with mRNA) | about 1,500 | 2,594 (486 also pass in CRISPR) |
| PRISM compounds (at least 300 lines and 20 sensitive) | PRISM and GDSC together about 1,500 | 2,325 on the 1,103 base lines (2,698 on all lines with mRNA) |
| GDSC1 and GDSC2 compounds | (above) | 281 and 190 on the base lines (300 and 196 on all lines with mRNA) |
| Metabolites | 225 | 225 |
| TCGA driver mutation labels by cancer | 400 to 600 | 1,167 over all cancers (Cell Model Passports driver list, not the plan's table), 11,149 for any gene |
| TCGA clinical and history labels | about 250 | 128 over all cancers |
| TCGA tumors with both RNA-seq and array | about 2,000 | 1,384 (array cohorts) |

Cell line cells (rows are lines with DepMap mRNA, CRISPR and the layer; no repeat measurement in the pilot):

| Layer | Rows (lines) | CRISPR dependency | PRISM drug | GDSC1 drug | GDSC2 drug | Metabolite |
|---|---|---|---|---|---|---|
| copy_number | 1103 | 3661 | 2325 | 281 | 190 | 225 |
| rrbs | 571 | 3661 | 2325 | 281 | 190 | 225 |
| mirna | 648 | 3661 | 2325 | 281 | 190 | 225 |
| rppa | 628 | 3661 | 2325 | 281 | 190 | 225 |
| ms_sanger | 530 | 3661 | 2325 | 281 | 190 | 225 |
| ms_nusinow | 308 | 3661 | 2325 | 281 | 190 | 225 |

Tumor cells that run (rows are tumors with RNA-seq, the layer and the array; cells with fewer than 120 rows do not run: UCEC, GBM methylation, miRNA and RPPA, COADREAD and LUSC methylation, LUSC RPPA, OV methylation):

| Cohort | Layer | Binary labels (rows) | Continuous labels |
|---|---|---|---|
| BRCA | cn | 3 (509 rows) | 1 |
| BRCA | meth | 49 (214 rows) | 2 |
| BRCA | mirna | 71 (506 rows) | 2 |
| BRCA | rppa | 69 (421 rows) | 2 |
| COADREAD | cn | 4 (202 rows) | 1 |
| COADREAD | mirna | 40 (181 rows) | 2 |
| COADREAD | rppa | 34 (144 rows) | 2 |
| GBM | cn | 6 (144 rows) | 1 |
| LUSC | cn | 11 (143 rows) | 1 |
| LUSC | mirna | 44 (123 rows) | 2 |
| OV | cn | 3 (286 rows) | 1 |
| OV | mirna | 52 (291 rows) | 2 |
| OV | rppa | 47 (230 rows) | 2 |

The full label lists are in `artifacts/v223/pilot/frozen_labels.json` (78 cells, 40,546 label entries).

## Planted check

Bar set by the lead after the first run: relative error at most 20 percent for planted shares of 0.3 and above, and absolute error at most 0.05 at 0.1. The generator of the first run (labels from 20 random columns, attempt 1) was not learnable by ridge. That run is kept as `artifacts/v223/pilot/planted_check_attempt1_sparse_columns.json` and cited in RESULT. The second generator mixes the top 10 principal components (lineage mean removed). It was designed after the first failure and before any real label was scored. 60 planted labels per level, DepMap mRNA and copy number, 1,103 lines. The file `planted_check.json` carries a `pass` flag from the older 20 percent bar at every level (False); under the lead's bar the check passes.

| Planted share | Estimate, principal-component labels (ridge) | Relative error | Absolute error |
|---|---|---|---|
| 0.1 | 0.074 | 26 percent | 0.026 |
| 0.3 | 0.281 | 6 percent | 0.019 |
| 0.5 | 0.475 | 5 percent | 0.025 |
| 0.7 | 0.761 | 9 percent | 0.061 |
| 0.9 | 0.925 | 3 percent | 0.025 |

Sparse labels (the failure is a finding):

| Planted share | Ridge, sparse labels (attempt 1, 100 labels per level) | Boosted trees, sparse labels (60 labels per level) |
|---|---|---|
| 0.1 | 0.006 | 0.380 |
| 0.3 | 0.039 | 0.554 |
| 0.5 | 0.161 | 0.625 |
| 0.7 | 0.556 | 0.867 |
| 0.9 | 2.691 | 0.978 |

Ridge on sparse labels is unreliable at every level (it reads 0.006 where 0.1 is planted and 2.69 where 0.9 is planted). Boosted trees on the same kind of label miss the bar as well (0.1 gives 0.38, 0.3 gives 0.55, 0.5 gives 0.62, 0.7 gives 0.87). Both limits go in RESULT.

## Hashes

**Code** (sha256 of every file on Deepmed2 and ARC; the Deepmed2 repository commit of this freeze holds the same files):

```
876dd97725e916307c102ade22930514d8c46ee036edd1d9a1fd8c5cc2f7ccc1  arc_v223.slurm
27460432a4771d7a3b3e0562d93d3bb16dfc4949903b3d598635fd9022fba2a9  arc_v223_brca_meth.sh
5e0cd5ef38b8d58cedf4304216e39920b1c05b68b4ccfa56e85e27bcdad5d19e  arc_v223_brca_meth.slurm
7ae789becdfa002029adbef18992126b8c86000a121ea82e91f9c3be01bf0301  arc_v223_cel.sh
e0bd670f879e3dddea3bd7b7a9ec0cbcf799e6dcf9efc3e77f7a8c5774f39522  arc_v223_chain.sh
c2350b219c815146fe1fa2f448b51e6695049e757810adb02abb61716465273c  arc_v223_fetch.sh
77f5f7b27ac09b280b07f7a07f420f814224712492207c2205d18a3d833aa198  arc_v223_hash.slurm
82fe5d1ec82f046935c5735aca7e948da9d13ba453ab15621d099e690738aefc  arc_v223_planted.slurm
00a3fee3c6851c57069dde9cc40ecfd59c86332728df1f13ed2e728d2087dc11  arc_v223_planted_trees.slurm
54e98cd1e767da70a266efe3a3dc823e85b7d407acd4d5ed5ce6d592d801911b  arc_v223_prep.slurm
a28d9ec56dd9c6cc08e09f622af82d2ab7548c8af973e08e0aa79bc736c0bfe7  arc_v223_prep_tcga.slurm
41365c7006f712dff4b73d134267f73cbeb8c706344ebae6b611809603202839  arc_v223_rma.slurm
78fd414f3c4b788c36baab9142f6da895e6cffed5549b36520516ce4c6d03e7c  arc_v223_sparse.slurm
5831f2adc7dbda5aa403cf4bd87f45782c80b74abaf4144f84ec2319342b5cad  arc_v223_xgb.slurm
cf8b061daa4fd4b3dfd634f54f1bb0ba4c7d5e9fa2bdd73af8d3aa01dec4c7a2  test_v223.py
b7cff60b4440d5541baf1bc9c3058c8c508f05ce552fe223de946e7f8fdf1d2d  v223_array_hashes.py
43c9946c13a912f2882ff39e3eac651c4129abeb7640ced99d95d3a218dde41d  v223_cell.py
b9d6514288165a6c461a3ce90bfdc493935e3c00b59d49fb0c1ff06a43aea63b  v223_data.py
7896c0bd955526097d65a8f0f2f4fd759e6dc053353e445e56c77c6430b898ab  v223_download.sh
49f3b301593bbbd83cdc92947687a430cbb34d443879662c889f6d4e220e530d  v223_download_tcga.sh
339651e2ce8e7c5f64c0f314c8b71cc31962875222e740e2c1f1248f34e31318  v223_extract_brca_meth.py
882af1e596a393112ed8405da469cea7bf6d12ec690d0040a6d9b77a26639abf  v223_freeze_labels.py
0d4b731221b5b6d2bb5609b0196a2324067e2842c9241826a19e7d2259539fa4  v223_hash_compare.py
333bca9310823e672249d00b94852f62aeb12f7e0dc56d0ac3ea06254bb71e21  v223_hash_table.sh
a60735a3a618c930b33f3298bd67f99b75788ba6a6d631a431c634d810056b3c  v223_labels.py
648d4c79d30603a6c441e67b2bd8578201502ab2f04fd3ce4d944ed9eb0a6c5a  v223_lib.py
aa939cd90789ba50f14881094c7551a6e3e0ee870bfe9c82115856b6ac49846c  v223_pilot.py
bb7a6c7fead0d4bedbd7ec244fbba637f8c9529b76c6ee969cbf61c1634f891c  v223_planted.py
89c0d08ba0aa62d26518f8e44326d82db9005032beb856524934144d34f90e69  v223_planted_sparse_tcga.py
f2c1e23c77c9389e5626be8cb679472010b84eccea54c504a83f68870161ee87  v223_planted_trees.py
7e99c3cfdaddd71f82401ad9cce9eada88e515600bad981b36ef882c84283319  v223_prep_all.py
4fb170e0dc50801c45a3d21f53d67e49856f7848c85f528278e6238b1091d94f  v223_prep_tcga.py
89369616006a1584ce220550669ffdebd0c6c5de17d1e41d4fdc982c1486bcf8  v223_reduce_depmap.py
bace75d0ac55b2f5190d0e436f9428c9882065fcf7daafb2b82c26595ee0cecf  v223_report.py
6bce3a0ba7ce900007e2a39fc0b65c1a902ac15aa7360c44bfe9e6dfd559e39d  v223_rma.R
1eaa4584b815b5a126bf41fbacc078d861ba6cb2bb770a4ab38d7fca255a45d9  v223_sanger_long.sh
7e35e1ffb3032fe07a67351616ed864ea59a691bb1fb67ac9f451be29e4b45ed  v223_step0.py
a8046d157b64af36dc2dff1df6583f79ea355274babe5c9608553ad741e3e4da  v223_tasks_pilot.txt
f5a968d622c2332b117f5af36ba74120aeeca1ef0f79e20dc33ef4bcf289fb0d  v223_xgb.py
```
Crash fixes that change no rule and no number may be committed later with new hashes recorded in `docs/STATUS_v223.md` (as in earlier freezes). Any change to an estimator, rule or label list is not allowed.

**Frozen label lists:** `artifacts/v223/pilot/frozen_labels.json`, sha256 of its text: `101056435953f86a7b5f553cdaf8ce67498712775683ed06be0a7b6f198b545e`.

**Raw data:** one sha256 per file in `docs/step0_v223_tables/SHA256SUMS_v223.txt` (Deepmed2) and in the `.done` files on ARC. On ARC, 27 files fetched from public hosts have the same sha256 as on Deepmed2. The BRCA 450K file is the exception by name only: the cBioPortal file is truncated at the source (6,597 of 396,065 probes, 47,149,656 bytes) and is never used. Deepmed2 and ARC each rebuilt `brca_hm450.txt` from the Xena PanCanAtlas 450K file (script extract_brca_meth_v198.py, KICH check max abs difference 0.0), and the two rebuilt files are byte for byte the same: sha256 `3cbbe013249b51c68d0c2578da27e0121db4e552d6b9afcfaadeb0005a30944d`, 2,860,212,973 bytes. The DepMap 24Q4 files and the PRISM matrix were downloaded on the Mac (figshare blocks ARC) and their sha256 equal the Deepmed2 values (Freeze 2 lists them and the cell line array hashes).

**Arrays, tumor part (Freeze 1):** every array the tumor cells read was hashed on Deepmed2 and on ARC (index, columns, float32 values; `array_hashes_deepmed2*.json`, `array_hashes_arc_tcga*.json`). 56 of 62 hash entries are identical (exact float32 and rounded to 4 decimals). The exact float32 hash differs only for the six cohort mRNA arrays (M): tcga_BRCA.M, tcga_COADREAD.M, tcga_GBM.M, tcga_LUSC.M, tcga_OV.M, tcga_UCEC.M: rounded to 4 decimals they are identical. The cause is the last bits of float32 log2 in two numpy builds (the files were parsed separately on each side). All other arrays (miRNA, copy number, RPPA, Agilent array R, BRCA 450K) are identical to the bit. Entries only on Deepmed2 are the unused 450K arrays of cohorts other than BRCA. Entries with a different rounded hash: none.

**Second freeze:** the cell line cells (copy number, RRBS, miRNA, RPPA, MS protein) are fitted only after a second freeze commit adds the per-array hashes of the DepMap, CCLE 2019, Nusinow and Sanger MS arrays on ARC. No cell line fit is started before that commit.


---

## Freeze 2 (cell line cells), added before any cell line fit

Date: 2026-11-26. Order as set by the lead: Freeze 1 (commit 8aa2dad) was committed, the tumor cells were submitted (ARC array 8995778) and have finished. No score and no kill-rule statistic of any cell has been read. This second freeze adds the cell line array hashes. The cell line cells are submitted only after this commit.

**What changed since Freeze 1:** nothing in the code, the rules or the label lists (code hashes of Freeze 1 hold; `scripts/arc_v223_prep.slurm` was edited once by mistake on ARC and restored byte for byte, hash checked).

**Raw files.** Figshare blocks ARC with a bot check, so these files were downloaded on the Mac and copied to ARC. Their sha256 match the Deepmed2 list.

| Raw file | sha256 (Deepmed2 list, ARC copy and Mac download agree) |
|---|---|
| depmap_24q4/Model.csv | b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa |
| depmap_24q4/Gene.csv | dfb5f74496ca17baf67f215a44f06197ddd835685813aede75754876b62b19db |
| depmap_24q4/CRISPRGeneEffect.csv | 3d8f3ec6dbf2db7ff834b79b508622ec0b226f3518003fe96ecf5a4fcf167e3b |
| depmap_24q4/OmicsExpressionProteinCodingGenesTPMLogp1.csv | 2a71dc94110efcc0221eae821bb93a9f03b54bea16f005818911a09d33383d56 |
| depmap_24q4/OmicsCNGene.csv | 4851d3e939d48837a39a0f01294deb90fa507a85703586a927b77474f999134c |
| prism_24q2/Extended_Primary_Data_Matrix.csv | 3b6554cfc6c765af53088a676edc7bce00ee7d84fe808b93bbfa892de607bc3d |

**Arrays.** Parsed separately on Deepmed2 and ARC from the raw files with the same code (index, columns, float32 values). ARC reads the CRISPR dependency calls from the frozen label list because the dependency matrix is not on ARC (the frozen list was made on Deepmed2 from that matrix with the count rule).

| Array | sha256 of float32 values (same on Deepmed2 and ARC) |
|---|---|
| ccle_metabolomics | `f8dec08eacb08794...` (identical; rounded 4 decimals identical) |
| ccle_mirna | `dbee76a38d2ff525...` (identical; rounded 4 decimals identical) |
| ccle_ms_nusinow | `c22f825c6ebbdd64...` (identical; rounded 4 decimals identical) |
| ccle_rppa | `18f40a11d9e53fd6...` (identical; rounded 4 decimals identical) |
| ccle_rrbs | `6525edd06be8b6d4...` (identical; rounded 4 decimals identical) |
| depmap_cn | `48f9d5cf16457cca...` (identical; rounded 4 decimals identical) |
| depmap_crispr_effect | `9089d82f791ec08c...` (identical; rounded 4 decimals identical) |
| depmap_mrna | `6a32e0751c57ab8c...` (identical; rounded 4 decimals identical) |
| prism_primary | `7792cf0950dd3cc7...` (identical; rounded 4 decimals identical) |
| sanger_ms | `8177f87a04ec3873...` (identical; rounded 4 decimals identical) |

All cell line arrays are identical to the bit on both sides. File: `docs/freeze_v223_files/array_hashes_arc.json`.

**Cells.** `scripts/v223_tasks_pilot.txt` lines 1 to 30 (6 layers by 5 families), ARC array `--array=0-29`. Then the boosted-tree check (K5) for the RRBS and Sanger MS cells (`scripts/arc_v223_xgb.slurm`), with labels from the frozen list.
