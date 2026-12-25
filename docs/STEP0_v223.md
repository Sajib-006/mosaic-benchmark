# Step 0 for v223: data inventory and label counts

Date: 2026-11-24 and 2026-11-25. Plan: docs/HYPOTHESES_PLAN_v223.md (commit 042c5ac). No model was fit. No label was read against any omic value.
Counts come from `scripts/v223_step0.py` and are saved in `docs/step0_v223_tables/step0_counts.json`.
Every raw file has a sha256 in `docs/step0_v223_tables/SHA256SUMS_v223.txt` (raw files live in `data/raw/v223/<source>/`, one folder per source).

## Verdict: stop rule S0a is met

The plan says: if fewer than 400 cell lines have both DepMap and Sanger RNA-seq with CRISPR data, H2 has no primary test in cell lines.

| Count | Lines |
|---|---|
| DepMap mRNA and CRISPR | 1,103 |
| DepMap mRNA and Sanger RNA-seq | 173 |
| DepMap mRNA, CRISPR and Sanger RNA-seq | 137 |

S0a is met (137 is below 400). The cause is the Sanger set itself. The Cell Model Passports file lists RNA-seq for only 440 cell line models (410 map to a DepMap model id), and most of them are not in the DepMap RNA-seq set. Sanger has array expression for about 1,000 lines (listed in the same availability table as "Microarray Sanger Cell Lines"), but the plan names RNA-seq, so I did not use it.

Stop rule S0b is not met: 3,661 CRISPR dependency labels pass the count rule on lines with DepMap mRNA and CRISPR (the plan needs at least 2,000). On the 137 lines that also have Sanger RNA-seq, 1,434 labels pass.

Per the instructions I stopped at this point and did not change any rule. The fallback written in the plan is: move H2 to the TCGA array cohorts only (weaker). Cohort overlaps are in the TCGA table below. Choices for the lead:
1. Follow the plan: H2 in TCGA array cohorts only. The cell line pilot then has no U_rep.
2. Allow the Sanger array expression as the second measurement in cell lines (a rule change, so it is the lead's call).
3. Keep Sanger RNA-seq on the 137 lines as a small descriptive check only.

## Array expression check (Amendment A1.2)

The processed GDSC array expression file is no longer served (cancerrxgene.org returns 410). The array is ArrayExpress E-MTAB-3610 (HG-U219, 1,018 lines). EBI holds only the raw CEL files. I found one third-party processed copy on Zenodo (record 4306639, file GDSC_EXP_CCLE_converted_name.tsv.gz, sha256 46509eb6a0e47f013f3ae426ef7d074e1435d7170dccd4046f6bd3ccb7397e9a). It has 382 lines and 17,738 genes. Overlap with it: 379 lines map to DepMap, 364 have DepMap mRNA, 301 have mRNA and CRISPR, 27 also have Sanger RNA-seq. **Found but not used for any test** (Amendment A2.4): it is a third-party file with 382 lines, and 301 is below the 400 bar. The full array will be rebuilt from the raw CEL files on ARC for the scale-up decision (Amendment A2.2 and A2.3).

## Release choice and sources

DepMap release used: **24Q4 Public** (figshare record 27993248, license CC BY 4.0, published 2024-12-10). The plan named 26Q3, taken from a search snippet that I could not confirm. The DepMap portal sits behind a bot check (a verification page, from the server and from a browser), and I did not try to get past it. So I could not check whether 26Q3 or any other newer release exists. The newest release that figshare serves is 24Q4. One release is used for all DepMap files. The latest figshare items for DepMap are only the Chronos parameter files for 26Q1 (not used).

| System and layer | File and release | Source | Lines or samples |
|---|---|---|---|
| DepMap mRNA, CRISPR (Chronos effect and dependency), copy number, model table | 24Q4: OmicsExpressionProteinCodingGenesTPMLogp1, CRISPRGeneEffect, CRISPRGeneDependency, OmicsCNGene, Model | figshare 27993248 | mRNA 1,673; CRISPR 1,178; copy number 1,929 |
| RNAi | DEMETER2 combined gene dependency scores | figshare 6025238 | 706 lines (662 with mRNA) |
| Drug, PRISM | Repurposing Public 24Q2, extended primary data matrix | figshare 25917643 | 919 lines, 6,790 compounds |
| Drug, GDSC | release 8.5, GDSC1 and GDSC2 fitted dose response (27Oct23) | cog.sanger.ac.uk | 968 and 967 lines |
| CCLE 2019 RRBS (TSS 1 kb) | CCLE_RRBS_TSS1kb_20181022 | data.broadinstitute.org/ccle | 843 |
| CCLE 2019 miRNA | CCLE_miRNA_20181103 | same | 954 |
| CCLE 2019 RPPA | CCLE_RPPA_20181003 | same | 899 |
| CCLE 2019 metabolites | CCLE_metabolomics_20190502 | same | 927 |
| MS protein, set 1 | protein_quant_current_normalized (Nusinow 2020 tables) | gygi.hms.harvard.edu | 375 |
| MS protein, set 2 | Proteomics_20250211 (Cell Model Passports) | cog.sanger.ac.uk/cmp | 946 mapped (949 in file) |
| Sanger RNA-seq (second measurement) | rnaseq_all_20260323, rows with data_source Sanger | cog.sanger.ac.uk/cmp | 410 mapped |
| Sanger CRISPR (Project Score 2), model list and availability | Project_Score2 20250624 zip; model_list 20261013; availability 20260727 | cog.sanger.ac.uk/cmp | downloaded, not used in the pilot |
| TCGA RNA-seq, miRNA, mutation (MC3 non-silent gene calls), phenotype | PanCanAtlas matrices from the earlier v192 build | Xena (already on the server) | 9,706 primary tumors with RNA-seq |
| TCGA 450K methylation | per cohort PanCanAtlas files from the v192 build (cBioPortal datahub) | already on the server | by cohort, see below |
| TCGA copy number (gene level), RPPA, ABSOLUTE purity, arm calls and aneuploidy, MC3 MAF, clinical resource, leukocyte estimate, subtype table | GDC PanCanAtlas files (md5 checked, see `data/raw/v223/tcga/gdc_md5_check.txt`) | api.gdc.cancer.gov | RPPA 198 antibodies |
| TCGA Agilent array (second measurement) | AgilentG4502A per cohort | tcga.xenahubs.net | by cohort, see below |
| Driver gene list | Cell Model Passports driver_genes_latest (791 genes) | cog.sanger.ac.uk/cmp | used in place of the plan's driver table |

Not obtained or not confirmed:
- Sanger 450K methylation (GSE68379): the GEO site blocks the server (captcha and 403). Needed for H4 only. Not needed for the pilot.
- The driver table of the plan [R22], the pathway table [R21] and the lymphocyte table [R19] (journal supplements, not on the GDC pages). The pathway and image-based labels are therefore not built.
- CPTAC (Proteomic Data Commons and GDC files): not checked in this step. The pilot does not use CPTAC.
- One GDC file (all_thresholded GISTIC) failed its md5 check. It is not used.

## Sample overlaps (cell lines)

| Layer | Lines in layer | with DepMap mRNA and CRISPR | and also Sanger RNA-seq |
|---|---|---|---|
| copy number | 1,929 | 1,103 | 137 |
| RRBS | 843 | 571 | 52 |
| miRNA | 954 | 648 | 58 |
| RPPA | 899 | 628 | 55 |
| MS protein, Sanger set | 946 | 530 | 128 |
| MS protein, Nusinow set | 375 | 308 | 29 |

## Sample overlaps (TCGA, primary tumors, six pilot cohorts)

Rows are tumors with RNA-seq. "array" is the Agilent array. The last four columns need RNA-seq and array and the layer.

| Cohort | RNA-seq | array | array and methylation | array and miRNA | array and copy number | array and RPPA |
|---|---|---|---|---|---|---|
| BRCA | 1,095 | 528 | 214 | 506 | 509 | 421 |
| OV | 304 | 295 | 0 (9 tumors have 450K) | 291 | 286 | 230 |
| GBM | 153 | 149 | 47 | 0 | 144 | 69 |
| COAD and READ | 608 | 208 | 4 | 181 | 202 | 144 |
| LUSC | 501 | 151 | 20 | 123 | 143 | 82 |
| UCEC | 532 | 53 | 1 | 46 | 52 | 48 |

Tumors with both RNA-seq and array over all cohorts that have arrays: BRCA 528, OV 295, GBM 149, COAD 146, READ 62, LUSC 151, UCEC 53 (1,384 in all; the plan said about 2,000). Methylation with an array is usable in BRCA only.

## Label counts against the plan's estimates

| System | Family | Count rule used | Plan estimate | Real count |
|---|---|---|---|---|
| DepMap | CRISPR dependency | at least 20 dependent (Chronos probability 0.5 or more) and 20 not, lines with mRNA and CRISPR | 3,000 to 7,000 | 3,661 (1,434 on the 137 lines with Sanger RNA-seq) |
| DepMap | Same genes in RNAi | same rule, DEMETER2 score at most -0.5, lines with mRNA | about 1,500 | 2,594 (486 also pass in CRISPR) |
| DepMap | Drug, PRISM | at least 300 lines and 20 sensitive (log fold change at most -1) | PRISM and GDSC together about 1,500 | 2,698 |
| DepMap | Drug, GDSC1 / GDSC2 | at least 300 lines and 20 sensitive (IC50 below the top tested dose) | (see above) | 300 / 196 |
| DepMap | Metabolites | at least 300 lines | 225 | 225 |
| TCGA | Driver mutation by cancer | at least 20 mutant and 20 wild type, driver list, all 29 cancers with enough tumors | 400 to 600 | 1,167 (11,149 for any gene). Large because UCEC alone gives 6,446 for any gene |
| TCGA | Copy-number event by cancer | arm gain and loss, at least 20 per group | about 1,000 | 949 (focal peaks not built, no peak table) |
| TCGA | Pathway alteration | table not obtained | about 150 | not built |
| TCGA | Composition | ABSOLUTE purity, at least 100 tumors | about 60 | 25 (lymphocyte and pathologist share not obtained) |
| TCGA | History and clinical | stage, grade, sex, progression-free event, survival event (at least 20 per group), age (at least 100) | about 250 | 128 (HPV, EBV, MSI, smoking not built) |
| TCGA | RPPA protein targets | all antibodies | about 200 | 198 |
| CPTAC | all | not checked in step 0 | about 250 and 9,000 | not counted |

The plan does not define "sensitive" for drugs. I chose the PRISM and GDSC thresholds above before reading any omic value. The lead can change them before the freeze.

## Deviations to note

- Release: 24Q4 in place of 26Q3 (see above).
- TCGA copy number is the gene-level GISTIC table from GDC (all data by genes), not the segment file.
- TCGA 450K methylation comes from the per cohort PanCanAtlas files already on the server.
- The driver list is the Cell Model Passports list, not the plan's table.

## Files

- Code: `scripts/v223_download.sh`, `scripts/v223_download_tcga.sh`, `scripts/v223_step0.py`, `scripts/v223_data.py`.
- Counts: `docs/step0_v223_tables/step0_counts.json`, `docs/step0_v223_tables/tcga_overlap_main_cohorts.csv`.
