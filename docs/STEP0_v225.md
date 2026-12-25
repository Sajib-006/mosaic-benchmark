# Step 0 of v225: data, counts and task list

Date: 2026-12-03. Plan: docs/PREREG_v225.md (commit a3d2b53). Ledger row E72.
Only labels, sample ids, plex ids and missing-value counts were read. No protein or phosphosite value was kept and no model was fit.

## Verdict on K0

K0 does not fire. 48 tasks pass in 10 cohorts (plan limit: at least 30 tasks and 8 cohorts). K3 drops no cohort. K6 does not fire.

## 1. Files used (all public, from the Proteomic Data Commons pan-cancer page)

Choice made before any value was read: the pipeline group with all three layers is Baylor College of Medicine (BCM). Its proteome and phosphoproteome (UMich search, BCM post-processing, GENCODE v34) and its RNA table come from one group, so the plan rule "mRNA from the same group" picks BCM. The other offers (UMich, Broad, Sinai preprocessed) were not used.

| File | Bytes | sha256 (first 16) |
|---|---|---|
| Proteome_BCM_GENCODE_v34_harmonized_v1.zip | 121231401 | 4b14a6fe378bbd3d |
| Phosphoproteome_BCM_GENCODE_v34_harmonized_v1.zip | 289057948 | 57c3f2988defb02c |
| RNA_BCM_v1.zip (gene RSEM coding UQ log2, Tumor files) | 284922871 | 2f5dfe5708dbea3 |
| Mutation_BCM_v1.zip | 45833403 | 7f0d718d42d9de6e |
| CNV_BCM_v1.zip (gene gistic level files) | 11001634 | 1e8ef59c012ccb0b |
| Clinical_meta_data_v1.zip | 773971 | eb1b0397249f3f38 |

Full sha256 for every zip and every table used: docs/v225/SHA256SUMS_v225.txt (96 lines). PDC publishes no checksum for these files, so the check is: the download finished, `unzip -t` reports no errors for all six, and the hashes are now fixed. Raw files: ARC /projects/apruden_lab/sajib_mosaic/data/raw/v225/pdc_bcm/. Download script: scripts/dl_pdc_v225.sh (ARC login node, tmux). The PDC file list is saved in docs/v225/pancan_files_pdc.json.

## 2. Deviations and readings the plan did not fix

1. Labels come from the release itself, not from cBioPortal. The release holds BCM somatic mutation tables, BCM gene-level gistic copy-number calls and a clinical table, all with the same patient ids as the omic tables. Four cohorts (breast, colon, ovary, lung adenocarcinoma) use older ids (for example 01BR001) that GDC and cBioPortal do not carry in the same form, so a cBioPortal join would drop patients without a rule. The variant classes are the v222 classes (Missense, Nonsense, Frame_Shift Ins and Del, In_Frame Ins and Del, Splice_Site, Translation_Start_Site, Nonstop). Copy number: 2 is an amplification and -2 is a deletion. A patient is called wild type only if it is in the release sequenced list. Plan section 3.1 names cBioPortal, so this is a change. Question sent to the lead.
2. Rule 4 says at most 6 driver and 2 clinical tasks "taken in the order above". Reading A (used): go down the list in order, keep the tasks that pass rule 3, stop at the cap. Reading B: cap the first 6 (or 2) candidates, then drop the ones that fail rule 3. Reading A gives 48 tasks in 10 cohorts. Reading B gives 43 tasks in 10 cohorts. K0 does not fire under either.
3. The plan says a "tumor sample per patient by the v220 A3 rule". The harmonised Tumor tables already hold one tumor column per patient (no repeated column in any table), so the rule has nothing to pick. Check L1 on duplicates (per-gene z-scored mRNA, threshold 0.98) is part of the freeze unit tests and runs on the pilot data.
4. Plex pick for L3: 78 patients have tumor aliquots in two proteome plexes (replicates). The first aliquot by sorted submitter id sets the plex, as in the A3 rule.

## 3. Patients and layers per cohort (file counts, replacing the planning counts)

| Cohort | mRNA | Proteome | Phospho | All three | Proteins measured in 70 percent or more | Phosphosites measured in 50 percent or more | Driver tasks | Clinical tasks |
|---|---|---|---|---|---|---|---|---|
| Lung adenocarcinoma | 106 | 106 | 106 | 106 | 9727 of 12433 | 19224 of 61705 | 4 | 2 |
| Lung squamous | 108 | 108 | 108 | 108 | 10233 of 12760 | 21839 of 65481 | 3 | 2 |
| Kidney clear cell | 103 | 103 | 103 | 103 | 8353 of 11260 | 15194 of 54238 | 2 | 2 |
| Glioblastoma | 99 | 99 | 99 | 99 | 9806 of 12100 | 28367 of 63410 | 4 | 0 |
| Uterus | 95 | 95 | 95 | 95 | 9114 of 11894 | 23227 of 64977 | 6 | 1 |
| Head and neck | 108 | 108 | 108 | 108 | 8798 of 11561 | 20031 of 55270 | 4 | 2 |
| Pancreas | 105 | 105 | 105 | 105 | 8143 of 11404 | 18542 of 50220 | 2 | 2 |
| Breast | 121 | 122 | 122 | 121 | 9249 of 12022 | 14193 of 49871 | 3 | 2 |
| Colon | 106 | 97 | 97 | 96 | 6338 of 9151 | 12029 of 35487 | 4 | 2 |
| Ovary (HGSC) | 82 | 83 | 83 | 82 | 7625 of 10589 | 13391 of 37334 | 1 | 0 |

Rule 2 (at least 80 patients with all three layers): all 10 pass. Ovary is the smallest at 82. K3 (fewer than 5,000 proteins pass the 70 percent rule, or no phospho table): no cohort drops, the lowest is colon with 6,338 proteins. The planning counts of section 3.1 were close: file counts differ by 1 to 14 patients, for example breast 121 (plan 122), colon 96 (plan 110), glioblastoma 99, ovary 82 (plan 83).

## 4. Task list (reading A), 48 tasks

Counts are after rules 1 to 5. Positive is the altered or the high class (grade 3 or 4, stage III or IV, node positive). The file is docs/v225/tasklist_v225.json with a sha256 per label file. Labels: docs/v225/labels/.

| Task | Kind | n | Positive | Negative |
|---|---|---|---|---|
| z_luad_tp53 | driver | 104 | 60 | 44 |
| z_luad_kras | driver | 104 | 34 | 70 |
| z_luad_egfr | driver | 104 | 37 | 67 |
| z_luad_nkx21amp | driver | 105 | 20 | 85 |
| z_luad_grade | clinical | 104 | 39 | 65 |
| z_luad_stage | clinical | 106 | 20 | 86 |
| z_lusc_sox2amp | driver | 108 | 40 | 68 |
| z_lusc_kmt2d | driver | 108 | 25 | 83 |
| z_lusc_pik3caamp | driver | 108 | 35 | 73 |
| z_lusc_grade | clinical | 105 | 46 | 59 |
| z_lusc_stage | clinical | 105 | 22 | 83 |
| z_kirc_vhl | driver | 103 | 81 | 22 |
| z_kirc_pbrm1 | driver | 103 | 47 | 56 |
| z_kirc_grade | clinical | 103 | 48 | 55 |
| z_kirc_stage | clinical | 103 | 43 | 60 |
| z_gbm_egframp | driver | 99 | 47 | 52 |
| z_gbm_cdkn2adel | driver | 99 | 47 | 52 |
| z_gbm_pten | driver | 99 | 32 | 67 |
| z_gbm_tp53 | driver | 99 | 32 | 67 |
| z_ucec_pten | driver | 95 | 75 | 20 |
| z_ucec_tp53 | driver | 95 | 22 | 73 |
| z_ucec_ctnnb1 | driver | 95 | 32 | 63 |
| z_ucec_arid1a | driver | 95 | 47 | 48 |
| z_ucec_pik3ca | driver | 95 | 48 | 47 |
| z_ucec_kras | driver | 95 | 32 | 63 |
| z_ucec_grade | clinical | 94 | 23 | 71 |
| z_hnsc_fat1 | driver | 107 | 27 | 80 |
| z_hnsc_notch1 | driver | 107 | 28 | 79 |
| z_hnsc_cdkn2a | driver | 107 | 28 | 79 |
| z_hnsc_ccnd1amp | driver | 108 | 36 | 72 |
| z_hnsc_stage | clinical | 108 | 76 | 32 |
| z_hnsc_nodal | clinical | 83 | 48 | 35 |
| z_paad_smad4 | driver | 105 | 20 | 85 |
| z_paad_cdkn2a | driver | 105 | 24 | 81 |
| z_paad_grade | clinical | 105 | 27 | 78 |
| z_paad_stage | clinical | 101 | 33 | 68 |
| z_brca_tp53 | driver | 121 | 53 | 68 |
| z_brca_pik3ca | driver | 121 | 41 | 80 |
| z_brca_mycamp | driver | 112 | 21 | 91 |
| z_brca_stage | clinical | 109 | 33 | 76 |
| z_brca_nodal | clinical | 107 | 55 | 52 |
| z_coad_apc | driver | 96 | 73 | 23 |
| z_coad_tp53 | driver | 96 | 64 | 32 |
| z_coad_kras | driver | 96 | 37 | 59 |
| z_coad_pik3ca | driver | 96 | 26 | 70 |
| z_coad_stage | clinical | 96 | 47 | 49 |
| z_coad_nodal | clinical | 96 | 45 | 51 |
| z_ov_mycamp | driver | 78 | 26 | 52 |

33 driver tasks and 15 clinical tasks. The plan expected 28 to 38 driver and 8 to 14 clinical, so the clinical count is one above the range. Glioblastoma and ovary have no clinical task that passes (no grade, stage or node field with 20 per class). Ovary keeps one task only (MYC amplification), because RB1, NF1, CDK12 and BRCA1 mutations and CCNE1 amplification have under 20 positives. Per-cohort tasks run from 1 (ovary) to 7 (uterus).

## 5. Leak checks run in step 0

- L3 and K6, plex identity alone (scripts/plexleak_v225.py, balanced logistic regression on plex, 5 repeats of 5 folds, seed 2026). Mean balanced accuracy 0.487 over 48 tasks (labels permuted once: 0.494). 5 tasks reach 0.60 or more (z_lusc_sox2amp 0.607, z_lusc_pik3caamp 0.612, z_kirc_pbrm1 0.671, z_hnsc_cdkn2a 0.601, z_paad_grade 0.621). That is 10.4 percent of tasks. K6 needs more than 25 percent, so folds stay as planned. The five tasks are marked for the plex-grouped sensitivity run. Numbers: docs/v225/plexleak_v225.json. The plex table is docs/v225/plex_table_v225.tsv (all patients of the release, tumor and normal aliquots, from the PDC study sample sheets).
- L5, labels inside the feature tables. The release README names no clinical field used to build the RNA, proteome or phospho tables, but the pipeline paper was not read in full. Not fully checked. The clinical file of the release also holds mutation columns and protein-based classes; none of them is used as a feature or a label here.
- L4, circular labels. No label uses an mRNA, protein or phospho value.

## 6. Search repeat (2026-12-03, PubMed)

Queries: CPTAC with proteomics, transcriptomics, machine learning and prediction (14 hits); several phrasings of "added value of the proteome over mRNA" and "multi-omic fusion with the phosphoproteome" (no hit). The 2025 and 2026 hits that are about CPTAC data are a ccRCC subtype reanalysis (PMID 42942338, proteomic subtypes add no prognostic value beyond stage and grade), a review on AI and multi-omics in endometrial cancer (PMID 42366266), and a web tool for CPTAC proteomics (PMID 41017822). None trains mRNA-only, protein-only and fused models under the same folds with a margin set in advance. No entry is added to section 1 of the plan. This is a search result, not proof that no such work exists.

## 7. Cohorts outside the release (S11)

Not counted here. From the data statements of the papers (not opened for tables): the second uterus cohort, the Soltis lung adenocarcinoma cohort and the pediatric brain cohort are believed to be in PDC with mRNA on GDC (from memory of the papers, to be checked). The East Asian lung adenocarcinoma and the liver cohorts sit in the iProX and OMIX archives, which need a separate check. The ovary platinum cohort (Chowdhury 2023) needs a clinical table check. S11 is frozen later in Freeze 3, so this check is repeated there with real counts.

## 8. Next

Freeze 1 (docs/FREEZE_v225_pilot.md) after the code and unit tests. No pilot statistic exists yet.

## 9. Lead decisions and checks added after step 0 (2026-12-03)

Both choices of section 2 were confirmed by the lead and are rules fixed before any score. Freeze 1 repeats them.

1. Labels come from the release's own BCM mutation, gistic copy-number and clinical tables. Reason: the old sample ids of breast, colon, ovary and lung adenocarcinoma (for example 01BR001) do not join cleanly with cBioPortal.
   Check only (not a rule): six driver labels compared with cBioPortal on cohorts whose ids join (same variant classes, patients in both): z_ucec_tp53 94 of 95 agree (0.989), z_ucec_pten 94 of 95 (0.989), z_kirc_vhl 98 of 102 (0.961), z_paad_smad4 102 of 105 (0.971), z_lusc_kmt2d 102 of 108 (0.944), z_gbm_pten 97 of 99 (0.980). Positive counts differ by 0 to 3 patients.
2. The rule 4 cap takes the first passing tasks in a label-free order. The order is the order of the candidate lists in plan section 4.1 (drivers) and 4.2 (grade, stage, nodal), as coded in the COHORT table of scripts/labels_v225.py. No model score and no label count decides the order (rule 3 uses label counts, as the plan says). There is no alphabetical step because the lists have no ties. Tasks dropped by the cap: z_luad_nodal, z_lusc_nodal, z_paad_nodal (all pass rule 3 and are the third clinical task of the cohort). The cap drops no driver task. Cohorts with fewer than 6 passing driver tasks need no cap.
