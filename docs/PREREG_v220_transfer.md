# Pre-registration v220: outside-cohort transfer (A8)

Status: FINAL for freeze of plan, 2026-11-14. Every item that was marked unverified in the draft was checked by metadata or label-only calls (section 9b).
Planner only. No model was fit. No big file was downloaded. No outside label was compared with any prediction or any omic value.
Checks made for this file were metadata and label counts only (GDC API, cBioPortal API, GEO series matrix headers, one ACRG
supplement sheet, stored TCGA set headers and label counts). Section 9 lists them. Anything not checked in a primary source is
marked **[unverified]** (none left in the final text, except where stated as run-time records).

Read before writing: docs/PAPER_PLAN_analysis.md (section 4, A8; section 7), docs/EXTERNAL_AND_METHODS_v207.md (A1 to A4),
docs/RESULT_v217_mechanism_panel.md, docs/PREREG_v217_mechanism_panel.md (sections 2, 3, 6), docs/FREEZE_v217.md,
docs/PREREG_bio_v216.md, docs/RESULT_bio_v216.md, docs/BIO_FINDINGS_v212.md, docs/EXPERIMENT_LEDGER.md (v137 entry and tail),
docs/ANALYSIS_2026-09-24.md, scripts/run_direction_and_site_v137.py, scripts/run_simple_baselines_v193.py,
scripts/bench_data_v193.py, scripts/candidates_v204.py (mrna_only_lr), scripts/build_fresh_v208.py, scripts/arc_mech_v217.slurm.
No v219 file was opened or changed.

---

## 0. Short answer

- Question: the claim "the mechanism class of a label predicts which model family wins" passed on 23 new TCGA tasks (v217,
  p 0.00036). Does it hold when the same rows are trained on TCGA and scored once on cohorts outside TCGA?
- Three-omic transfer tier (T3, the only tier that can test the claim): 10 tasks in 4 CPTAC-3 cohorts (UCEC, stomach, head and
  neck, pancreas). Driver 4, epigenetic 2, expression 4. All five v217 rows are scored.
- mRNA-only tier (T1): 6 tasks in GSE39582 (colon), ACRG (stomach), CPTAC-2 colon and METABRIC (breast), plus up to 3 optional
  CGGA glioma tasks. Only the mRNA-only row can run there. T1 measures transfer loss, not the claim.
- Primary endpoint: mean regret of the mapped row over the T3 tasks, against all distinct shuffles of the class labels across those
  tasks (exact test, 3,150 shuffles for 4, 2, 4 tasks). One-sided. Bar: p below 0.05.
- Power is low and we say so now: 0.19 to 0.60 for 10 tasks (section 5.3). A miss is likely even if the claim is true. The result
  is a transfer check, never called a confirmation. If fewer than 6 T3 tasks survive the build, the primary is descriptive only.
- Secondary: transfer loss per row, whether mRNA-only keeps its tie with late fusion outside TCGA, inner-CV pick outside, a
  quantile-mapping sensitivity, rank agreement, leave-one-cohort-out.
- Compute: downloads about 15 to 20 GB on the ARC login node; one CPU harmonisation job (2 to 4 h); about 4 to 9 GPU-node-hours on
  falcon A30 (reproduction check plus 10 full-TCGA fits); under 1 CPU-hour for T1. Ledger rows E34 to E42.

---

## 1. What v137 showed, and what it means for this design

v137 (2026-09-22, `scripts/run_direction_and_site_v137.py`, `artifacts/direction_and_site_v137/`) checked the old TCGA to CPTAC
design on 9 cancers with the v122 pipeline (per-assay logistic models on mRNA, 450K/EPIC methylation and protein, then equal
averaging).
- Fusion gain (equal averaging minus the best single assay chosen on training data): TCGA to CPTAC -0.070, CPTAC to TCGA -0.046,
  within-TCGA tissue-source-site holdout +0.006.
- Single-assay macro-F1 fell a lot across cohorts: BRCA mRNA 0.84 within TCGA vs 0.72 across; STAD methylation 0.85 vs 0.72.
  Protein (RPPA in TCGA vs mass spectrometry in CPTAC, only 124 to 153 shared genes) fell most (0.21 to 0.39).
- Why: the loss was the same in both directions, and changing hospital inside TCGA cost almost nothing. So the cause is platform
  shift (different assays and processing), not TCGA itself and not the hospital. Later checks agreed: not class mix (v149), not
  tumour purity (v148); a tree detector still told platforms apart after z-scoring (AUC 0.94, v144); platforms often disagree on
  which genes carry the class signal (effect agreement 0.52 to 0.72, v146).
- Part of the very large losses seen before v122 was our own bug: a within-sample rank transform. Fixing it moved GBM mRNA 0.37 to
  0.76, HNSC protein 0.09 to 0.65, LUAD methylation 0.17 to 0.70 (v122). Also, scaling an outside cohort with TCGA training
  statistics broke a lung test (v180).
- Two CPTAC subtype labels in that era were RNA-classifier outputs, so they were partly circular (v147).

What v220 takes from this (all fixed now, section 3):
1. No protein. Our five rows use mRNA, methylation and miRNA only.
2. Per-cohort, label-free scaling of every outside feature. No within-sample rank transform. No use of TCGA statistics alone.
3. Train on the features shared by both sides, so nothing is imputed at test time.
4. Expect a large transfer loss. It is a result, not a failure. The question is whether the order of the rows survives it.
5. v137 numbers come from an older pipeline and older models. They are not comparable with v220 and are cited only as motivation.

---

## 2. Cohorts and tasks

### 2.1 Outside cohorts checked

Counts are tumour cases (one per patient) with the stated omics, from the GDC API on 2026-11-14 unless noted.
"All three" = STAR mRNA counts, SeSAMe methylation beta and BCGSC miRNA all present (open tier).

| Cohort | Accession | mRNA | Methylation | miRNA | All three | Labels that match a TCGA task | Used here |
|---|---|---|---|---|---|---|---|
| CPTAC-3 UCEC | GDC CPTAC-3, primary site "Uterus, NOS" | RNA-seq, STAR counts (GENCODE v36) | EPIC (some EPIC v2), SeSAMe beta | miRNA-seq, BCGSC | 239 | Dou 2020 genomic subtype (discovery only), GDC MSI status, GDC tumour grade | T3 |
| CPTAC-3 stomach | GDC CPTAC-3, "Stomach" | same | same | same | 149 | GDC MSI status, GDC tumour grade. No EBV label in open data. No Lauren type (GDC diagnosis is "Adenocarcinoma, NOS" for all 149) | T3 |
| CPTAC-3 head and neck | GDC CPTAC-3, squamous, oral and larynx sites | same | same | same | 109 (107 with copy-number calls) | cBioPortal `ohnca_cptac_gdc` discrete copy number; GDC tumour grade. No HPV label (HPV-negative by design) | T3 |
| CPTAC-3 pancreas | GDC CPTAC-3, "Pancreas" | same | same | same | 141 (140 patients with copy-number calls) | cBioPortal `pancreas_cptac_gdc` discrete copy number; GDC tumour grade. All ductal, so no histology task | T3 |
| GSE39582 (CIT colon) | GEO GSE39582, GPL570 | Affymetrix U133 Plus 2 | no | no | mRNA only, 566 tumours | `mmr.status`, `cin.status` (CGH), `cimp.status` | T1 |
| ACRG stomach | GEO GSE62254, GPL570; Cristescu 2015 supplement MOESM30 | Affymetrix U133 Plus 2 | no | no | mRNA only, 300 tumours | MSI-h assay and EBV (191 tumours), Lauren type and differentiation (300) | T1 |
| CPTAC-2 colon (prospective) | GDC CPTAC-2 RNA-seq; cBioPortal `coad_cptac_2019` | RNA-seq, STAR counts | no (GDC has none) | miRNA-seq | mRNA plus miRNA, 105 | MSI status (105) | T1 |
| METABRIC | cBioPortal `brca_metabric` | Illumina HT-12 v3 | promoter RRBS only, not probes | no | mRNA only, 1,980 samples with mRNA | detailed histology (ductal 1,537, lobular 146 among the 1,980 samples with mRNA; 2,509 samples in all) | T1 |
| CGGA | cgga.org.cn mRNAseq_693, mRNAseq_325 | RNA-seq | 27K on 159 samples only | small array subset | mRNA only | WHO grade, IDH, 1p/19q (primary tumours, WHO II and III: 426 in the clinical files of mRNAseq_693 and mRNAseq_325; WHO II 232, WHO III 194; IDH mutant 289, wild type 104; codeleted 137, non-codeleted 254; checked from the clinical files on 2026-11-14, labels only) | T1, optional |

Checked and not used:
- CPTAC-3 LUAD (229 with all three) and LSCC (107): no matching TCGA task outside the circular r_luad_meth cluster; there is no
  TCGA LUSC set.
- CPTAC-3 GBM (200): our glioma tasks are TCGA LGG (grade 2 and 3); 191 of 200 CPTAC cases are glioblastoma.
- CPTAC-3 kidney (259): kipan needs 3 histologies; CPTAC has 222 clear cell, 9 papillary, 2 chromophobe. Also "used up" in v175.
- CPTAC-3 melanoma and AML: no TCGA set.
- CPTAC-2 breast and ovary: no methylation on GDC; breast PAM50 is mRNA-derived (circular).
- Head and neck EGFR amplification (d_hnsc_egfr): only 7 amplified tumours in CPTAC (below 10).
- Head and neck SOX2 is kept with 11 amplified tumours (just above 10; noisy, stated).
- SCAN-B and METABRIC PAM50: computed from the outside mRNA itself (circular). METABRIC is used only for lobular vs ductal.
- GSE36278 glioma: 450K only, so none of our five rows can run on it.

### 2.2 Three-omic tier (T3): the primary test set

Map rows from FREEZE_v217 (`docs/mech_v217/class_map_v217.json`, not changed): driver to ENET, epigenetic to L2C, expression to MRNA.
Classes come from the frozen class rule (PREREG_v217 section 1.1). Grade is expression (rule 3); CDKN2A, SOX2, CCND1 copy-number
calls are driver (rule 2); MSI and the UCEC and STAD molecular subtypes are epigenetic (rule 1).
Outside counts are on patients with all three omics (and copy-number calls where needed), after the label rules of 2.4.

| Task | TCGA set (group) | TCGA classes (n) | Class | Map row | Outside cohort and label | Outside classes scored (n) | Seen before |
|---|---|---|---|---|---|---|---|
| x_ucec_sub | ucec (design) | CN_HIGH 140, CN_LOW 102, MSI 92, POLE 64 | epigenetic | L2C | CPTAC-3 UCEC discovery, Dou 2020 `GENOMICS_SUBTYPE` (cBioPortal `ucec_cptac_2020`) | CN_LOW 43, MSI 24, CN_HIGH 20 (87). POLE 7 is under 10 and left out | yes: v85 to v137 external tests, v186 to v188; confirmatory MSI vs MLH1 in v213 and v216 |
| x_stad_msi | stad (design), 4 classes collapsed to MSI vs rest | CIN 202, MSI 59, GS 46, EBV 29 | epigenetic | L2C | CPTAC-3 stomach, GDC WXS `msi_status` | MSI 30, MSS 119 (149) | yes: CPTAC STAD MSI was an endpoint in v125, v132, v133 (source: `stad_cptac` metatable in `scripts/endpoints_v133.py`, older pipeline) |
| x_hnsc_cdkn2a | r_hnsc_cdkn2a (v217 panel) | del 158, not 348 | driver | ENET | CPTAC-3 head and neck, `ohnca_cptac_gdc` CNA, CDKN2A -2 vs rest | del 26, not 81 (107) | no (v133 HNSC endpoints were gene mutation calls, for example TP53, CDKN2A, FAT1; none were copy-number labels) |
| x_hnsc_sox2 | r_hnsc_sox2 (v217 panel) | amp 79, not 427 | driver | ENET | same, SOX2 2 vs rest | amp 11, not 96 (107) | same as above |
| x_hnsc_ccnd1 | m_hnsc_ccnd1 (v214) | amp 120, not 386 | driver | ENET | same, CCND1 2 vs rest | amp 30, not 77 (107) | same as above |
| x_paad_cdkn2a | d_paad_cdkn2a (v215 development) | del 49, not 127 | driver | ENET | CPTAC-3 pancreas, `pancreas_cptac_gdc` CNA, CDKN2A -2 vs rest | del 22, not 120 (142 samples, 140 patients; one sample per patient at build) | no (not in the v133 endpoint list) |
| x_ucec_grade | r_ucec_grade (v217 panel) | G3 255, G2 88, G1 61 | expression | MRNA | CPTAC-3 UCEC, GDC `tumor_grade` | G2 107, G1 72, G3 54 (233) | no (not in the v133 endpoint list) |
| x_stad_grade | r_stad_grade (v217 panel) | G3 220, G2 131 | expression | MRNA | CPTAC-3 stomach, GDC `tumor_grade` | G3 88, G2 43 (131). G1 10, G4 5, GX 3 not in the TCGA task, left out | no (not in the v133 endpoint list) |
| x_hnsc_grade | m_hnsc_grade (v214) | G2 298, G3 123, G1 62 | expression | MRNA | CPTAC-3 head and neck, GDC `tumor_grade` | G2 79, G1 19, G3 11 (109) | no (not in the v133 endpoint list) |
| x_paad_grade | f_paad_grade (held-out F) | G2 94, G3 48, G1 31 | expression | MRNA | CPTAC-3 pancreas, GDC `tumor_grade` | G2 98, G3 33 (131). G1 9 is under 10, G4 1, left out | no (not in the v133 endpoint list) |

Totals: 10 tasks, driver 4, epigenetic 2, expression 4, in 4 cohorts. The 4 head and neck tasks share the same 107 to 109 patients,
and the 2 UCEC tasks and the 2 stomach tasks share patients. Section 5.2 (S9) handles this.

Notes fixed now:
- x_ucec_sub uses the published Dou labels on the 95 discovery cases only. GDC MSI status agrees with Dou on 94 of 95 (one Dou
  CNV_low case is called MSI by GDC; label-to-label check, no omic used). The MSI collapse on all 239 UCEC cases is S5, a
  sensitivity only, because it shares patients with x_ucec_sub.
- x_ucec_grade: GDC lists all 239 UCEC cases as endometrioid, but Dou lists 12 discovery cases as serous. TCGA r_ucec_grade does
  include serous tumours in G3: GDC `primary_diagnosis` marks 92 of the 255 G3 cases and 2 of the 88 G2 cases as serous, clear cell or mixed (checked 2026-11-14, labels only). We do not filter by histology on either side. Stated as a limit.
- Class mix differs a lot (UCEC grade: TCGA 63 percent G3, CPTAC 23 percent). Macro-F1 is used, and the shift is part of what
  transfer means.
- Copy-number labels: TCGA labels are PanCanAtlas GISTIC thresholded calls from SNP6 arrays. CPTAC labels are the cBioPortal GDC
  discrete calls from WGS (GDC gene-level copy number is AscatNGS; the cBioPortal profile text says "Putative copy-number from GISTIC 2.0", values -2 to 2; the build
  records the `meta_cna.txt` text). Rates are close: HNSC CDKN2A deletion 24 vs 31 percent, CCND1 amplification 28 vs 24 percent,
  SOX2 10 vs 16 percent; pancreas CDKN2A 15 vs 28 percent (pancreas tumours are low purity). Label noise from the caller change is
  stated as a limit.

### 2.3 mRNA-only tier (T1): transfer loss only

Only the MRNA row (`mrna_only_lr`) is trained and scored. LE, ENET, XGB and L2C need methylation and miRNA and are reported as
"cannot run". T1 never enters the primary test.

| Task | TCGA set | Outside cohort and label rule | Outside classes (n) | Seen before |
|---|---|---|---|---|
| y_coad_cit | coadread (CIN 256, GS 40, MSI 51) | GSE39582 tumours: MSI = dMMR; CIN = pMMR and cin.status +; GS = pMMR and cin.status -; other rows dropped | CIN 295, MSI 75, GS 52 (422) | yes: GSE39582 was a training and test platform in v139 to v145 (endpoints there were older pipeline tasks; list not itemised here); MMR and CIMP vs MLH1 in v216 |
| y_coad_cptac2 | coadread, collapsed MSI vs rest | CPTAC-2 colon, cBioPortal `coad_cptac_2019` MSI_STATUS | MSI-H 24, MSS 81 (105 with label, all 105 also have mRNA in the 106 mRNA samples) | yes: CPTAC colon MSI in the v52 to v137 external tests and v125 |
| y_stad_acrg | stad, collapsed to EBV, MSI, other (CIN plus GS) | ACRG, MOESM30 sheet "Figure 1b top": EBV = 1, MSI-h assay = 1, else other | other 148, MSI 31, EBV 12 (191) | yes: EBV vs PD-L1 in v216 |
| y_stad_lauren_acrg | r_stad_lauren (Intestinal 151, Diffuse 58) | ACRG, MOESM30 sheet "Figure 1a", Lauren histology: 1 Intestinal, 2 Diffuse, 3 Mixed dropped | Intestinal 150, Diffuse 142 (292) | no |
| y_stad_grade_acrg | r_stad_grade (G3 220, G2 131) | ACRG, MOESM30 "Figure 1a" Differentiation: 2 Medium = G2; 1 Poor and 0 Undifferentiated = G3; 3 Well and missing dropped (mapping fixed now, a judgment) | G3 122, G2 111 (233) | no |
| y_brca_lob_metabric | r_brca_lobular (ductal 502, lobular 176) | METABRIC `CANCER_TYPE_DETAILED`: Breast Invasive Ductal Carcinoma vs Breast Invasive Lobular Carcinoma; mixed and other dropped | ductal 1,537, lobular 146 with mRNA (1,683) | no (METABRIC PAM50 was used in v139 to v141) |
| y_lgg_cgga_grade, y_lgg_idh_cgga, y_lgg_codel_cgga (optional) | lgg (G2 245, G3 263), m_lgg_idh, d_lgg_codel | CGGA primary WHO II and III gliomas; grade, IDH, 1p/19q from the CGGA clinical file | see 2.1 (CGGA counts verified) | no |

The CGGA files are reachable (clinical files read on 2026-11-14). The CGGA arm is in: mRNAseq_693 and mRNAseq_325 are pooled as one
cohort (RSEM-genes files, primary WHO II and III only; a repeated CGGA id is kept once). If the mRNA files fail to download at step 2,
the CGGA arm is dropped and logged before the freeze. It never affects any bar.

### 2.6 Final task list (fixed 2026-11-14, before any outside omic file is downloaded)

T3, primary test (10 tasks, 4 cohorts): x_ucec_sub, x_stad_msi, x_hnsc_cdkn2a, x_hnsc_sox2, x_hnsc_ccnd1, x_paad_cdkn2a, x_ucec_grade,
x_stad_grade, x_hnsc_grade, x_paad_grade. Driver 4, epigenetic 2, expression 4. Counts as in 2.2; the build may only remove a task by
rule 2.4.6 and logs it. Primary bar: p below 0.05 (testable with at least 6 tasks).
T1, mRNA-only (9 tasks): y_coad_cit, y_coad_cptac2, y_stad_acrg, y_stad_lauren_acrg, y_stad_grade_acrg, y_brca_lob_metabric,
y_lgg_cgga_grade, y_lgg_idh_cgga, y_lgg_codel_cgga. T1 never enters the primary.

### 2.4 Label rules (fixed now, applied by script, label-only)

1. One tumour sample per patient. If a patient has more than one tumour aliquot for an omic, take the first by sorted aliquot
   submitter id. The same choice for every omic and for the label where the label is per sample.
2. GDC MSI: a patient is MSI if every tumour WXS file says MSI, MSS if every file says MSS; mixed calls drop the patient.
3. GDC grade: `diagnoses.tumor_grade` of the primary diagnosis record. G1, G2, G3 kept as is; GX, G4, Unknown, "High Grade",
   "Not Reported" dropped.
4. Copy number: cBioPortal discrete value -2 is "del", 2 is "amp", everything else (including -1, 0, 1, and genes with no call
   in a profiled sample) is "not". Patients outside the `_cna` sample list are dropped.
5. Outside classes that are not classes of the TCGA task are dropped (patients removed).
6. Outside classes with fewer than 10 patients are dropped (patients removed). This is the v207 rule. A task needs at least
   2 classes and at least 60 patients after the drops, else it is dropped before the freeze and logged.
7. Collapsed tasks: predicted probabilities of merged TCGA classes are summed, then the argmax is taken. Merges: stad to MSI vs
   rest (x_stad_msi) or EBV, MSI, other (y_stad_acrg); coadread to MSI vs rest (y_coad_cptac2); ucec to MSI vs rest (S5 only).
8. Non-collapsed tasks: the prediction is the argmax over the TCGA classes. A prediction of a TCGA class that was dropped outside
   (for example POLE in x_ucec_sub) counts as wrong.
9. The label tables are written once to `data/transfer_v220/labels/` with their sha256, before any harmonised omic file exists.
   No outside label enters any harmonisation, feature or model choice.

### 2.5 Disclosure (goes into the paper)

- Every outside cohort except METABRIC lobular, ACRG Lauren and grade, CGGA, the CPTAC grade labels and the CPTAC copy-number
  labels was looked at in earlier phases with other models: CPTAC UCEC, stomach and colon MSI and subtype labels (v52 to v188),
  GSE39582 (v139 to v145, v216), ACRG EBV (v216). Those phases used older pipelines and none of the five v217 rows in their current
  form. The paper says this in one sentence.
- The two epigenetic T3 tasks (ucec, stad) are design sets, so their TCGA scores helped build the class map. Their outside scores
  are new data, but these two tasks are not independent of the map. S6 reports the primary statistic without them (descriptive).
- The task list in 2.2 and 2.3 was set after label counts were read (this file). No label was compared with any omic value or
  prediction. The class-size rule (10) is the earlier v207 rule, not a new one.

---

## 3. Harmonisation (fixed now)

All steps below are fitted on all outside tumours of the cohort that pass 2.4 rule 1 (not only labelled ones), with no label.
TCGA side: the stored sets in `data/raw/bench_v192/sets/<set>.npz` (mRNA = Xena PanCanAtlas EB++ RSEM, log2(x+1), gene
symbols; methylation = 450K probe-level beta, cg and rs ids; miRNA = PanCanAtlas EB-adjusted mature miRNA, log2(x+1), 743 names).

**3.1 mRNA.**
- CPTAC (GDC STAR augmented counts): value = log2(`tpm_unstranded` + 1); gene key = `gene_name`. If a symbol has several Ensembl
  ids, keep the one with the highest mean log2 TPM in the outside cohort.
- Affymetrix GPL570 (GSE39582, ACRG): series matrix values; log2(x + 1) only if the maximum is above 100 (same rule as the TCGA
  builder). A probe set counts for a gene if the gene is the only symbol in its `Gene symbol` field (probe sets that map to more
  than one gene are dropped). Gene value = the probe set with the highest mean in the outside cohort.
- METABRIC (Illumina HT-12, cBioPortal `data_mrna_illumina_microarray.txt`, a git LFS file of 689 MB; file name checked, fallback is the cBioPortal API): values as given, log2 rule
  as above; Hugo symbol key; duplicates by highest outside mean.
- CGGA: as given, log2 rule as above.
- Match by gene symbol to the TCGA set columns. Columns with a bare Entrez number in TCGA do not match and drop out.

**3.2 Methylation (T3 only).**
- CPTAC SeSAMe beta. EPIC v2 probe names lose their suffix (regex `_(TC|BC|TO|BO)[0-9]+$`); v2 replicate probes of one cg id are
  averaged.
- Keep cg probes present on both sides. Drop rs and ch probes.
- Drop a probe if more than 20 percent of outside tumours are missing it. Fill the remaining missing values with the outside
  probe median.
- TCGA betas come from the legacy Xena hm450 files, CPTAC betas from SeSAMe. The shift between the two pipelines is left to the
  scaling in 3.4. Stated as a limit.

**3.3 miRNA (T3 only).**
- CPTAC GDC BCGSC isoform quantification: sum `reads_per_million_miRNA_mapped` over isoforms whose `miRNA_region` is
  `mature,MIMAT...`; map MIMAT ids to mature names with the miRBase aliases file (all historical names); log2(RPM + 1).
- Keep names present on both sides. The miRBase version behind the TCGA names is read at build time from the name list and written to the harmonise log; the alias file covers old names.

**3.4 Per-cohort scaling (primary): moment matching.**
For every shared feature j: x'_ij = (x_ij - mean_out_j) / sd_out_j * sd_tcga_j + mean_tcga_j, where mean_out and sd_out are over
all outside tumours of the cohort and mean_tcga and sd_tcga are over all TCGA rows of the task set. A feature with sd_out = 0 is
set to mean_tcga_j. After the rows' own StandardScaler (fitted on TCGA) this equals a z-score inside the outside cohort, which is
the "cohort z" transform that won in v122.
Why not within-sample rank: it broke methylation (v122). Why not TCGA statistics alone: it broke a lung test (v180).
Known limit: when the class mix differs (UCEC grade, pancreas CDKN2A), per-cohort centring moves the class boundary. This is the
price of label-free scaling and is stated.

**3.5 Sensitivity scaling (S6, never decides): per-feature quantile mapping.** Each outside value is replaced by the TCGA value at
the same within-cohort quantile (TCGA empirical quantiles of that feature over the task rows, linear interpolation). Applied to the
same shared features. The fitted models are the same; only the outside input changes.

**3.6 Missing omics.** T3 is complete-case: only patients with all three omics (and the label source) are scored. T1 cohorts score
only the MRNA row. No omic is imputed for any patient.

**3.7 Feature universe and duplicate check.**
- Each row is trained on the TCGA features shared with that outside cohort (3.1 to 3.3), before the rows' own unsupervised
  prefilter. This is the only change to the frozen rows. Its cost is measured inside TCGA (S1b).
- Duplicate check: Pearson correlation of every outside mRNA profile with every TCGA profile of the task, on shared genes after
  scaling. Any pair above 0.98 stops the build for that cohort (none expected; CPTAC-3, CIT, ACRG, METABRIC and CGGA are not TCGA
  patients).

---

## 4. Rows and training

Rows are the v217 rows, unchanged in code and settings (PREREG_v217 section 2):

| Row | Code | Source function |
|---|---|---|
| LE | `late_equal` | `scripts/run_simple_baselines_v193.py` (per-omic tuned logistic heads, equal average) |
| ENET | `enet_concat` | same |
| XGB | `xgboost` (`tree_method='hist'`, `device='cuda'` on falcon A30, as v217) | same |
| L2C | `l2_concat` | same |
| MRNA | `mrna_only_lr` | `scripts/candidates_v204.py` via `scripts/pilot_harness_v204.py` |
Reported, not in the five-row set: `svm_rbf`, `late_stack`, `best_simple` (inner-CV pick).

- Training rows: all TCGA tumours of the matching set (the whole npz, no outer fold), with the frozen settings: unsupervised
  prefilter (median fill, top 20,000 variance per omic, fitted on all TCGA rows), ANOVA top-k and StandardScaler inside each
  pipeline, RandomizedSearchCV with 20 settings, inner StratifiedKFold(3, shuffle, seed 2026 + 0), SEED 2026.
- One fit per (TCGA set, outside cohort), because the shared features differ by cohort. The ucec fit for x_ucec_sub also predicts
  all 239 UCEC cases for S5. Fitted models are saved, so the S6 sensitivity needs prediction only.
- Scored once per task on the outside patients: macro-F1 = `f1_score(y, yhat, labels=<outside classes kept>, average='macro')`.
- New runner `scripts/transfer_fit_v220.py` imports `spaces()`, the late-fusion code and `mrna_only_lr` unchanged. It writes
  `artifacts/transfer_v220/<task>/<row>.npz` (outside ids, probabilities, class order). It has no path to
  `data/transfer_v220/labels/` and refuses to start unless `docs/FREEZE_v220.md` exists and its hash is in the ledger.
- Reproduction check (before the freeze, TCGA only): the runner in `--repro` mode trains on fold 0 training rows of each T3 TCGA set
  and scores fold 0 test rows with the full feature set. It must match the stored fold 0 macro-F1 of every CPU row within 1e-6 and
  of XGB within 0.01 (GPU histogram training is not bit exact). A miss is a bug to fix before the freeze, with no outside data
  involved.

---

## 5. Endpoints and bars

### 5.1 Primary endpoint (the only one that decides)
- Units: the T3 tasks that survive the build (expected 10).
- Per task t and row r in {LE, ENET, XGB, MRNA, L2C}: s_r(t) = outside macro-F1; best(t) = max over the five rows;
  regret_r(t) = best(t) - s_r(t).
- Statistic: T = mean over T3 tasks of regret_{M(class(t))}(t), with M = the frozen v217 map.
- Null: every distinct assignment of the class labels to the T3 tasks that keeps the number of tasks per class (exact enumeration;
  3,150 assignments for 4, 2, 4 tasks). p = (number of assignments with T_shuffled at or below T) / (number of assignments),
  the true assignment included. One-sided.
- **Bar: p below 0.05.** The bar is looser than v217 (0.01) because there are 10 tasks, not 23. The word "confirmed" is not used
  for this test in any case.
- **Testable** only if at least 6 T3 tasks survive and at least 2 classes have at least 2 tasks each. Otherwise the primary is
  reported as descriptive only (per-task table, mapped-row regret next to the shuffle mean, no p-value claim).

### 5.2 Secondary endpoints (always reported; never change the verdict)
- **S1 transfer loss per row.** L_r(t) = TCGA score (mean of stored folds 0 to 9, `artifacts/bench_v193/simple/<set>/folds.csv` and
  `artifacts/bench_v204/mrna_only_lr`) minus outside score. Mean per row over T3 tasks, with a Wilcoxon signed-rank p per row and a
  Friedman test across the five rows (does any row lose more than the others). For collapsed tasks the TCGA score is recomputed from
  stored out-of-fold probabilities with the same collapse (stored per-fold probabilities checked on 2026-11-14: simple rows `pred_fold0..9.csv` and MRNA `prob_fold0..9.npy` exist for all 16 T3 and T1 TCGA sets); if missing, that cell
  is "not available".
- **S1b feature-intersection cost (TCGA only).** Fold 0 score with full features minus fold 0 score with only the features shared
  with the cohort, per row and task, from the reproduction run. Separates "lost features" from "platform shift".
- **S2 mRNA-only tie.** D(t) = s_MRNA(t) - s_LE(t), outside and in TCGA, on T3 tasks. The tie "holds outside" if the mean outside D
  lies between -0.02 and +0.02 and its 95 percent bootstrap interval over tasks (10,000, seed 2026) contains 0. Also reported:
  MRNA minus the best of LE, ENET, XGB and L2C, and D by class (in TCGA, MRNA loses on epigenetic tasks).
- **S3 T1 mRNA transfer loss.** L_MRNA(t) for every T1 task, split by platform type (RNA-seq vs array). Descriptive.
- **S4 inner-CV pick outside.** Mean outside regret of `best_simple` (chosen by inner CV on TCGA) next to the mapped row and next to
  "always LE", "always ENET", "always XGB", "always MRNA", "always L2C". v217 showed the inner-CV pick was as good as the map; the
  paper must not claim the map beats cross-validation.
- **S5 UCEC MSI collapse.** The primary statistic with x_ucec_sub replaced by the ucec model collapsed to MSI vs rest on all 239
  UCEC cases (GDC MSI: MSI 73, MSS 166).
- **S6 sensitivity.** The primary statistic under quantile mapping (3.5); and without the two design-set tasks (descriptive, since
  the class shuffle needs 2 classes with 2 tasks).
- **S7 rank agreement.** Per task, Spearman between the TCGA order and the outside order of the five rows; mean over tasks, sign
  test vs 0.
- **S8 near-best share.** Share of T3 tasks where the mapped row is best or within 0.02 of best, next to the same share under the
  shuffles and in TCGA on the same tasks.
- **S9 shared patients.** Leave-one-cohort-out range of the primary p (drop all tasks of one cohort at a time; tasks that leave
  fewer than 2 classes with 2 tasks are marked "not computable").
- **S10 per-task table** with all eight rows, 95 percent paired bootstrap intervals over outside patients (10,000, seed 2026) for
  each row and for mapped row minus best other row, the class, the cohort, the TCGA score and the loss.

### 5.3 Power and feasibility
Simulation (`scripts/power_v220.py`, local copy; reads the v217 result table): new task score vectors are drawn by resampling
the v217 per-task five-row vectors within class, shrunk toward the overall mean by s, plus independent noise N(0, sigma) per row
(outside macro-F1 on 100 to 150 patients); exact class-shuffle test; 1,000 panels per cell; entries are the chance that p is
below 0.05.

| Tasks (driver, epi, expr) | distinct shuffles | sigma 0.02, s 0 | 0.02, 0.5 | 0.03, 0 | 0.03, 0.5 | 0.05, 0 | 0.05, 0.5 |
|---|---|---|---|---|---|---|---|
| 4, 2, 4 (planned) | 3,150 | 0.60 | 0.39 | 0.49 | 0.28 | 0.33 | 0.19 |
| 3, 2, 3 (two tasks lost) | 560 | 0.54 | 0.35 | 0.44 | 0.27 | 0.31 | 0.17 |
| 3, 1, 2 (six tasks) | 60 | 0.19 | 0.12 | 0.14 | 0.09 | 0.10 | 0.08 |

Reading: with 10 tasks the test has about a 20 to 60 percent chance to pass if the TCGA effect carries over, and less if transfer
adds more noise or shrinks the effect. A miss is therefore weak evidence against the claim. At 6 tasks the test is close to useless,
which is why the inferential primary needs at least 6 tasks and 2 classes with 2 tasks. Noise model assumption: per-row noise is
independent; real rows share patients, so differences between rows may be less noisy than this **[assumption]**.

No more T3 tasks are reachable without building new TCGA tasks outside the frozen design: the other CPTAC-3 cohorts have no matching
TCGA task (2.1). This is the main limit of the outside test and it is stated.

### 5.4 Verdict and wording (fixed now)
- **HOLDS OUTSIDE TCGA**: primary p below 0.05. Paper: "Trained on TCGA and scored once on 4 outside cohorts, the row named by the
  label class had lower regret than under shuffled classes (p = x, 10 tasks)."
- **NOT SHOWN OUTSIDE TCGA**: p at or above 0.05. Paper: "Outside TCGA the class-named row was not better than shuffled classes
  (p = x, 10 tasks; power about 0.2 to 0.6)." The TCGA claim stands as a TCGA result; the abstract does not say the rule
  transfers.
- **DESCRIPTIVE ONLY**: not testable under 5.1. Per-task table and transfer losses only.
- In every case: S1 to S10 are reported in full, and the transfer loss is a result in its own right.

### 5.5 No rescue
After FREEZE_v220: no change of task list, label rules, harmonisation, feature rule, rows, settings, seeds, device, metric,
statistic, null or bar. No dropping of a task for a low score. No new map. No switch of the headline to a secondary or to the
quantile variant. Allowed: crash fixes that change no setting, each logged with its commit; a task whose download or build fails is
dropped and logged with the reason before the freeze; after the freeze a failed fit is rerun with the same settings, never removed.

---

## 6. Build and run plan

### 6.1 Steps, places and commit points

| Step | What | Where | Compute | Commit or ledger |
|---|---|---|---|---|
| 0 | Lead review of this file. Commit as is: "v220 prereg". No AI co-author lines. | Deepmed2 repo | none | C0, before anything else |
| 1 | Label-only build `scripts/labels_transfer_v220.py`: GDC API (MSI, grade, case lists), cBioPortal API (`ohnca_cptac_gdc`, `pancreas_cptac_gdc` CNA; `ucec_cptac_2020` subtype; `coad_cptac_2019` MSI; `brca_metabric` histology), ACRG MOESM30 and GSE39582 header (already on ARC in `data/bio_v216/meta/`), CGGA clinical if reachable. Applies 2.4. Writes `data/transfer_v220/labels/*.tsv`, counts JSON, sha256. Prints counts only. | ARC login node (light API calls), tmux `mosaic_v220_dl` | minutes | E34, C1 (counts, hashes, any task dropped by rule 6) |
| 2 | Downloads to `<cluster-root>/data/transfer_v220/raw/`: GDC open files for the 4 CPTAC-3 cohorts (STAR counts, SeSAMe beta, miRNA isoform files; tumour aliquots of the case lists from step 1, POST to `https://api.gdc.cancer.gov/data` in chunks of 100 ids, one tar stream per chunk, md5 checked, resumable); CPTAC-2 colon STAR counts; METABRIC mRNA from the cBioPortal datahub; CGGA mRNA if reachable; miRBase aliases. GEO matrices and GPL570 annotation are already on ARC. | ARC login node, same tmux | about 15 to 20 GB **[estimate]**, a few hours of wall time | E35 |
| 3 | Stage from Deepmed2 to ARC in one tar stream: `f_paad_grade.npz`, `d_paad_cdkn2a.npz`, `d_lgg_codel.npz` (not on ARC now), stored fold scores and out-of-fold probabilities for all T3 and T1 TCGA sets, and the new scripts. Run from the Mac: `ssh deepmed2 'cd MOSAIC && tar cf - <list>' \| ssh arc 'tar xf - -C <cluster-root>'` (one ARC login). | Mac relay | minutes to an hour | none |
| 4 | Harmonisation `scripts/harmonise_transfer_v220.py` (section 3, label-free): writes `data/transfer_v220/<cohort>/{mrna,meth,mirna}_mm.npz` and `_qm.npz`, shared-feature lists, feature counts, duplicate-check report, sha256. Never opens the labels folder. | ARC tinkercliffs CPU: `sbatch -M tinkercliffs -A YOUR_ACCOUNT -p normal_q --qos=tc_normal_short -t 6:00:00`, 16 cores, 96 GB | 2 to 4 h | E35 (with step 2) |
| 5 | Reproduction and intersection-cost check (4, S1b): `transfer_fit_v220.py --repro` on fold 0 of the 10 T3 TCGA sets, full and shared features. Run the gpu-queue-pick skill first. | ARC falcon A30 (as v217: `-M falcon -p a30_normal_q --gres=gpu:a30:1 --qos=fal_a30_normal_short -t 6:00:00`, 16 cores, 64 GB) | 2 to 5 GPU-node-h | E36 |
| 6 | Scoring script `scripts/score_transfer_v220.py` (5.1, S1 to S10). `--tasks` has no default. Smoke test: on random labels it runs end to end; its exact-shuffle function, given the v217 per-task table, gives a p close to the v217 Monte Carlo p 0.00036 (it cannot enumerate 23 tasks exactly, so the smoke uses 100,000 Monte Carlo shuffles there). | local or ARC | minutes | with step 7 |
| 7 | Write `docs/FREEZE_v220.md`: final task list with counts, label sha256, harmonised file sha256, shared-feature counts per cohort and omic, reproduction result, sha256 of every v220 script. Copy to Deepmed2 and commit "v220 freeze". **This commit comes before any transfer fit and before any outside label is compared with any prediction.** Record the hash in the ledger. | Deepmed2 repo | none | E37, C2 |
| 8 | T3 transfer fits: 10 full-TCGA fits, predictions under moment matching and quantile mapping, models saved. Run gpu-queue-pick first; 3 to 4 jobs of 2 to 3 tasks, mixing big and small sets. | ARC falcon A30, `scripts/arc_transfer_v220.slurm` (copy of `arc_mech_v217.slurm` with the v220 runner; keeps the done-guards) | 2 to 4 GPU-node-h | E38 |
| 9 | T1 MRNA fits: 6 tasks plus up to 3 CGGA tasks. | ARC tinkercliffs CPU, normal_q, 8 cores, 32 GB | under 1 h | E39 |
| 10 | One scoring run. Write `docs/RESULT_v220_transfer.md` with the verdict and S1 to S10. Copy `artifacts/transfer_v220/` back to Deepmed2 in one tar stream. | ARC CPU or Deepmed2 | minutes | E40, C3 |

Guards:
- `labels_transfer_v220.py` writes labels; only `score_transfer_v220.py` reads them, and it refuses unless the FREEZE_v220 hash is in
  the ledger and every T3 and T1 prediction file listed in the freeze exists.
- `harmonise_transfer_v220.py` and `transfer_fit_v220.py` have no label path.
- No v219 file or job is touched. No other user's job is stopped or paused.
- No LLM API calls in this plan.

### 6.2 ARC etiquette
- ARC refused key logins after many quick logins on 2026-11-14. Each step above is one ssh call that runs a whole script (`ssh ... 'bash -s' < step.sh`). Never call ssh in a loop. Staging is one tar stream.
- Login: `ssh -o BatchMode=yes -o IdentitiesOnly=yes -i ~/.ssh/id_ed25519_arc falcon1.arc.vt.edu` (from a bash script; zsh does
  not split the key variable).
- Downloads and label API calls run on the login node in tmux `mosaic_v220_dl`. Model fits never run on the login node.
- Check `sinfo` and `squeue -u sajib` on the day for both clusters; queue waits are read with `gpuq.sh` before each submission and logged in `logs/gpu_queue_checks.md`.

### 6.3 Compute estimate

| Item | Unit cost | Count | Total |
|---|---|---|---|
| Downloads | | about 640 CPTAC-3 cases x 3 files, plus CPTAC-2 colon 105, METABRIC, CGGA | about 15 to 20 GB **[estimate]** |
| Harmonisation | | 1 CPU job | 2 to 4 h |
| Reproduction check, fold 0, full and shared features | 0.10 to 0.23 node-h per fit (one tenth of the v217 10-fold time) | 20 | 2 to 5 GPU-node-h |
| T3 full-TCGA fits (1.25 times a fold, all rows) | 0.13 to 0.29 node-h | 10 | 1.3 to 3 GPU-node-h |
| Quantile-mapping predictions | minutes (saved models) | 10 | under 0.2 h |
| T1 MRNA fits | 2 to 5 min | 6 to 9 | under 1 CPU-h |
| Scoring and bootstrap | minutes | 1 | minutes |
Total: about 4 to 9 GPU-node-hours on falcon A30 (the GPU is used by XGB only), about 3 to 5 CPU-hours on tinkercliffs, and a few
hours of download wall time.

### 6.4 Ledger rows (append in place on the server ledger; v219 holds E27 to E33)

| E | What |
|---|---|
| E34 | v220 label-only build: outside label tables, counts, sha256, tasks dropped by rule 2.4.6; GDC MSI vs Dou agreement (94 of 95 in the planning check) |
| E35 | v220 downloads (ARC login node) and label-free harmonisation (tinkercliffs job id): shared-feature counts, duplicate check |
| E36 | v220 reproduction and feature-intersection check on TCGA fold 0 (falcon job ids, pass or fail) |
| E37 | v220 freeze commit (docs/FREEZE_v220.md hash) |
| E38 | v220 T3 transfer fits and predictions, moment matching and quantile mapping (falcon job ids) |
| E39 | v220 T1 MRNA fits (tinkercliffs job ids; CGGA in or out) |
| E40 | v220 one scoring run: verdict, S1 to S10 |
| E41, E42 | reserved for crash-fix reruns with unchanged settings |

---

## 7. What this round cannot show

- Only 10 tasks can test the claim, in 4 cohorts, and 4 of them share the same head and neck patients. Power is 0.2 to 0.6.
- Only 2 epigenetic tasks, both MSI-related, both from design sets that helped build the map.
- No outside cohort has all three omics with the labels of the v217 driver panel beyond head and neck and pancreas.
- Copy-number labels come from a different caller and platform than the TCGA labels.
- Grade is read by different pathologists in different cohorts; ACRG grade is mapped from a differentiation scale.
- mRNA-only cohorts cannot test the claim at all; they only measure how the mRNA row travels across platforms.
- Methylation is 450K legacy beta on the TCGA side and SeSAMe EPIC beta outside; part of any methylation loss may be processing.

---

## 8. Answers to the planning questions in short

- Transfer tasks and counts: T3 10 tasks (x_ucec_sub 87, x_stad_msi 149, x_hnsc_cdkn2a 107, x_hnsc_sox2 107, x_hnsc_ccnd1 107,
  x_paad_cdkn2a 140, x_ucec_grade 233, x_stad_grade 131, x_hnsc_grade 109, x_paad_grade 131). T1 6 tasks (GSE39582 422, CPTAC-2
  colon 105, ACRG subtype 191, ACRG Lauren 292, ACRG grade 233, METABRIC lobular 1,683) plus optional CGGA.
- CPTAC-3 stomach: has all three omics (149) but only MSI and grade labels in open data; no EBV, no Lauren.
- Primary test: exact class-shuffle test of the mapped row's mean regret over the T3 tasks, p below 0.05.
- v137: TCGA to CPTAC fusion gain -0.070 and single-assay losses of about 0.12, caused by platform shift (symmetric in both
  directions, absent within TCGA), made worse at the time by a rank-transform bug.

---

## 9. Facts checked for this file (2026-11-14, metadata and label counts only)

- GDC API `/projects/CPTAC-3`, `/files` (data types Gene Expression Quantification, Methylation Beta Value, miRNA Expression
  Quantification, Gene Level Copy Number; access, platform, workflow, case ids, tissue type), `/cases` (disease type, primary site,
  tumour grade, primary diagnosis), `/files` WXS Aligned Reads `msi_status` field (metadata only; the BAM files were not touched).
  All omics files listed are open access. Workflows: STAR - Counts; SeSAMe Methylation Beta Estimation (EPIC 2,371 files, EPIC v2
  239); BCGSC miRNA Profiling; AscatNGS gene-level copy number.
- GDC API, CPTAC-2: RNA-seq 340 files and miRNA 310 files, no methylation and no gene-level copy number.
- cBioPortal API: study list for "cptac"; molecular profiles and clinical attributes of `ohnca_cptac_gdc`, `uec_cptac_gdc`,
  `pancreas_cptac_gdc`, `ucec_cptac_2020`, `coad_cptac_2019`; discrete CNA counts for CDKN2A, SOX2, CCND1, EGFR, MYC; counts of
  GENOMICS_SUBTYPE, MSI_STATUS, HISTOLOGIC_TYPE, HISTOLOGIC_GRADE_FIGO (`ucec_cptac_2020`), MSI_STATUS (`coad_cptac_2019`),
  CANCER_TYPE_DETAILED (`brca_metabric`). No stomach CPTAC study exists on cBioPortal.
- GEO series matrix headers (stopped before the data table): GSE39582 (mmr.status, cin.status, cimp.status counts and the
  MMR by CIN cross-table), GSE62254 (only tissue and patient fields).
- ACRG supplement MOESM30 (Cristescu 2015 supplementary file, 84 KB): sheet "Figure 1a" Lauren and Differentiation counts;
  sheet "Figure 1b top" MSI-h and EBV counts. Sheet layout of the copy already on ARC was listed in one ARC call.
- Deepmed2, read only: headers and label counts of stored TCGA sets (ucec, stad, coadread, lgg, hnsc, m_hnsc_grade, m_hnsc_ccnd1,
  f_paad_grade, d_paad_cdkn2a, d_hnsc_egfr, r_ucec_grade, r_stad_grade, r_hnsc_cdkn2a, r_hnsc_sox2, m_lgg_idh, d_lgg_codel,
  r_stad_lauren, r_brca_lobular, brca_tcga, r_paad_hist); ledger tail (last row E27, v219).
- ARC, read only, one call: file list of `data/bio_v216` (GSE39582, GSE62254, GSE36278 matrices, GPL570 annotation, ACRG
  supplement, UCEC tables) and of `data/raw/bench_v192/sets` (f_paad_grade, d_paad_cdkn2a, d_lgg_codel are missing there).
- Not reached: none left.

### 9b. Checks that closed the draft's unverified items (2026-11-14, metadata and labels only)
- cBioPortal `brca_metabric`: 1,980 samples with mRNA; ductal 1,537, lobular 146 among them. `data_mrna_illumina_microarray.txt` exists (LFS, 689 MB).
- cBioPortal `coad_cptac_2019`: 106 samples with mRNA; MSI-H 24 and MSS 81 all have mRNA.
- cBioPortal `ohnca_cptac_gdc_cna` and `pancreas_cptac_gdc_cna`: profile text "Putative copy-number from GISTIC 2.0".
- CGGA clinical files (mRNAseq_693, mRNAseq_325): primary WHO II/III 282 + 144; grade, IDH and 1p/19q counts in 2.1.
- GDC TCGA-UCEC `primary_diagnosis` for r_ucec_grade ids: 92 of 255 G3 and 2 of 88 G2 are serous, clear cell or mixed.
- Stored fold probabilities exist for all T3 and T1 TCGA sets (Deepmed2 `artifacts/bench_v193/simple`, `artifacts/bench_v204/mrna_only_lr`).
- `scripts/endpoints_v133.py`: HNSC endpoints are mutation genes, PAAD is KRAS; no copy-number or grade endpoint.

---

## 10. Amendments made before the freeze (2026-11-14, no model fit, no outside label compared with any prediction)

- **A1 duplicate check (3.7).** The rule "Pearson correlation of outside and TCGA profiles after scaling above 0.98" flagged four head and neck pairs at 0.980, and unrelated pairs in other cohorts reached 0.96 to 0.98, because gene means dominate a profile. No patient is repeated. The stop rule is now applied to per-gene z-scored profiles (gene means and spreads removed; a repeated patient stays near 1). The literal value is still computed and reported next to it. Threshold unchanged (0.98). Done before any fit.
- **A2 label build place.** The label-only build (step 1) ran on the Mac with the same public APIs, not on the ARC login node. Output and hashes are in docs/transfer_v220/.
- **A3 sample choice (2.4 rule 1).** Implemented as: the first tumour sample (sorted sample id) that has all three omics; then, per omic, the first file by sorted aliquot id. Same choice for every omic.
- **A4 counts that differ from the draft.** UCEC patients with all three omics: 238 (draft 239), so S5 has MSI 72 and MSS 166. METABRIC with mRNA: ductal 1,537, lobular 146. All 10 T3 and 9 T1 tasks pass rule 2.4.6.
- **A5 miRNA names.** TCGA names are matched to MIMAT ids with miRBase mature.fa (current release); unmatched TCGA names drop out. Counts are in the harmonisation report.
- **A6 METABRIC and CGGA.** Genes with a missing value in any sample are left out (METABRIC, CGGA). CGGA mRNAseq_693 and mRNAseq_325 are pooled (RSEM-genes files), primary WHO II and III only.
- **A7 code smoke.** `scripts/transfer_fit_v220.py --smoke` runs the fit path with TCGA rows standing in for outside rows (no outside prediction is made); the real fits start only after the freeze commit.
- **A8 reproduction misses (decided 2026-11-18, before the freeze).** Of 10 T3 sets, 8 reproduce the stored fold 0 exactly on all five rows. Two rows differ. (a) x_paad_cdkn2a XGB (0.077): the stored d_paad_cdkn2a scores came from Deepmed2 on CPU. A CPU rerun on ARC gives exactly the stored value (difference 0), so this is a device effect. (b) x_hnsc_grade ENET (0.0072): a CPU rerun reproduces the stored ENET exactly, and gives an XGB value 0.012 below the stored one (the stored XGB was made on cuda), so both differences are device effects. Decision by the lead: accept both, keep XGB on cuda for all transfer fits (the v217 map used cuda XGB), no seed or solver change. In the result, small ENET and XGB differences are read with this run-to-run scale in mind (about 0.007 for ENET on a 3-class set, about 0.01 to 0.08 for XGB across devices).
