# Pre-registration v217: expanded mechanism panel (A1) and spike-in simulation (A4)

Status: DRAFT for lead review, written 2026-11-12. Not committed. Label-only check run 2026-11-12: see section 8 (panel NOT TESTABLE under the rules below; nothing was built or frozen).
Planner only. No model was fit. No new label was compared with any omic. No server file was changed.

Read before writing: docs/PAPER_PLAN_analysis.md (section 4, A1 and A4; section 7), docs/PLAN_v214_biology_routing.md,
docs/RESULT_v214_biology_routing.md, docs/PLAN_v215_new_method.md, docs/RESULT_v215_new_method.md, docs/STATUS_v215.md,
docs/F_RESULT_v208.md, docs/PREREG_bio_v216.md, docs/RESULT_bio_v216.md, docs/STATUS_bio_v216.md, docs/EXPERIMENT_LEDGER.md (tail),
docs/mech_v214/ (label_check.json, label_check2.json, overlap_v214.py, check2_v214.py), scripts/check_labels_v214.py,
scripts/bio_l1_v212.py, poster/figs_v2/make_figs_v2.py, poster/figs_v2/data/fig_mechanism_table.csv, scripts/arc_mech_v214.slurm,
scripts/arc_dose_v215.slurm. One read-only listing of the ARC folder (no file opened).

Label counts marked "verified" come from the v214 label-only checks (docs/mech_v214/label_check*.json): labelled primary tumours with
all three omics in data/pretrain_v198, before the builder's final intersection. They were label counts only; no omic value was read
against them. Everything else is marked **[unverified]** and must be checked by the label-only step (section 6, step 2) before the
task list is frozen.

---

## 0. Short answer

- One primary endpoint: on about 30 new TCGA label tasks, the mechanism class read from the label definition picks a row of the
  benchmark whose regret is lower than under shuffled classes. Frozen bar: one-sided class-shuffle p below 0.01, on the new tasks alone.
- The class-to-row map is not chosen on the new tasks. It is fixed by a written rule from the 24 earlier tasks (old 9 cancer sets
  plus the 15 v214 tasks), computed and committed before any new task is built.
- Secondary (never decides pass or kill): methylation share vs multi-omic gain, Spearman at least 0.5 on the new non-circular tasks;
  pooled analyses over old, v214 and new tasks; the v214 map on v214 plus new tasks; a map-free leave-one-task-out test.
- Why this design: the v216 tests of continuous label-free mechanism scores failed (B2 core methylation score AUC 0.499; B6 silencing
  index vs gain rho 0.32 to 0.36, bar 0.5). The class claim is the one left to test, so it gets the single primary endpoint.
- Panel target: 10 driver, 10 epigenetic, 10 expression-program tasks over about 15 cancers. Honest expectation: driver and expression
  fill to 10; epigenetic reaches about 5 to 8, and most of those are methylation clusters, which are circular for the methylation input.
  This is the main weakness of the design and section 1.6 says how it is handled.
- Power (simulation from the v214 per-task regrets, section 3.5): with 10, 6 and 10 tasks, chance of p below 0.01 is 0.81 to 0.95 if the
  map transfers with 50 to 0 percent shrinkage of the v214 class effect; 0.34 to 0.55 if the true effect is only as large as what the
  original v214 map achieved (p 0.027 there). So the honest range is about 35 to 90 percent.
- A4 spike-in: 3 real cohorts, random classes, one of three mechanisms planted at 4 strengths tied to real effect sizes, the same rows,
  108 synthetic tasks plus 9 null tasks. Pass: the mapped row is best or within 0.005 of best in at least 80 percent of cells above chance.
- Compute: about 40 to 75 CPU worker-hours for the panel, about 60 to 110 for A4, on ARC tinkercliffs CPU. Build on Deepmed2 (the
  omics store is not on ARC).

---

## 1. The expanded panel

### 1.1 Class rule (copied unchanged from PLAN_v214 section 2.1; frozen at commit 828bc81)
1. **Epigenetic.** The label is defined by DNA methylation (a methylation cluster, CIMP, or the methylation of one promoter), by
   mismatch-repair failure (MSI), by EBV, or by a mutation whose main known effect is a genome-wide methylation change (IDH1 or IDH2).
   A multi-class label goes here if any class is defined this way.
2. **Driver.** The label is defined by one named gene: a high-level focal amplification (GISTIC value 2), a two-copy deletion
   (GISTIC value -2), a fusion that involves the gene, or a promoter mutation that switches the gene on (TERT). A multi-class label goes
   here if at least half of its classes are defined this way.
3. **Expression program.** The label is a histology, a grade, a Gleason score, or a cluster of mRNA expression, with no single
   defining gene.
4. **Outside the panel.** Point-mutation labels that change a protein but not the amount of its mRNA (TP53, KRAS, PIK3CA, BRAF V600E),
   stage, survival, viral labels other than EBV. Also outside, by the same rule (they fit none of rules 1 to 3): arm-level copy-number
   calls, copy-number clusters, miRNA clusters, protein clusters, anatomic site.

The rule uses only what the label is. No score, no feature, no count enters the class. Tasks that need prior knowledge to place are
marked "(marked)" in the tables, as in v214.

### 1.2 Size, coverage and cap rules
Same as v214 unless stated:
- Primary tumours (sample code 01); one sample per patient; all three omics (mRNA, miRNA, 450K methylation) measured in data/pretrain_v198.
- Classes under 25 patients are dropped. A task needs n at least 150 and at least 2 classes after the drop.
- Label cleaning from label names only (GISTIC "amp" = 2 vs all else; "del" = -2 vs all else; patients with no call left out;
  "Unknown", "NA", "[Not Available]", "GX" and similar dropped). Multi-class labels keep their published classes.
- **Tier A:** share of labelled patients with all three omics at least 0.90 (v214 rule).
- **Tier B (new, pre-registered here):** coverage 0.65 to 0.90. Tier B is used only to fill a class that tier A cannot fill to 10
  (rule 1.5). Reason: the 0.90 rule removes BRCA, STAD, UCEC, LUAD and (probably) LUSC, and with them most of the remaining
  methylation-defined labels. Tier B tasks are flagged and a tier-A-only sensitivity row is always reported.
- Caps for the v217 panel: at most 3 tasks per cancer and at most 2 tasks per class per cancer.
- Ceiling rule (fixed now, from F practice): a label already called near-trivial in an earlier plan stays out (ESCA squamous vs
  adenocarcinoma; HNSC HPV is outside by rule 4 anyway).

### 1.3 Overlap check against every earlier task
A candidate is dropped if its Cramér's V is 0.5 or more with any label already used with omic data in the same cancer, computed on the
patients that have both labels (at least 50 shared patients, else not computable and the task stays). Labels "already used" are:
- old 10 sets: brca, brca_tcga (PAM50), lgg (grade), kipan (histology), ucec, stad, coadread, prad (ETS classes), hnsc (mRNA cluster), rosmap;
- F 11: f_thca_hist, f_thca_cna, f_lihc_grade, f_lihc_cna, f_sarc_hist, f_sarc_tp53, f_paad_grade, f_paad_tp53, f_blca_tp53, f_cesc_grade, f_cesc_pik3ca;
- v214 15: m_hnsc_ccnd1, m_blca_cdkn2a, m_prad_pten, m_lihc_myc, m_lgg_tert, m_lgg_idh, m_pcpg_meth, m_thca_meth, m_lihc_meth, m_hnsc_meth,
  m_blca_pap, m_prad_gleason, m_kirp_type, m_hnsc_grade, m_thca_mrna;
- v215 development 6: d_hnsc_egfr, d_blca_e2f3, d_prad_rb1, d_paad_cdkn2a, d_lgg_codel, d_lihc_8p (baselines were run on all six, so they are seen);
- labels compared with omics in the v213 and v216 biology work: LGG IDH and the methylation PC1 groups, MSI and EBV classes (already old labels).
Within the v217 panel the same V below 0.5 rule holds between any two tasks of the same cancer; the later task in list order is dropped.
Two-class labels use V as is; for the 2 by 2 case this equals the absolute phi.

**Reuse of the v215 q_* panel.** The 14 q_* tasks were counted (labels only) and never built or scored, so their labels are unseen and may
be reused. Reused here: q_hnsc_cdkn2a, q_blca_ccnd1, q_prad_myc, q_cesc_sox2, q_sarc_cdkn2a (driver), plus q reserves HNSC SOX2, SARC RB1,
ESCA CDKN2A and BLCA MDM2/RB1/FGFR1 as main or reserve. Not reusable for this panel: q_prad_cna, q_hnsc_3p, q_pcpg_1p, q_paad_18q
(arm calls and copy-number clusters are outside by rule 4), q_hnsc_hpv (viral, rule 4), q_blca_kmt2d, q_lihc_ctnnb1, q_thca_braf
(point mutations, rule 4). The six d_* labels are seen and are excluded.

Disclosure, not exclusion: the same patients carry earlier labels in every cancer except LUSC [unverified]; methylation and mRNA
clusters in TCGASubtype were v199 bank pretraining targets for a dropped method.

### 1.4 Candidate tasks, in fill order
Set names start with `r_` (new names, so fold files are fresh and depend on labels only).
"Circ." = the label is defined from one of our input omics (circular).

#### Driver (target 10)
| # | Set | Cancer | Label source and column | Classes (expected n, all 3 omics) | Tier | Class reason and reference | Circ. | Status |
|---|---|---|---|---|---|---|---|---|
| D1 | r_hnsc_cdkn2a | HNSC | cBioPortal hnsc_tcga_pan_can_atlas_2018 GISTIC, CDKN2A (Entrez 1029), -2 vs rest | del 158, not 348 (506), cov 0.98 | A | one locus deleted (9p21); TCGA HNSC 2015 (Lawrence et al.), GISTIC (Beroukhim 2010) | no | verified |
| D2 | r_hnsc_sox2 | HNSC | same, SOX2 (6657), 2 vs rest | amp 79, not 427 (506), 0.98 | A | focal 3q26 amplification of one lineage gene; Bass et al. 2009 (SOX2 amplified in squamous cancers) | no | verified |
| D3 | r_blca_ccnd1 | BLCA | blca_tcga_pan_can_atlas_2018 GISTIC, CCND1 (595), 2 vs rest | amp 45, not 356 (401), 0.98 | A | focal 11q13 gain; Robertson et al. 2017 (TCGA BLCA) | no | verified |
| D4 | r_prad_myc | PRAD | prad PanCanAtlas GISTIC, MYC (4609), 2 vs rest | amp 39, not 445 (484), 0.99 | A | focal 8q24 gain; TCGA PRAD 2015 (Abeshouse et al.) | no | verified |
| D5 | r_cesc_sox2 | CESC | cesc PanCanAtlas GISTIC, SOX2, 2 vs rest | amp 42, not 248 (290), 0.99 | A | focal 3q26 gain; TCGA CESC 2017 (Burk et al.); Bass 2009 | no | verified |
| D6 | r_sarc_cdkn2a | SARC | sarc PanCanAtlas GISTIC, CDKN2A, -2 vs rest | del 37, not 213 (250), 0.99 | A | 9p21 deletion; Abeshouse et al. 2017 (TCGA SARC) | no | verified |
| D7 | r_lgg_cdkn2a | LGG | lgg PanCanAtlas GISTIC, CDKN2A, -2 vs rest | del 55, not 451 (506), 0.99 | A | 9p21 deletion; Ceccarelli et al. 2016; Brat et al. 2015 | no | verified; overlap with m_lgg_idh, m_lgg_tert, d_lgg_codel to check |
| D8 | r_esca_cdkn2a | ESCA | esca PanCanAtlas GISTIC, CDKN2A, -2 vs rest | del 71, not 109 (180), 0.99 | A | 9p21 deletion; TCGA ESCA 2017 (Kim et al.) | no | verified; tracks histology (squamous), stated |
| D9 | r_sarc_rb1 | SARC | sarc PanCanAtlas GISTIC, RB1 (5925), -2 vs rest | del 37, not 213 (250), 0.99 | A | 13q14 deletion of one gene; Abeshouse 2017 (RB1 loss in leiomyosarcoma) | no | verified; V with f_sarc_hist and D6 to check |
| D10 | r_esca_myc | ESCA | esca PanCanAtlas GISTIC, MYC, 2 vs rest | amp 39, not 141 (180), 0.99 | A | 8q24 gain; Kim 2017 | no | verified |

Driver reserves, in order (same tier and caps apply): BLCA MDM2 amp (36 of 401), HNSC MYC amp (48 of 506), BLCA RB1 del (36 of 401),
BLCA FGFR1 amp (33 of 401), HNSC FGFR1 amp (33 of 506), LGG EGFR amp (39 of 506; expect V near 0.5 with IDH), SARC CDK4 amp (44 of 250;
expect V at or above 0.5 with f_sarc_hist, since CDK4 and MDM2 co-amplify in dedifferentiated liposarcoma), LIHC CCND1 amp (25 of 357;
at the size bar) (all verified counts); THCA TERT promoter mutant vs wild type (thca_tcga_pub TERT_PROMOTER_MUTATION; driver (marked) as
LGG TERT in v214; n of wild type not in the check) **[unverified]**.
Tier B driver reserves: BRCA ERBB2 amp (76 of 757, cov 0.71, V 0.47 with PAM50 in the v214 check), STAD ERBB2 amp (48 of 365, cov 0.83),
UCEC MYC amp (41 of 411, cov 0.79), LUSC SOX2 amp and LUSC CDKN2A del **[unverified counts and coverage]**.

#### Epigenetic (target 10; expected 5 to 8)
| # | Set | Cancer | Label source and column | Classes (expected) | Tier | Class reason and reference | Circ. | Status |
|---|---|---|---|---|---|---|---|---|
| E1 | r_cesc_meth | CESC | TCGA CESC 2017 methylation clusters (CIMP-high, CIMP-intermediate, CIMP-low); cBioPortal study of that paper, column METHYLATION_CLUSTER or similar | about 3 classes, n up to 290 | A | defined by methylation; Burk et al. 2017 | yes (meth) | **[unverified study id, column, counts]** |
| E2 | r_blca_meth | BLCA | Robertson 2017 methylation clusters; cBioPortal blca_tcga_pub_2017 | n up to 401 | A | defined by methylation; Robertson 2017 | yes | **[unverified column exists]** |
| E3 | r_esca_meth | ESCA | TCGA ESCA 2017 methylation clusters; cBioPortal esophagogastric 2017 study | n up to 180 | A | defined by methylation; Kim 2017 | yes | **[unverified]**; V with D8 and D10 to check |
| E4 | r_sarc_meth | SARC | TCGA SARC 2017 methylation clusters; cBioPortal sarc_tcga_pub | n up to 250 | A | defined by methylation; Abeshouse 2017 | yes | **[unverified]**; expect V near or above 0.5 with f_sarc_hist |
| E5 | r_paad_meth | PAAD | TCGA PAAD 2017 methylation clusters; cBioPortal paad_tcga_pub | n up to 176 | A | defined by methylation; Raphael et al. 2017 | yes | **[unverified]**; classes may fall under 25 |
| E6 | r_lgg_meth | LGG | TCGASubtype Subtype_DNAmeth (LGm1 to LGm6) | LGm2 248, LGm3 121, LGm5 45, LGm1 45, LGm6 27 (LGm4 23 dropped); n 486, cov 0.99 | A | defined by methylation; Ceccarelli 2016 | yes | counts verified; expect V above 0.5 with m_lgg_idh (LGm1 to LGm3 are IDH mutant), so it will likely drop |
| E7 | r_luad_meth | LUAD | TCGA LUAD 2014 methylation (CIMP-high, intermediate, low); cBioPortal luad_tcga_pub | n up to about 230 | B (cov 0.87) | defined by methylation (CIMP); TCGA LUAD 2014 (Collisson et al.) | yes | **[unverified]** |
| E8 | r_lusc_meth | LUSC | TCGA LUSC 2012 methylation clusters; cBioPortal lusc_tcga_pub | n small | B | defined by methylation; TCGA LUSC 2012 (Hammerman et al.) | yes | **[unverified; 2012 cohort mostly 27K, may fail n]** |
| E9 | r_brca_meth | BRCA | TCGASubtype BRCA Subtype_DNAmeth, or brca_tcga_pub 2012 methylation clusters | n on 450K only | B (cov 0.70) | defined by methylation; TCGA BRCA 2012 | yes | **[unverified]**; V with old brca and brca_tcga (PAM50) to check |
| E10 | r_ucec_meth | UCEC | ucec_tcga_pub METHYLATION_CLUSTER | 2: 69, 3: 60, 1: 58, 4: 57 (244), cov 0.68 | B | defined by methylation; Kandoth et al. 2013 | yes | counts verified; expect V above 0.5 with old ucec (MSI, MLH1 silencing), likely drops |
| E11 | r_stad_cimp | STAD | stad_tcga_pub CIMP_CATEGORY | n up to 343, cov about 0.83 | B | CIMP; TCGA STAD 2014 (Bass et al.) | yes | **[unverified]**; expect V above 0.5 with old stad (EBV-CIMP, MSI), likely drops |

Non-circular epigenetic labels that could have entered are all used or blocked: LGG IDH (m_lgg_idh), MSI and EBV (old ucec, stad,
coadread), LGG MGMT promoter methylation (V 0.55 with IDH in the v214 check), colorectal CIMP (coverage 0.65, few 450K calls), MSI-H in
other cancers (all under 25 patients, v214 section 2.6), PCPG SDHx hypermethylator (V with m_pcpg_meth expected high; also mutation
counts **[unverified]**). So the epigenetic class here will be almost all circular. See 1.6.

#### Expression program (target 10)
| # | Set | Cancer | Label source and column | Classes (expected n) | Tier | Class reason and reference | Circ. | Status |
|---|---|---|---|---|---|---|---|---|
| X1 | r_lihc_mrna | LIHC | TCGASubtype LIHC Subtype_mRNA (taskbank_v199 LIHC:Subtype_mRNA) | 1: 61, 4: 50, 5: 38, 3: 33 (182), cov 0.98 | A | mRNA cluster; TCGA LIHC 2017 (Ally et al.) | yes (mRNA) | verified (v214 reserve); V with m_lihc_meth and m_lihc_myc to check |
| X2 | r_cesc_hist | CESC | cesc PanCanAtlas SUBTYPE: squamous vs adenocarcinoma | squamous 229, adeno 43 (272), cov 1.00 | A | histology; Burk 2017 | no | verified; V with f_cesc_grade and E1 to check |
| X3 | r_lgg_hist | LGG | CDR histological_type (astrocytoma, oligodendroglioma, oligoastrocytoma) | 193, 189, 127 (509), cov 0.99 | A | histology (WHO 2007 morphology) (marked: oligodendroglioma is tied to 1p/19q codeletion under WHO 2016, Louis et al. 2016) | no | verified (v214 reserve); V with d_lgg_codel to check, may drop |
| X4 | r_lgg_mrna | LGG | TCGASubtype LGG Subtype_mRNA (LGr1 to LGr4) | LGr3 223, LGr1 120, LGr2 86, LGr4 77 (506), cov 0.99 | A | mRNA cluster; Ceccarelli 2016 | yes | verified; V with m_lgg_idh and X3 to check (LGr4 is mostly IDH wild type) |
| X5 | r_blca_mrna | BLCA | Robertson 2017 mRNA subtypes (luminal-papillary, luminal-infiltrated, luminal, basal-squamous, neuronal); blca_tcga_pub_2017 | n up to 401; neuronal likely under 25 | A | mRNA cluster; Robertson 2017 | yes | **[unverified]**; V with m_blca_pap to check |
| X6 | r_paad_mrna | PAAD | PAAD 2017 mRNA subtype (Moffitt basal-like vs classical); paad_tcga_pub | n up to 176 | A | mRNA cluster; Moffitt et al. 2015; Raphael 2017 | yes | **[unverified]**; V with f_paad_grade to check |
| X7 | r_kirp_mrna | KIRP | TCGASubtype KIRP Subtype_mRNA | n at most about 160 | A | mRNA cluster; Linehan et al. 2016 | yes | **[unverified; did not pass the v214 size filter, likely fails]** |
| X8 | r_luad_mrna | LUAD | TCGASubtype LUAD Subtype_mRNA (TRU, PP, PI) | n up to about 450 on 450K | B (cov 0.87) | mRNA cluster; Wilkerson et al. 2012; TCGA LUAD 2014 | yes | **[unverified]** |
| X9 | r_ucec_hist | UCEC | CDR histological_type: endometrioid vs serous | n up to 415, cov 0.78 | B | histology; Kandoth 2013 | no | **[unverified counts]**; V with old ucec to check (serous is close to CN-high) |
| X10 | r_stad_lauren | STAD | stad_tcga_pub LAUREN_CLASS (intestinal, diffuse, mixed) | n up to 343, cov 0.83 | B | histology (Lauren 1965); TCGA STAD 2014 | no | **[unverified]**; V with old stad (GS is enriched for diffuse) to check |
| X11 | r_lusc_mrna | LUSC | TCGASubtype LUSC Subtype_mRNA (basal, classical, primitive, secretory) | **[unverified]** | B | mRNA cluster; Wilkerson et al. 2010 | yes | **[unverified]** |
| X12 | r_brca_lobular | BRCA | CDR histological_type: infiltrating ductal vs infiltrating lobular | n on 450K only | B | histology (marked: lobular is tied to CDH1 loss, Ciriello et al. 2015) | no | **[unverified]**; V with PAM50 to check |
Expression reserves (tier A first): PAAD histology ductal vs other (146 vs 25, at the bar, verified), THCA BRAF-like vs RAS-like
(thca_tcga_pub BRAFV600E_RAS; an mRNA score, circular; V with f_thca_hist expected high) **[unverified]**.

### 1.5 Fill rule (applied by a script, once, after the label-only check; then frozen)
1. Run the label-only check (counts, coverage, V) on every candidate and reserve above. No omic value is read.
2. Walk each class list in the order given: main rows first, then that class's reserves. Keep a task if it passes 1.2 (size, coverage
   tier, caps) and 1.3 (V against earlier labels and against tasks already kept). Tier A rows and reserves come before tier B rows.
3. Stop a class at 10 kept tasks. If a class ends below 10, it stays below 10. No new candidate may be added after this file is committed.
4. Write `docs/mech_v217/task_list_v217.json` (task, class, tier, circular flag, counts, max V and with what) and commit it together with
   the class-to-row map (3.2) as `docs/FREEZE_v217.md` **before any set is built**.
Expected outcome from the verified counts and my guesses at V: driver 10, expression 9 to 11 (cap at 10), epigenetic 4 to 7.
Cancers expected: HNSC, BLCA, PRAD, CESC, SARC, LGG, ESCA, LIHC, PAAD, KIRP, LUAD, LUSC, UCEC, STAD, BRCA (up to 15).

### 1.6 Circular labels and how they are treated
- Driver tasks are GISTIC calls. Copy number is never an input, so they are not circular. Histology tasks are not circular.
- Methylation clusters (epigenetic) are circular for methylation; mRNA clusters (expression) are circular for mRNA.
  Circularity helps the row that uses the defining omic most, which is the kind of row the map would send that class to. So circular
  tasks make the class signal look stronger than biology alone would.
- Treatment, fixed now: (a) the primary test uses all kept tasks, as v214 did, so the results pool; (b) the same test on the
  non-circular subset is always reported, and the wording gate in 4.3 uses it; (c) every per-task table carries the circular flag;
  (d) the secondary Spearman uses non-circular tasks only.
- Because the epigenetic class will be almost all circular, a pass of the primary with a failed non-circular check must be worded as
  "the class predicts the winning row; for epigenetic labels this rests on methylation-defined clusters". This is said in the paper.

---

## 2. Rows, folds, metric (identical to v214 so results pool)

| Row | Code | Command |
|---|---|---|
| LE (tuned late fusion) | `late_equal` | `python3 scripts/run_simple_baselines_v193.py --dataset r_x --device <same as v214> --max-folds 10` |
| ENET | `enet_concat` | same run |
| XGB | `xgboost` | same run (`tree_method='hist'`) |
| L2C | `l2_concat` | same run |
| MRNA | `mrna_only_lr` | `python3 scripts/pilot_harness_v204.py --method mrna_only_lr --datasets r_x --folds 10` |
Reported, not in the five-row set: `svm_rbf`, `late_stack`, `best_simple` (inner-CV pick), all written by the same run.

- Folds: `bench_data_v193.folds(name, y)`, 5 x 5 repeated stratified, seed 2026; folds 0 to 9 are scored. Fresh fold files, labels only.
- Metric: macro-F1 per fold; s_r(t) = mean over folds 0 to 9. best(t) = max over the five rows. regret_r(t) = best(t) - s_r(t).
- **Device [unverified]:** PLAN_v214 says CPU, but `scripts/arc_mech_v214.slurm` runs `--device cuda` on falcon A30. Before the freeze,
  read the v214 run logs (`logs/v214_*.log` on ARC and Deepmed2) and record which device each v214 task used. v217 uses that same device for
  every task. If v214 mixed devices, use CPU and say so. Only XGB is affected.
- Methylation share (for the secondary endpoint): `scripts/bio_l1_v212.py` copied as `scripts/share_v217.py`, unchanged in method
  (one-vs-rest L1 logistic, top-variance 2000 mRNA, 2000 gene-level promoter methylation, 300 miRNA, C by inner 3-fold CV on fold 0
  training rows, folds 0 to 9). Share = sum of absolute methylation weights over all absolute weights, mean over folds, then mean over
  classes (as in the poster table). Gain = s_LE / s_MRNA (macro-F1 ratio). Run on the 15 v214 tasks and the new tasks.

---

## 3. Endpoints, tests and power

### 3.1 Units
A task is the unit. Only the new kept tasks enter the primary test.

### 3.2 The class-to-row map (fixed by rule now, computed before the freeze)
Rule: for each class c, the map row M(c) is the row with the lowest mean regret over the earlier tasks of class c. Earlier tasks:
the 9 old cancer sets (classes as in poster/figs_v2/make_figs_v2.py MECHOF: prad driver; ucec, stad, coadread epigenetic; hnsc, kipan,
lgg, brca, brca_tcga expression; rosmap left out) and the 15 v214 tasks (frozen v214 classes). Regret is over the five rows, from
stored fold scores (artifacts/bench_v193/simple/<set>/folds.csv and artifacts/bench_v204/mrna_only_lr), folds 0 to 9. If l2_concat is
missing for an old set **[unverified]**, that set's regret is over the rows it has, and L2C's class mean uses the sets where it exists.
Ties within 0.001: order ENET, L2C, LE, MRNA, XGB.
Expected map from v214 alone (RESULT_v214 section 4): driver to ENET (class regret 0.010), epigenetic to L2C (0.000), expression to LE
(0.005; MRNA 0.011). With the old sets added, expression may switch to MRNA. Either is fine; the rule decides and the result is committed
in FREEZE_v217 before any new set exists.
Note: the original v214 map (driver ENET, epigenetic LE, expression MRNA) gave p 0.027 on v214. The new map is learned from v214, so the
new tasks are its first test. That is the step from "fits" to "predicts".

### 3.3 Primary endpoint (the only one that decides pass or fail)
- Statistic: T = mean over new tasks t of regret_{M(class(t))}(t).
- Null: shuffle the class labels across the new tasks, keeping the number of tasks per class; route with the same map; 100,000 shuffles,
  seed 2026 (exact enumeration if the number of distinct shuffles is under 100,000).
- p = (1 + number of shuffles with T_shuffled at or below T) / (1 + number of shuffles). One-sided.
- **Pass bar: p below 0.01.**
- Testable only if at least 20 new tasks and at least 4 per class survive the build. Otherwise the result is "not testable" and no claim
  is made either way.

### 3.4 Secondary endpoints (reported always; never change the verdict)
- **S1 methylation share vs gain**, new non-circular tasks: Spearman of methylation share vs LE/MRNA ratio. Bar: rho at least 0.5 and
  one-sided permutation p below 0.05 (10,000 shuffles, seed 2026). Also reported on all new tasks, flagged.
- **S2 pooled share test**: the same Spearman over old 8 + v214 15 + new tasks, and over the non-circular subset of that pool. Descriptive.
- **S3 original v214 map, out of sample twice**: the class-shuffle test of 3.3 with the v214 map (ENET, LE, MRNA) on v214 15 + new tasks.
  Both sets were scored after that map was frozen, so this is a fair pooled test. Bar for reporting "supports": p below 0.01.
- **S4 pooled with the new map**: old 9 + v214 15 + new. Descriptive only, since the map was learned on the first 24.
- **S5 map-free test**: for each new task, pick the row with the lowest mean regret among the other new tasks of its class (leave one
  task out); T_LOO = mean regret of the picked rows; same shuffle null. Tests "class carries information" without any map.
- **S6 splits**: non-circular subset; tier A only; cancer level (mean regret per cancer under the map vs under shuffles, cancers as units,
  as tasks in one cancer share patients); leave-one-cancer-out range of p; per class, the share of tasks where M(c) is best or within 0.005
  of best; regret of best_simple and always-LE next to the map.
- **S7 per-task table** with all eight rows, the class, the map row, the circular flag, the tier.

### 3.5 Power estimate (simulation; code in the appendix)
Method: draw new-task regret vectors by resampling the 15 v214 per-task score vectors within class; shrink each toward the overall mean
vector by a factor s (to allow for a smaller true effect than the in-sample v214 effect); add N(0, 0.01) fold noise to each row score;
recompute regret against the best of five; run the 3.3 test with 1,000 shuffles; 400 simulated panels per cell.

| Map | Tasks per class (driver, epi, expr) | s = 0 | s = 0.3 | s = 0.5 |
|---|---|---|---|---|
| learned from v214 (ENET, L2C, LE) | 5, 5, 5 | 0.81 | 0.71 | 0.53 |
| same | 10, 6, 10 | 0.97 | 0.95 | 0.81 |
| same | 10, 10, 10 | 0.99 | 0.96 | 0.90 |
| learned, expression to MRNA (ENET, L2C, MRNA) | 10, 6, 10 | 0.96 | 0.91 | 0.81 |
| original v214 map (ENET, LE, MRNA): effect as seen out of sample | 10, 6, 10 | 0.55 | 0.42 | 0.34 |
| same | 10, 10, 10 | 0.69 | 0.54 | 0.43 |
Entries: chance that p is below 0.01.
Reading: if the learned map transfers with up to half its v214 effect, 26 to 30 tasks give 80 to 95 percent power. If the true effect is
only as large as the one the v214 pre-registered map showed, power is 35 to 55 percent. The in-sample map effect is optimistic by
construction (winner's luck in choosing the map), so the honest planning range is about 35 to 90 percent. 15 tasks (v214 size) would
give at most 53 to 81 percent even in the good case, which is why about 30 tasks are needed.
S1 power (Spearman bar rho 0.5 and p below 0.05, bivariate normal, 3,000 draws): with 15 non-circular tasks, 0.46 if the true rho is 0.5
and 0.82 if it is 0.7; with 18 tasks, 0.46 and 0.86. B6 found rho 0.32 to 0.36 for a related index, so S1 is expected to be weak.

---

## 4. Outcomes, kill and reporting rules

### 4.1 Verdict (fixed now)
- **CONFIRMED**: primary p below 0.01.
- **NOT CONFIRMED**: primary p at or above 0.01. If p is between 0.01 and 0.05 the paper may say "the direction held (p = x) but did
  not reach the pre-set bar". No stronger word.
- **NOT TESTABLE**: fewer than 20 tasks or fewer than 4 in a class after the build.

### 4.2 No rescue
After FREEZE_v217: no change of task list, class, map, rows, folds, device, metric, statistic, shuffle count, seed or bar. No dropping of
tasks for low scores or ceilings. No new map fitted on the new tasks for the headline. No switch to a secondary as the headline. Allowed:
crash fixes that change no setting, each logged with its commit; a task whose build fails (for example a missing omic file) is dropped and
logged with the reason, and the reserve rule of 1.5 is NOT rerun after the freeze.

### 4.3 What the paper says in each case
- CONFIRMED and non-circular subset p below 0.05: "On 30 new tasks chosen before any score, the class read from the label definition
  predicted the best row (p = x)."
- CONFIRMED, non-circular subset p at or above 0.05: as above, plus "for epigenetic labels this rests on methylation-defined clusters".
- NOT CONFIRMED: the mechanism claim is reported as "not confirmed on a pre-registered panel". The class table (per class, each row's
  mean regret) is still shown, the 8-cohort Spearman and the v214 p 0.027 are labelled exploratory, and the abstract does not say that
  biology decides which model wins. The paper story then rests on the benchmark and the replicated biology (v216 B1).
- Every case: S1 to S7 reported in full, with their own bars, as secondary.

### 4.4 Ledger
Every run gets a numbered row in docs/EXPERIMENT_LEDGER.md before launch (section 6).

---

## 5. A4 spike-in simulation (known mechanism)

Goal: show that when the mechanism is known by construction, the mapped row wins. This turns the class link from a correlation into a
controlled check. It is a separate pre-registered result; it never changes the panel verdict.

### 5.1 Cohorts and classes
- Cohorts: HNSC (506), BLCA (401), PRAD (484): real mRNA, miRNA and 450K methylation from data/pretrain_v198 (primary tumours with all
  three omics), patients only, no label. Chosen now for size and because they have no near-trivial structure.
- Classes: 2 classes, class 1 = a random 25 percent of patients (seed 2026 + replicate), the rest class 0. Random classes carry no real biology.
- Replicates: 3 per cell (new random classes and new planted features each time).

### 5.2 How each mechanism is planted (raw features, before any preprocessing; applied to all patients of the cohort)
- **Driver**: one mRNA gene, picked at random among genes with training-free median log2 expression in the middle 50 percent and SD in the
  middle 50 percent. Add delta x SD to that gene in class 1. Also add 0.5 x delta x SD to its 5 nearest genes on the genome (a small
  amplicon, as CCND1 drags FGF19 and CTTN). Methylation and miRNA unchanged.
- **Epigenetic**: 100 genes picked at random among genes whose promoter has median beta below 0.2 (CpG-island-like) and which have an mRNA
  column. In class 1 add g to their promoter beta (clip to 0 to 1), and lower their mRNA by 0.25 x SD per gene (a weak coupled drop, like
  MLH1 but spread). miRNA unchanged.
- **Expression program**: 200 random mRNA genes; in class 1 shift each by e x SD with a random sign per gene. Methylation and miRNA unchanged.
- **Null**: no plant (3 cohorts x 3 replicates = 9 tasks); every row must be near chance (macro-F1 within 0.05 of 0.5 for balanced
  guessing under class weights); else stop and debug.

### 5.3 Strengths tied to real effects
Each mechanism's strength is set so that the planted signal alone (the true sum score: planted gene for driver; mean planted promoter beta
for epigenetic; signed mean of the 200 genes for program) has an oracle AUC of 0.70, 0.80, 0.90 and 0.97. Calibration uses only the synthetic
data, by bisection on delta, g or e in each cohort, before any row is fit. These targets span what we saw on real tasks: own-gene AUC of
driver labels 0.77 to 0.96 (STEP0_v215: MYC 0.766, CCND1 0.931, PTEN 0.936, CDKN2A 0.961) and 0.997 for ETS genes; MLH1 methylation AUC for
MSI about 0.89 to 0.94 (v216 B1a protein AUC 0.893, B3b methylation AUC 0.934 to 0.985); expression-program classes 0.7 to 0.9
**[the program range is an estimate; the implementer may compute it from stored v212 program scores of old sets before the freeze]**.
For a normal shift, AUC = Phi(delta / sqrt 2), so the driver deltas are about 0.74, 1.19, 1.81 and 2.66 SD.

### 5.4 Grid, rows, folds
- 3 cohorts x 3 mechanisms x 4 strengths x 3 replicates = 108 tasks, plus 9 null tasks.
- Same five rows plus the reported ones, same code. Folds 0 to 4 only (one full 5-fold repeat) to keep the cost down; fold files from
  `bench_data_v193.folds` on the synthetic labels. Set names `s_<cohort>_<mech>_<strength>_<rep>`.
- Same map as the panel (from FREEZE_v217).

### 5.5 Pass bar (fixed now)
- Cell = cohort x mechanism x strength (36 cells; 27 with oracle AUC 0.80 or more). Cell score per row = mean macro-F1 over its 3 replicates.
- A cell is a "map win" if the mapped row M(mechanism) is the best of the five rows or within 0.005 of it.
- **A4 pass: map wins in at least 80 percent of the 27 cells with oracle AUC at least 0.80 (at least 22 of 27), and in at least 6 of 9 such
  cells for each mechanism.**
- Reported: the 3.3 class-shuffle test on the 108 tasks; map-win share at 0.70; which row wins each cell; the gain of the best multi-omic
  row over MRNA by mechanism (it should be large only for the epigenetic plant).
- If A4 fails, it is reported as failed, next to the panel result. No new plants, strengths or rows after the freeze.

### 5.6 Known limits (stated in the paper)
Random classes on real omics keep the real noise and correlation but not real class structure. One-gene and 100-gene plants are simple
models of real mechanisms. The map row for a mechanism may win in simulation for reasons other than biology (for example ENET always wins
one-gene signals). That is the point of the check: it shows what each row can read.

---

## 6. Build and run plan for the implementer

### 6.1 Steps and commit points
| Step | What | Where | Compute | Commit |
|---|---|---|---|---|
| 0 | Lead review of this file. Then commit it as is: "v217 prereg". No AI co-author lines. | local, then server repo | none | C0 (before anything else) |
| 1 | Record the v214 XGB device from the v214 logs (section 2); fill every [unverified] source id and column by reading study attribute lists only (cBioPortal `/studies/<id>/clinical-attributes`) | Deepmed2 or local (API only) | minutes | with step 3 |
| 2 | Label-only check: copy `scripts/check_labels_v214.py`, `docs/mech_v214/check2_v214.py`, `docs/mech_v214/overlap_v214.py` to `scripts/check_labels_v217.py` and `scripts/overlap_v217.py`; add every candidate and reserve of 1.4 and every earlier label of 1.3; print counts, coverage, V only | Deepmed2, one process, nice 10 (it reads label files, the store id list and mmap 200 columns per omic, as in v214) | under 30 min | with step 3 |
| 3 | Fill rule (1.5) by script `scripts/fill_v217.py`; class-to-row map (3.2) by script `scripts/map_v217.py` from stored old and v214 scores only; write `docs/FREEZE_v217.md` with the task list, map, device, script hashes | Deepmed2 | minutes | **C1 "v217 freeze": before any r_* set is built** |
| 4 | Scoring script `scripts/mech_score_v217.py` (primary, S1 to S7); `--sets` has no default; smoke test on v214 tasks with the v214 map must reproduce p 0.0271 (10,000 shuffles, seed 2026) and the class table of RESULT_v214 section 4 | local or Deepmed2 | minutes | C2 (hash goes into the ledger) |
| 5 | Build: copy `scripts/build_mech_v214.py` to `scripts/build_mech_v217.py`; reproduction check first (rebuild one v214 set, must match its npz); write `data/raw/bench_v192/sets/r_*.npz`, fold files, `counts_mech_v217.json` | Deepmed2, about 25 GB memory, one process (the omics store is not on ARC) | about 1 h | C3 (counts and any build-failure drop with its reason) |
| 6 | Stage r_* sets and fold files to ARC `<cluster-root>` (rsync, resumable; sets are about 0.3 to 0.6 GB each **[unverified]**; the v215 copy was slow, so start it early and run it in tmux `mosaic_v217_copy`) | Deepmed2 to ARC | hours of wall time | none |
| 7 | Rows on the panel (section 2) and `share_v217.py` on v214 15 + r_* tasks | ARC (6.2) | 40 to 75 worker-h | none |
| 8 | One scoring run; write `docs/RESULT_v217_mechanism_panel.md`; ledger row | Deepmed2 or local | minutes | C4 |
| 9 | A4: write `scripts/spike_v217.py` (plants, calibration, null); unit tests (null tasks near chance; oracle AUC within 0.01 of target); commit the calibrated strengths before any row is fit | Deepmed2 build (store), ARC runs | build about 1 to 2 h | C5 "v217 A4 freeze" |
| 10 | A4 rows on 117 synthetic tasks, folds 0 to 4; score once; `docs/RESULT_v217_spikein.md` | ARC | 60 to 110 worker-h | C6 |

Runner guards: refuse any `f_*` name; refuse any `r_*` or `s_*` name unless `docs/FREEZE_v217.md` exists and its commit hash is in the
ledger; refuse any score read before C1.

### 6.2 ARC settings
- `sbatch -M tinkercliffs -A YOUR_ACCOUNT -p normal_q --qos=tc_normal_short -t 8:00:00 --requeue`, 8 cores, 48 GB (as arc_dose_v215.slurm,
  which ran fine on 2026-11-06). Copy `scripts/arc_mech_v214.slurm` to `scripts/arc_mech_v217.slurm`, set the device found in step 1,
  and keep its done-guards (`COMPLETE` marker for the simple run; both scripts skip finished folds in `folds.csv`).
- One job per task (30 jobs) or 2 to 3 tasks per job mixing big and small. Short-tier wall limit and current queue wait **[unverified]**:
  check `sinfo -M tinkercliffs` and `squeue -M tinkercliffs -u sajib` on the day.
- If step 1 shows v214 used GPU for XGB, then XGB runs on falcon A30 as v214 did; run the gpu-queue-pick skill first.
- Deepmed2 is shared and loaded: only the build steps run there, one process, nice 10. Never stop or pause other users' jobs.
- No LLM API calls in this plan.

### 6.3 Compute estimate
| Item | Per task | Count | Total |
|---|---|---|---|
| Five rows plus reported rows, folds 0 to 9 | 1.0 to 2.3 worker-h (v214 timings) | about 30 | 30 to 70 |
| mRNA-only | 2 to 5 min | 30 | about 2 |
| Methylation share | about 10 to 15 min **[estimate]** | 45 | 8 to 12 |
| A4 rows, folds 0 to 4 | 0.5 to 0.9 worker-h | 117 | 60 to 105 |
| Builds | | | 2 to 3 (Deepmed2) |
Panel about 40 to 85, A4 about 60 to 105, so about 100 to 190 CPU worker-hours in total. With 8 to 12 jobs at once, about 1 to 2 days of
wall time for the panel after the sets reach ARC.

### 6.4 Ledger rows to add (before each launch; numbers continue after E18)
| E | What |
|---|---|
| E19 | v217 label-only check, fill rule and class-to-row map (no omic read); FREEZE_v217 commit hash |
| E20 | v217 scoring script smoke test on v214 (reproduces p 0.0271) |
| E21 | v217 build of r_* sets (counts, any build-failure drops) |
| E22 | v217 panel rows on ARC (job ids) |
| E23 | v217 methylation share on v214 + r_* tasks |
| E24 | v217 one scoring run: verdict and S1 to S7 |
| E25 | v217 A4 build and calibration (A4 freeze hash) |
| E26 | v217 A4 rows and one scoring run |

---

## 7. What this round cannot show
- It is still TCGA and the same platforms; new labels, mostly the same patients. It says nothing about other cohorts.
- About 30 tasks support claims about averages over tasks, not about any one task. Per-task differences of 0.01 to 0.02 are inside fold noise.
- The epigenetic class will be small and mostly circular. A pass mostly speaks for driver vs expression labels plus methylation clusters.
- The map is a single best row per class. The claim is "the class predicts which row wins", not "a routing rule beats inner-CV choice"
  (v214 showed inner-CV choice had lower regret than the biology rule).

---

## Appendix. Power simulation code (copy to scripts/power_v217.py)

```python
import numpy as np
rows=['LE','ENET','XGB','MRNA','L2C']
T={'driver':[[.867,.927,.942,.904,.886],[.859,.918,.923,.874,.861],[.838,.858,.861,.852,.811],[.624,.614,.554,.626,.642],[.942,.949,.949,.927,.944]],
'epi':[[.993,.997,.992,.989,.997],[.879,.898,.877,.836,.896],[.852,.836,.845,.795,.853],[.811,.850,.859,.711,.864],[.819,.845,.869,.699,.896]],
'expr':[[.700,.667,.680,.698,.673],[.592,.568,.514,.569,.566],[.761,.765,.778,.754,.772],[.514,.484,.458,.524,.516],[.893,.883,.884,.884,.883]]}
R={c:np.array([max(t)-np.array(t) for t in v]) for c,v in T.items()}
cls=['driver','epi','expr']
maps={'A ENET/L2C/LE':{'driver':1,'epi':4,'expr':0},'B ENET/L2C/MRNA':{'driver':1,'epi':4,'expr':3},'v214 ENET/LE/MRNA':{'driver':1,'epi':0,'expr':3}}
rng=np.random.default_rng(2026)
def sim(counts,mp,shrink,noise,nsim=1000,B=2000,noncirc_epi=False):
    allR=np.vstack(list(R.values())); mu=allR.mean(0); hits=0; ps=[]
    for s in range(nsim):
        X=[];lab=[]
        for k,c in enumerate(cls):
            idx=rng.integers(0,5,counts[k]); r=R[c][idx]
            r=mu+(1-shrink)*(r-mu)+rng.normal(0,noise,r.shape)
            # re-define regret vs best of 5
            sc=-r; r=sc.max(1,keepdims=True)-sc
            X.append(r); lab+= [k]*counts[k]
        X=np.vstack(X); lab=np.array(lab); m=np.array([mp[c] for c in cls])
        obs=X[np.arange(len(lab)),m[lab]].mean()
        perm=np.array([X[np.arange(len(lab)),m[rng.permutation(lab)]].mean() for _ in range(B)])
        p=(1+(perm<=obs).sum())/(B+1); ps.append(p)
    ps=np.array(ps); return (ps<0.01).mean(),(ps<0.05).mean(),np.median(ps)
for name,mp in maps.items():
  for counts in [(5,5,5),(10,6,10),(10,10,10),(12,12,12)]:
    for shrink in [0,0.3,0.5]:
        a,b,md=sim(counts,mp,shrink,0.01,nsim=400,B=1000)
        print(f'{name:20s} n={counts} shrink={shrink}: P(p<.01)={a:.2f} P(p<.05)={b:.2f} median p={md:.4f}',flush=True)
```


---

## 8. Label-only check result (filled 2026-11-12 by the implementer; no endpoint, bar or rule changed)

Scripts: `scripts/check_labels_v217.py` (counts, coverage, Cramer V; labels only), `scripts/fill_v217.py` (rule 1.5), `scripts/map_v217.py` (rule 3.2), `scripts/mech_score_v217.py` (section 3).
Outputs: `docs/mech_v217/label_check_v217.json`, `overlap_v217.json`, `task_list_v217.json`, `class_map_v217.json`. Ledger rows E20 (label check, fill, map) and E21 (scoring smoke test); E19 was already taken by v218, so the numbers in 6.4 move up by one.

### 8.1 Device
All 15 v214 tasks ran with `--device cuda` on falcon A30 (device = cuda and host fal* in all 70 fold rows of every `m_*` task; `scripts/arc_mech_v214.slurm`). PLAN_v214 text said CPU, the runs did not. v217 therefore uses cuda for XGB on a GPU job (gpu-queue-pick before submitting).

### 8.2 Source facts that were unverified
- cBioPortal has no study for CESC, ESCA or PAAD marker-paper clusters (`cesc_tcga_pub`, `esca_tcga_pub`, `paad_tcga_pub` return 404). `blca_tcga_pub_2017`, `luad_tcga_pub` and `lusc_tcga_pub` have no methylation or mRNA cluster attribute. TCGASubtype (Xena) has no methylation or mRNA label for CESC, BLCA (methylation), ESCA, PAAD or LUSC (methylation). So E1, E2, E3, E5, E8 have no source (n 0).
- Sources that exist: SARC `sarc_tcga_pub` METHYLATION_CLUSTER (n 195, M1 81, M3 45, M4 39, M5 30, coverage 1.00); LUAD TCGASubtype Subtype_DNAmeth (n 179: low 73, intermediate 69, high 37, coverage 0.989, tier A); UCEC `ucec_tcga_pub` METHYLATION_CLUSTER (n 244, coverage 0.678, tier B); STAD `stad_tcga_pub` CIMP_CATEGORY (n 235, coverage 0.797); BRCA `brca_tcga_pub` METHYLATION_CLUSTER (n 482, coverage 0.603, below the tier B floor 0.65).
- THCA TERT reserve: only 27 mutant patients are labelled (no wild-type label), one class, fails.
- Other counts: BLCA mRNA cluster n 114 and KIRP mRNA cluster n 126 (under 150); PAAD and LUAD mRNA clusters have no labels; LUSC mRNA has 26 patients in one class.
- Verified: all driver counts in 1.4 (GISTIC), LIHC mRNA, CESC histology (229 vs 43), LGG histology and mRNA, PAAD ductal vs other (146 vs 30), STAD Lauren (151 vs 58, coverage 0.803), UCEC histology (302 vs 93, coverage 0.770), BRCA ductal vs lobular (502 vs 176, coverage 0.687).

### 8.3 Fill rule result (rule 1.5, applied once by script)
Driver 10 (all tier A): r_hnsc_cdkn2a, r_hnsc_sox2, r_blca_ccnd1, r_prad_myc, r_cesc_sox2, r_sarc_cdkn2a, r_lgg_cdkn2a (V 0.465 with m_lgg_idh), r_esca_cdkn2a, r_sarc_rb1, r_esca_myc.
Epigenetic 3: r_sarc_meth (A), r_luad_meth (A), r_ucec_meth (B, V 0.499 with old ucec). Dropped: r_lgg_meth (V 0.992 with m_lgg_idh), r_stad_cimp (V 0.827 with old stad), r_brca_meth (coverage), r_cesc_meth, r_blca_meth, r_esca_meth, r_paad_meth, r_lusc_meth (no source).
Expression 5: r_lihc_mrna (A), r_cesc_hist (A), r_paad_hist (A), r_stad_lauren (B, V 0.479 with old stad), r_brca_lobular (B, V 0.397 with brca_tcga). Dropped: r_lgg_hist (V 0.604 with d_lgg_codel), r_lgg_mrna (V 0.822 with m_lgg_idh), r_thca_braf (V 0.965 with m_thca_mrna), r_ucec_hist (V 0.655 with old ucec), r_blca_mrna, r_kirp_mrna, r_paad_mrna, r_luad_mrna, r_lusc_mrna (size or no labels).
Total 18 tasks over 11 cancers. Rule 3.3 and step 2 need at least 20 tasks and at least 4 in every class. Epigenetic has 3 and the total is 18. **Result: NOT TESTABLE.** No set was built, nothing was frozen, no model was fit.
Whether Cramer V uses the Yates correction does not change any keep or drop decision (the largest kept value is 0.499, the same with and without it).

### 8.4 Class-to-row map from the 24 earlier tasks (rule 3.2, computed, not frozen)
Mean regret by class (n = 6 driver, 8 epigenetic, 10 expression; old 9 sets plus the 15 v214 tasks; L2C exists for all old sets): driver ENET 0.0085 (XGB 0.0157, MRNA 0.0326, LE 0.0486, L2C 0.0564); epigenetic L2C 0.0026 (ENET 0.0141, LE 0.0194, XGB 0.0196, MRNA 0.0646); expression MRNA 0.0119 (LE 0.0160, L2C 0.0174, ENET 0.0246, XGB 0.0345).
Map: driver to ENET, epigenetic to L2C, expression to MRNA (the second row of the power table in 3.5).

### 8.5 Scoring script smoke test
`mech_score_v217.py --smoke` on the 15 v214 tasks with the v214 map: mean regret 0.0174, mean over shuffles 0.0287, p 0.0271 (10,000 shuffles, seed 2026). Reproduces RESULT_v214.

---

## 9. Amendment 1, written before any task is built or any omic is read

Written 2026-11-12 by the planner, after section 8 showed the panel NOT TESTABLE (driver 10, epigenetic 3, expression 5, total 18).
Nothing was built, frozen or fit. No label in this section was compared with any omic. All counts below are label-only: labelled primary
tumours, and how many of them have all three omics in data/pretrain_v198 (the patient id list was read on Deepmed2 with the v214 `have3()`
function; the labels were read from cBioPortal and GDC files; the two were joined by patient id on the Mac).

### 9.1 What this amendment changes and what it does not
- Changes: the CANDIDATE LIST only (new rows in 9.3), the fill order for the new rows (9.4), the device and ledger notes (9.6, 9.7),
  and the power estimate for the realistic class counts (9.5).
- Unchanged: the class rule (1.1), the size rules, tiers and caps (1.2), the overlap rule (1.3), the circular flag rule (1.6), rows, folds
  and metric (2), the class-to-row map rule (3.2), the primary endpoint and its bar (one-sided class-shuffle p below 0.01), the minimum
  counts (at least 20 tasks and at least 4 per class), the secondaries (3.4), and the kill and reporting rules (4).
- No lost task comes back. The 18 tasks kept in 8.3 stay kept, in the same order. Every candidate dropped in 8.3 stays dropped.
- The class-to-row map in 8.4 (driver ENET, epigenetic L2C, expression MRNA) is computed from the 24 earlier tasks only, so it does not
  depend on the candidate list. It is frozen with the task list in FREEZE_v217.

### 9.2 Leads checked and why most of them fail (label-only facts)
| Lead | Class by the frozen rule 1.1, from prior knowledge | Label-only fact | Verdict |
|---|---|---|---|
| IDH1/2, DNMT3A, TET2 in LAML | IDH: epigenetic by the words of rule 1 (Figueroa et al. 2010). DNMT3A, TET2: their main known effect is DNA methylation (Ley et al. 2010; Figueroa 2010), so they fit rule 1 (marked) | LAML is not in the store (data/pretrain_v198 has 32 cohorts, no LAML) | out: no omics |
| SETD2 or BAP1 in KIRC | SETD2: H3K36 methylation, not clearly DNA methylation; not forced | KIRC coverage 0.55 to 0.58 (most KIRC methylation is 27K), below the tier B floor 0.65 | out: coverage |
| BAP1 in MESO | not clearly epigenetic by rule 1 | MESO has 87 patients | out: size |
| SDHx in PCPG | fits rule 1 by the same mechanism as IDH (succinate blocks TET enzymes, hypermethylator phenotype; Letouzé et al. 2013) (marked) | 1 somatic SDHx mutation in 178 (PanCanAtlas MC3 via cBioPortal); SDHx are mostly germline and no downloadable germline label was found (GDC pcpg_2017 page has a file manifest, not a label table) | out: no label |
| FH in KIRP | fits like SDHx (fumarate, CIMP; Linehan 2016) (marked) | 2 somatic mutants in 262 | out: size |
| IDH1/2 outside glioma | epigenetic (rule 1) | LIHC 11, PRAD 5 mutants | out: size |
| HPV status in CESC and HNSC | rule 4 says viral labels other than EBV are outside the panel. Not forced into epigenetic | (HNSC HPV+ 71; CESC is almost all HPV positive) | out: rule 4 |
| MSI in cancers not used yet | epigenetic (rule 1) | MSI-H under 25 in every unused cohort with three omics (v214 section 2.6) | out: size |
| H3 histone classes | not in adult TCGA cohorts | none | out: no label |
| ATRX in LGG or SARC | ATRX loss acts on telomeres and chromatin, not mainly DNA methylation; not a copy-number or fusion label. Rule 4 point-mutation case. Not forced | (LGG ATRX 190 of 509; SARC full by caps anyway) | out: rule 4 |
| NSD1 in HNSC | NSD1 loss removes H3K36me2, and the DNA methylation enzyme DNMT3A follows that mark, so NSD1-mutant HNSC form a DNA-hypomethylated group (Papillon-Cavanagh et al. 2017; Weinberg et al. 2019). This fits the words "a mutation whose main known effect is a genome-wide methylation change" (marked). It is a weaker fit than IDH, because the direct target is a histone mark | mut 59, wt 444 (503 with three omics, coverage 0.98) | **candidate E14 (marked)**. The lead may strike it at review before the freeze; then the expected epigenetic count drops by one |
| CESC methylation clusters | epigenetic, circular | GDC cesc_2017 Supplemental Table 2 covers only the 50 extended-set tumours and has no cluster column; no other source | out: no source |
| ESCA and PAAD methylation clusters | epigenetic, circular | GDC esca_2017 page has only data archives; paad_2017 page lists no files; no cBioPortal study (8.2) | out: no source |
| LUSC methylation and mRNA clusters | | LUSC coverage about 0.39 (most LUSC methylation is 27K) | out: coverage |
| BLCA methylation clusters | epigenetic, circular (Robertson et al. 2017) | GDC blca_2017 `Table_S1.2017_08_05.xlsx` (file id e6f45ded-0a57-4ebc-adb3-39bb4b519cff), sheet "Master table", columns `Hypermethylation cluster` and `Hypomethylation cluster`. Downloaded and read on 2026-11-12 | **candidates E12, E13** |
| BLCA mRNA subtype 2017 | expression, circular (Robertson 2017) | same file, column `mRNA cluster` | **candidate X13** |
| OV, KIRC, SKCM, TGCT, THYM, MESO, UCS, ACC expression labels | expression | OV has 0 patients with 450K in the store; KIRC coverage 0.55; SKCM 61 primary tumours with three omics; TGCT 134, THYM 124, MESO 87, UCS 57, ACC 80 patients in the store (all under 150 before any drop) | out: coverage or size |
| LAML FAB class | expression (histology) | LAML not in the store | out: no omics |
| PCPG pheochromocytoma vs paraganglioma | expression (histology; marked: the two are defined by site, adrenal vs outside the adrenal) | cBioPortal pcpg_tcga_pan_can_atlas_2018 sample attribute `TUMOR_TYPE`: Pheochromocytoma 147, Paraganglioma 18, "Paraganglioma, Extra-Adrenal Pheochromocytoma" 13 (178, coverage 1.00) | **candidate X14** |
| UCEC mRNA cluster | expression, circular | TCGASubtype UCEC Subtype_mRNA: 1: 87, 2: 72, 3: 52 (211), coverage 0.657, V 0.443 with old ucec (from docs/mech_v217/extra_labels_v217.json) | **candidate X15 (tier B)** |
| UCEC grade | expression (grade) | cBioPortal ucec PanCanAtlas sample `GRADE`: G3 255, G2 88, G1 61, "High Grade" 11 (415, coverage 0.784) | **candidate X16 (tier B)** |
| STAD grade | expression (grade) | CDR histological_grade; coverage about 0.83 **[counts unverified]** | **candidate X17 (tier B)** |
| BLCA grade, LIHC, PRAD and KIRP histology | expression | BLCA low grade 21; LIHC non-HCC 10; PRAD non-acinar 15; KIRP one histology value | out: size |
| LUAD histology | expression | the largest value is "NOS" (not otherwise specified), which is not a defined class | out: no defined classes |
| STAD and UCEC MLH1 silencing | epigenetic | the same tumours as the MSI class of old stad and old ucec; V expected far above 0.5 | listed as last reserves E15, E16 so the rule, not the planner, drops them |

### 9.3 New candidate rows (appended to the class lists of 1.4)
Counts: labelled / with all three omics, before the builder's final intersection. Driver gets no new rows (it is full at 10).

| # | Set | Cancer | Source, exact table and column | Class cleaning | Expected classes (n with all 3 omics) | Tier | Class and reference | Circ. |
|---|---|---|---|---|---|---|---|---|
| E12 | r_blca_hyper | BLCA | GDC blca_2017 `Table_S1.2017_08_05.xlsx`, sheet "Master table", key `Case ID`, column `Hypermethylation cluster` | values 1 to 5 as given; "ND" dropped | 1: 118, 3: 94, 5: 89, 4: 54, 2: 49 (404), cov 0.98 | A | epigenetic, defined by methylation; Robertson 2017 | yes (meth) |
| E13 | r_blca_hypo | BLCA | same file, column `Hypomethylation cluster` | as above | 1: 158, 5: 82, 3: 64, 2: 64, 4: 36 (404), cov 0.98 | A | epigenetic; Robertson 2017 | yes |
| E14 | r_hnsc_nsd1 | HNSC | cBioPortal hnsc_tcga_pan_can_atlas_2018, profile `_mutations` (MC3), sample list `_sequenced`, Entrez 64324; primary tumours | mut = any non-silent NSD1 call; wt = sequenced, no call | mut 59, wt 444 (503), cov 0.98 | A | epigenetic (marked); Papillon-Cavanagh 2017; Weinberg 2019 | no |
| E15 | r_stad_mlh1 | STAD | cBioPortal stad_tcga_pub `MLH1_SILENCING` | as given | **[unverified]** | B | epigenetic (one promoter); TCGA STAD 2014 | yes |
| E16 | r_ucec_mlh1 | UCEC | cBioPortal ucec_tcga_pub `MLH1_SILENCING` | as given | **[unverified]** | B | epigenetic (one promoter); Kandoth 2013 | yes |
| X13 | r_blca_mrna17 | BLCA | same BLCA Table S1, column `mRNA cluster` | as given; Neuronal (19) drops by the 25 rule | Luminal_papillary 141, Basal_squamous 140, Luminal_infiltrated 78, Luminal 26 (385), cov 0.99 | A | expression, mRNA cluster; Robertson 2017 | yes (mRNA) |
| X14 | r_pcpg_hist | PCPG | cBioPortal pcpg_tcga_pan_can_atlas_2018, sample attribute `TUMOR_TYPE` | "Pheochromocytoma" vs any value containing "Paraganglioma" | pheo 147, para 31 (178), cov 1.00 | A | expression (marked: site-defined histology); Fishbein et al. 2017 | no |
| X15 | r_ucec_mrna | UCEC | TCGASubtype UCEC `Subtype_mRNA` | as given | 1: 87, 2: 72, 3: 52 (211), cov 0.657 | B | expression, mRNA cluster; Kandoth 2013 | yes |
| X16 | r_ucec_grade | UCEC | cBioPortal ucec_tcga_pan_can_atlas_2018, sample attribute `GRADE` | G1, G2, G3; "High Grade" dropped (not a G value) | G3 255, G2 88, G1 61 (404), cov 0.784 | B | expression, grade | no |
| X17 | r_stad_grade | STAD | CDR `histological_grade` | G1, G2, G3; GX dropped | **[unverified]**, cov about 0.83 | B | expression, grade | no |

Overlap checks the builder must run for these rows (V below 0.5 against every label in 1.3 of the same cancer and against tasks kept
before them): E12 and E13 vs m_blca_pap, m_blca_cdkn2a, f_blca_tp53, d_blca_e2f3, r_blca_ccnd1 and each other; E14 vs old hnsc, m_hnsc_meth
(NSD1 tumours gather in the "hypo-methylated" class, so this may fail), m_hnsc_ccnd1, m_hnsc_grade, d_hnsc_egfr, r_hnsc_cdkn2a, r_hnsc_sox2;
X13 vs m_blca_pap (papillary tumours gather in Luminal_papillary, so this may fail) and E12, E13; X14 vs m_pcpg_meth; X15 and X16 vs old ucec,
r_ucec_meth and each other; X17 vs old stad and r_stad_lauren.

Caps (1.2) count the 18 kept tasks. Room left before this amendment: HNSC 1, BLCA 2, PCPG 3, UCEC 2, STAD 2, PRAD 2, LIHC 2, LGG 2,
PAAD 2, LUAD 2, CESC 1, ESCA 1, SARC 0, BRCA 2.

### 9.4 Exact fill order (applied once by `scripts/fill_v217.py`, then frozen)
1. Start from the 18 kept tasks of 8.3, unchanged and in their order.
2. Walk the new epigenetic rows in this order: E12, E13, E14, E15, E16. Then the new expression rows: X13, X14, X15, X16, X17.
   Epigenetic goes first because it is the class that limits testability and it competes with X13 for BLCA cap room.
   Within a class, tier A rows (E12, E13, E14; X13, X14) come before tier B rows (E15, E16; X15, X16, X17), as in rule 1.5.
3. For each row: keep it if it passes 1.2 (n at least 150 after dropping classes under 25, at least 2 classes, tier, cancer cap 3,
   class-per-cancer cap 2) and 1.3 (V below 0.5 with every earlier label and every task kept before it). Otherwise drop it with the reason.
4. A class stops at 10. Drivers stay at 10.
5. Testability is then checked with the unchanged rule: at least 20 tasks and at least 4 in each class. If it fails, the result is
   NOT TESTABLE and the round ends. No second amendment adds candidates after a failed fill; that would turn the candidate list into a
   search for a testable panel.
6. Write `docs/mech_v217/task_list_v217_a1.json` with every row's counts, V values, keep or drop and reason; commit it with
   FREEZE_v217.md (task list, map of 8.4, device, script hashes) before any set is built.

Expected outcome (my guess at the V checks, not a count):
- Epigenetic: 3 kept + E12 (likely kept) + E13 (may fail V with E12, or the BLCA cap if E12 and X13 both fit; E13 comes before X13, so it
  takes the BLCA slot if its V passes) + E14 (about even odds on V with m_hnsc_meth) + E15, E16 (expected to drop). So **4 to 6**, most
  likely 5.
- Expression: 5 kept + X13 (may fail V with m_blca_pap or lose the BLCA cap to E13) + X14 (likely kept) + X15, X16 (V with old ucec and
  with each other; 1 or 2 kept) + X17 (unknown). So **7 to 9**.
- Driver 10. Total **21 to 25**, over 13 to 14 cancers. Testable in most cases; NOT TESTABLE if E12 and E14 both fail.
- Circular share: of the expected epigenetic tasks, only E14 is non-circular. The epigenetic class is still almost all methylation
  clusters, and 1.6 and 4.3 still apply.

### 9.5 Power for the realistic class counts (same simulation as 3.5; 500 panels per cell, 1,000 shuffles)
Map: the computed map of 8.4 (driver ENET, epigenetic L2C, expression MRNA). Chance that p is below 0.01:

| Tasks (driver, epi, expr) | Total | Map as learned, s = 0 | s = 0.3 | s = 0.5 | Effect only as large as the v214 pre-registered map showed (s = 0 to 0.5) |
|---|---|---|---|---|---|
| 10, 3, 5 (section 8, for reference) | 18 | 0.75 | 0.63 | 0.47 | 0.13 to 0.25 |
| 10, 4, 7 | 21 | 0.86 | 0.78 | 0.60 | 0.22 to 0.37 |
| 10, 5, 8 | 23 | 0.91 | 0.87 | 0.73 | 0.24 to 0.42 |
| 10, 6, 9 | 25 | 0.97 | 0.89 | 0.77 | 0.31 to 0.55 |

Plain reading:
- With the most likely panel (about 23 tasks, 5 epigenetic), power is about 0.75 to 0.90 if the map keeps half or more of the effect it
  showed on the earlier tasks, and only about 0.25 to 0.40 if the true effect is as small as the v214 out-of-sample result. The honest
  range for the realistic panel is about **0.25 to 0.90**, lower than the 0.35 to 0.90 of section 3.5.
- With only 4 epigenetic tasks the test is weak: a single epigenetic task where L2C is not best moves the class mean a lot, and the
  epigenetic class adds little to the shuffle contrast. Most of the power then comes from driver vs expression tasks.
- The in-sample map effect is optimistic by construction, so the lower column should be read as the planning case. A NOT CONFIRMED
  result at this size is not strong evidence against the claim; the paper must say that the test had limited power, with these numbers.

### 9.6 Device (from 8.1)
v214 ran every fold of every task with `--device cuda` on falcon A30, so v217 runs `run_simple_baselines_v193.py` with `--device cuda` on
falcon A30 for every r_* task (sbatch as in `scripts/arc_mech_v214.slurm`: `-M falcon -p a30_normal_q --gres=gpu:a30:1
--qos=fal_a30_normal_short`, `--requeue`, COMPLETE done-guard). Run the gpu-queue-pick skill before every submission and pick by its
result. mRNA-only and `share_v217.py` need no GPU and run on tinkercliffs CPU as in 6.2. The A4 rows use the same device as the panel.
This replaces the CPU device line of 6.2 for the panel and A4 rows; nothing else in 6.2 changes.

### 9.7 Ledger numbers
E19 is taken by v218, so every v217 row in 6.4 moves up by one. Done: E20 (label check, first fill, map), E21 (scoring smoke test).
Next: E22 Amendment 1 fill and FREEZE_v217 hash; E23 build of r_* sets; E24 panel rows; E25 methylation share; E26 one scoring run;
E27 A4 build and calibration; E28 A4 rows and scoring. If another project takes a number first, use the next free one and note the shift.

### 9.8 Files read for this amendment
docs/PREREG_v217_mechanism_panel.md section 8, docs/STATUS_v217.md, docs/mech_v217/{label_check,overlap,task_list,class_map,extra_labels}_v217.json;
GDC publication pages cesc_2017, blca_2017, esca_2017, paad_2017, lusc_2012, pcpg_2017 (file lists); BLCA Table S1 and CESC Supplemental
Table 2 (downloaded to the planner scratchpad, labels only); cBioPortal PanCanAtlas mutation and clinical attributes for HNSC, PCPG, KIRP,
PRAD, LIHC, LGG, BLCA, UCEC; the store's cohort list and the ids of patients with all three omics (Deepmed2, read only).

### 9.9 Lead review decision (2026-11-12)
The lead decided, before any task is built or any omic is read, that the HNSC NSD1 mutation task (E14) stays in the candidate list as epigenetic (marked). Reason: NSD1 loss gives a known DNA hypomethylation subtype of HNSC (Papillon-Cavanagh et al. 2017, Nat Genet 49:180-185, PMID 28067913, citation checked in PubMed). E14 still has to pass the size and overlap rules like any other task.

## 10. Amendment 1 fill result and final task list (2026-11-12, labels only, applied once by `scripts/check_labels_v217_a1.py` and `scripts/fill_v217_a1.py`)
Result: driver 10, epigenetic 5, expression 8, total 23 over 13 cancers (BLCA, BRCA, CESC, ESCA, HNSC, LGG, LIHC, LUAD, PAAD, PRAD, SARC, STAD, UCEC). Rule met: at least 20 tasks and at least 4 per class. TESTABLE.
New rows kept: r_blca_hyper (V 0.291 with d_blca_e2f3), r_blca_hypo (V 0.391 with m_blca_pap), r_ucec_mrna (tier B, V 0.443 with old ucec), r_ucec_grade (tier B, V 0.445 with r_ucec_mrna), r_stad_grade (tier B, V 0.424 with r_stad_lauren).
New rows dropped: r_hnsc_nsd1 (V 0.600 with m_hnsc_meth), r_stad_mlh1 (V 0.876 with old stad), r_ucec_mlh1 (V 0.829 with old ucec), r_blca_mrna17 (BLCA cap of 3 reached by E12 and E13), r_pcpg_hist (V 0.563 with m_pcpg_meth).
Tier B tasks kept (sensitivity row always reported): r_ucec_meth, r_stad_lauren, r_brca_lobular, r_ucec_mrna, r_ucec_grade, r_stad_grade.
Class-to-row map (from the 24 earlier tasks, `class_map_v217.json`, not recomputed): driver ENET, epigenetic L2C, expression MRNA.
All 5 epigenetic tasks are methylation clusters (circular), so 1.6 and 4.3 apply in full: the non-circular subset has driver 10, epigenetic 0 and expression 6 tasks. The non-circular test therefore compares driver with expression only and cannot test the epigenetic row; the wording gate in 4.3 treats it as 'p at or above 0.05' unless that driver vs expression test gives p below 0.05.

| Task | Cancer | Class | Tier | Circular | n | Classes |
|---|---|---|---|---|---|---|
| r_hnsc_cdkn2a | HNSC | driver | A | no | 506 | not 348, del 158 |
| r_hnsc_sox2 | HNSC | driver | A | no | 506 | not 427, amp 79 |
| r_blca_ccnd1 | BLCA | driver | A | no | 401 | not 356, amp 45 |
| r_prad_myc | PRAD | driver | A | no | 484 | not 445, amp 39 |
| r_cesc_sox2 | CESC | driver | A | no | 290 | not 248, amp 42 |
| r_sarc_cdkn2a | SARC | driver | A | no | 250 | not 213, del 37 |
| r_lgg_cdkn2a | LGG | driver | A | no | 506 | not 451, del 55 |
| r_esca_cdkn2a | ESCA | driver | A | no | 180 | not 109, del 71 |
| r_sarc_rb1 | SARC | driver | A | no | 250 | not 213, del 37 |
| r_esca_myc | ESCA | driver | A | no | 180 | not 141, amp 39 |
| r_sarc_meth | SARC | epigenetic | A | yes | 195 | M1 81, M3 45, M4 39, M5 30 |
| r_luad_meth | LUAD | epigenetic | A | yes | 179 | low  73, intermediate  69, high  37 |
| r_ucec_meth | UCEC | epigenetic | B | yes | 244 | 2 69, 3 60, 1 58, 4 57 |
| r_lihc_mrna | LIHC | expression | A | yes | 182 | 1 61, 4 50, 5 38, 3 33 |
| r_cesc_hist | CESC | expression | A | no | 272 | CESC_SquamousCarcinoma 229, CESC_AdenoCarcinoma 43 |
| r_paad_hist | PAAD | expression | A | no | 176 | ductal 146, other 30 |
| r_stad_lauren | STAD | expression | B | no | 209 | Intestinal 151, Diffuse 58 |
| r_brca_lobular | BRCA | expression | B | no | 678 | Infiltrating Ductal Carcinoma 502, Infiltrating Lobular Carcinoma 176 |
| r_blca_hyper | BLCA | epigenetic | A | yes | 404 | 1 118, 3 94, 5 89, 4 54, 2 49 |
| r_blca_hypo | BLCA | epigenetic | A | yes | 404 | 1 158, 5 82, 3 64, 2 64, 4 36 |
| r_ucec_mrna | UCEC | expression | B | yes | 211 | 1 87, 2 72, 3 52 |
| r_ucec_grade | UCEC | expression | B | no | 404 | G3 255, G2 88, G1 61 |
| r_stad_grade | STAD | expression | B | no | 351 | G3 220, G2 131 |

Device: cuda on falcon A30 for the simple rows (8.1, 9.6).
