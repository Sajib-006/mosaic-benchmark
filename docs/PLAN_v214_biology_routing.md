# v214 plan: biology-routed model choice (BRM) on a new mechanism task panel (2026-11-05)

Planner only. No model was trained. No F fold file and no F score file was opened.
Read: docs/DECISION_v213.md (section 2.3, the mechanism panel), docs/PILOT_RESULT_v213_driverfirst.md, docs/F_RESULT_v208.md,
docs/BIO_FINDINGS_v212.md, docs/PLAN_v208_fresh_benchmark.md, scripts/build_fresh_v208.py, the server copy of counts_fresh_v208.json,
poster/figs_v2/data/fig_mechanism_table.csv, scripts/run_simple_baselines_v193.py, scripts/pilot_harness_v204.py.

Label counts below come from three read-only checks run on Deepmed2 on 2026-11-05. They read labels and which omics are measured,
never a model output: `scripts/check_labels_v214.py` (output `artifacts/bench_v214/label_check.json`), `artifacts/bench_v214/check2_v214.py`
(`label_check2.json`) and `artifacts/bench_v214/overlap_v214.py` (`overlap_v214.log`, label overlap with old and F labels).
Local copies: `docs/mech_v214/`. "n" = labelled primary-tumour patients with all three omics in `data/pretrain_v198`. The builder's
final n can differ by a few patients (it intersects with the methylation cache, as in v208). Anything not checked is marked **[unverified]**.

---

## 0. Short answer

- The idea: give each label task a mechanism class from the label definition alone, before any data is loaded, and let the class
  pick the model. Driver gene -> elastic net on concatenated omics (ENET). Epigenetic -> tuned late fusion (LE). Expression program ->
  tuned mRNA-only logistic regression (MRNA).
- The clean test is a panel of 15 new TCGA label tasks (5 per class, 8 cancers), built like F. The routing table is frozen in
  section 2 now, before any of these sets exists.
- Five rows per task (LE, ENET, XGB, MRNA, L2C), folds 0 to 9, CPU only. About 15 to 35 worker-hours [estimate]; 4 to 9 hours of wall
  time with 4 workers on ARC CPU nodes.
- Main pass rule: BRM has lower mean regret than always-LE and than every fixed row, wins a sign test against LE, and has no
  task with regret above 0.050. A random-routing test decides whether we may say "biology picks the model".
- Honest odds: the full pass about 10 to 15 percent; "works for enough cases" about 30 to 40 percent. The weak point is known
  in advance: on pathology labels (histology, grade) mRNA-only lost to LE on 5 of 7 old and F sets. A second, pre-registered
  variant (BRM-b) routes pathology labels to LE and is reported next to the main rule, but only the main rule counts.

---

## 1. Why this idea, and what the evidence already says

### 1.1 Evidence for (all post hoc, the idea was shaped by it)
- Old sets: the prostate set (classes set by ETS gene fusions) is the one place where ENET beats LE by a lot (0.933 vs 0.829).
  The DFF pilot showed 98 percent of that gap sits in the ERG, ETV1 and ETV4 classes (PILOT_RESULT_v213_driverfirst).
- Old sets: the methylation share of a set's signal tracks how much LE gains over mRNA-only (Spearman 0.76, poster mechanism table).
  MSI and EBV classes are carried by methylation (BIO_FINDINGS_v212 items 2, 3, 8).
- Old sets: on the two mRNA-cluster labels (hnsc and the two PAM50 sets) mRNA-only is the best of four rows.
- F: 6 different rows win the 11 sets; mRNA-only ties LE on average (mean difference about -0.001).

Post hoc routing on the old sets (my arithmetic from fig_mechanism_table.csv; four rows only, no L2C; designed after seeing these numbers,
so this is NOT a test):

| Set | Label | Class by the rule of 2.1 | Route | Regret of route | Regret of LE |
|---|---|---|---|---|---|
| prad | ETS fusion classes | driver | ENET | 0.000 | 0.104 |
| hnsc | mRNA cluster | expression | MRNA | 0.000 | 0.063 |
| ucec | MSI, POLE, CN classes | epigenetic (has an MSI class) | LE | 0.000 | 0.000 |
| stad | EBV, MSI, GS, CIN | epigenetic | LE | 0.000 | 0.000 |
| coadread | MSI, CIN, GS | epigenetic | LE | 0.002 | 0.002 |
| kipan | histology | expression | MRNA | 0.033 | 0.027 |
| lgg | grade | expression | MRNA | 0.028 | 0.012 |
| brca | PAM50 (mRNA) | expression | MRNA | 0.000 | 0.018 |
| brca_tcga | PAM50 (mRNA) | expression | MRNA | 0.000 | 0.012 |

Mean regret: BRM 0.007, ENET 0.018, MRNA 0.018, LE 0.027, XGB 0.030. Worst regret: BRM 0.033, LE 0.104.

### 1.2 Evidence against (read before freezing; this sets the odds)
- Both BRM misses on the old sets are pathology labels (kipan histology, lgg grade) sent to mRNA-only.
- On F, the 5 pathology sets (thca_hist, lihc_grade, sarc_hist, paad_grade, cesc_grade) give mRNA-only minus LE of
  -0.022, -0.032, -0.008, +0.002, +0.032. So mRNA-only lost on 3 of 5. Over old and F together, mRNA-only beat LE on 2 of 7
  pathology labels.
- The DFF pilot fired its single-gene gate on brca_tcga Basal and on stad EBV and lost there. A driver signal can be found in
  classes that are not driver-defined, so a data rule is risky. BRM uses no data rule, which is why it is worth a test.
- Binary copy-number labels may be easy for LE too: an amplified gene has high mRNA, and LE's per-omic top-k filter keeps it.

---

## 2. The frozen routing table (written before any panel set exists)

### 2.1 Class rule (applied to the label's published definition, in this order)
1. **Epigenetic.** The label is defined by DNA methylation (a methylation cluster, CIMP, or the methylation of one promoter),
   by mismatch-repair failure (MSI), by EBV, or by a mutation whose main known effect is a genome-wide methylation change (IDH1 or IDH2).
   A multi-class label goes here if any class is defined this way.
2. **Driver.** The label is defined by one named gene: a high-level focal amplification (GISTIC value 2), a two-copy deletion
   (GISTIC value -2), a fusion that involves the gene, or a promoter mutation that switches the gene on (TERT). A multi-class label goes
   here if at least half of its classes are defined this way.
3. **Expression program.** The label is a histology, a grade, a Gleason score, or a cluster of mRNA expression, with no single
   defining gene.
4. **Outside the panel.** Point-mutation labels that change a protein but not the amount of its mRNA (TP53, KRAS, PIK3CA, BRAF V600E),
   stage, survival, and viral labels other than EBV. They fit none of the three classes, so they are not used.

Each class rule uses only what the label is, never a score or a feature. Two tasks need prior knowledge and are marked:
IDH (rule 1, because IDH mutation causes the glioma CpG island methylator phenotype) and TERT (rule 2, because the promoter mutation
switches TERT expression on).

### 2.2 Route
| Class | Row used by BRM | Script and row name |
|---|---|---|
| driver | ENET | run_simple_baselines_v193.py, `enet_concat` |
| epigenetic | LE | run_simple_baselines_v193.py, `late_equal` |
| expression program | MRNA | pilot_harness_v204.py, `mrna_only_lr` |

BRM is not a new model. For each task it reads the row named above. It costs nothing beyond the five baseline rows.

Secondary rule, reported but never used for pass or kill: **BRM-b** is the same as BRM except that pathology labels (histology, grade,
Gleason) go to LE. mRNA clusters still go to MRNA. It is written now, from the evidence in 1.2, so it is pre-registered too.

### 2.3 The panel: 15 tasks, 8 cancers, class fixed per task

Main tier rules (same as F unless stated): primary tumours; all three omics; share of labelled patients with all three omics at least 0.90;
classes under 25 patients dropped; n at least 150 and at least 2 classes after the drop; at most 3 tasks per cancer and at most 1 per class
per cancer (F allowed 2 per cancer; the panel needs 3 classes); a task is dropped if its label overlaps an old or F label of the same cancer
with Cramér's V of 0.5 or more (overlap check done, section 2.5).

| # | Set name | Cancer | Label (source) | Classes, n with all 3 omics | Coverage | Class | Why this class (from the definition only) | Circular for our inputs |
|---|---|---|---|---|---|---|---|---|
| D1 | m_hnsc_ccnd1 | HNSC | CCND1 high-level amplification vs not (GISTIC, PanCanAtlas) | amp 120, not 386 (n 506) | 0.98 | driver | one gene, focal copy gain, raises its own mRNA | no (copy number is not an input) |
| D2 | m_blca_cdkn2a | BLCA | CDKN2A two-copy deletion vs not (GISTIC) | del 127, not 274 (401) | 0.98 | driver | one locus deleted, its own mRNA is lost | no |
| D3 | m_prad_pten | PRAD | PTEN two-copy deletion vs not (GISTIC) | del 85, not 399 (484) | 0.99 | driver | one gene deleted | no |
| D4 | m_lihc_myc | LIHC | MYC high-level amplification vs not (GISTIC) | amp 41, not 316 (357) | 0.97 | driver | one gene, focal copy gain | no |
| D5 | m_lgg_tert | LGG | TERT promoter mutant vs wild type (Ceccarelli 2016 table) | mutant 129, WT 162 (291) | 1.00 | driver (marked) | promoter mutation switches one gene on | no |
| E1 | m_lgg_idh | LGG | IDH mutant vs wild type (Ceccarelli 2016 table) | mutant 412, WT 94 (506) | 0.99 | epigenetic (marked) | IDH mutation acts through genome-wide methylation | no |
| E2 | m_pcpg_meth | PCPG | DNA methylation cluster (TCGASubtype Subtype_DNAmeth) | low 103, intermediate 41, hyper 29 (173) | 1.00 | epigenetic | defined by methylation | yes (methylation) |
| E3 | m_thca_meth | THCA | DNA methylation cluster (TCGASubtype) | classical-2 305, follicular 113, classical-1 39, CIMP 32 (489) | 0.99 | epigenetic | defined by methylation | yes |
| E4 | m_lihc_meth | LIHC | DNA methylation cluster (TCGASubtype) | 2: 77, 4: 55, 3: 30, 1: 27 (189) | 0.96 | epigenetic | defined by methylation | yes |
| E5 | m_hnsc_meth | HNSC | DNA methylation cluster (TCGASubtype) | hyper 112, normal-like 81, CpG island hyper 47, hypo 36 (276) | 0.99 | epigenetic | defined by methylation | yes |
| X1 | m_blca_pap | BLCA | papillary vs non-papillary (cBioPortal blca_tcga HISTOLOGICAL_SUBTYPE) | non-pap 269, pap 130 (399) | 0.98 | expression | histology, no single gene | no |
| X2 | m_prad_gleason | PRAD | Gleason score 6 / 7 / 8 to 10 (cBioPortal prad_tcga GLEASON_SCORE) | GS7 243, GS8+ 201, GS6 45 (489) | 0.98 | expression | grade, no single gene | no |
| X3 | m_kirp_type | KIRP | papillary type 1 vs type 2 (cBioPortal kirp_tcga TUMOR_TYPE) | type 2 81, type 1 71 (152) | 0.94 | expression | histology | no |
| X4 | m_hnsc_grade | HNSC | grade G1 / G2 / G3 (TCGA CDR clinical table) | G2 298, G3 123, G1 62 (483; G4 7 and GX dropped) | 0.97 | expression | grade | no |
| X5 | m_thca_mrna | THCA | mRNA cluster (TCGASubtype Subtype_mRNA) | 1: 133, 4: 105, 5: 90, 3: 82, 2: 67 (477) | 0.99 | expression | mRNA cluster | yes (mRNA) |

Per cancer: HNSC 3 (D1, E5, X4), LGG 2, BLCA 2, PRAD 2, LIHC 2, THCA 2, PCPG 1, KIRP 1.
Non-circular subset: 10 tasks (5 driver, 1 epigenetic, 4 expression). Circular: 5 (4 epigenetic, 1 expression).

Label cleaning, decided from label names only:
- GISTIC: "amp" = 2, everything else ("not") = -2 to 1. "del" = -2, everything else = -1 to 2. Low-level gains and one-copy losses
  count as "not", as in the TCGA marker papers. Patients without a copy-number call are left out.
- PRAD Gleason: 6 -> GS6, 7 -> GS7, 8, 9, 10 -> GS8+ (follows the grade-group cut points; 3+4 and 4+3 are not split, to keep 3 classes).
- HNSC grade: keep G1, G2, G3; drop GX; G4 (7 patients) drops by the 25 rule, as LIHC G4 did in F.
- KIRP: type 1 vs type 2 only; other values (unclassified) left out.
- Methylation and mRNA clusters: TCGASubtype columns as in the v199 bank; classes under 25 dropped.
- IDH and TERT: the Ceccarelli 2016 LGG/GBM table already on disk (`data/raw/bioval_v213/gbmlgg_sample.txt`, IDH_STATUS,
  TERT_PROMOTER_STATUS). LGG rows only.

### 2.4 Reserves (used only if a main task fails the builder's checks; same class, first that fits the per-cancer rule)
- Driver: HNSC EGFR amplification (53 of 506; replaces D1 only), BLCA E2F3 amplification (63 of 401; replaces D2 only),
  PAAD CDKN2A two-copy deletion (49 of 176), PRAD RB1 two-copy deletion (46 of 484; replaces D3 only).
- Epigenetic: LGG MGMT promoter methylated vs not (421 vs 88; Cramér's V 0.55 with IDH, so it may only replace E1).
- Expression: LGG histology (astrocytoma 193, oligodendroglioma 189, oligoastrocytoma 127), LIHC mRNA cluster (61, 50, 38, 33).
No replacement after the freeze is committed except for a build failure, logged with its reason.

### 2.5 Overlap with labels already used (label-only check, `overlap_v214.log`)
Highest Cramér's V of each panel task with an old or F label of the same cancer: m_thca_mrna 0.48 (F thca_hist),
m_thca_meth 0.36 (F thca_hist), m_hnsc_meth 0.33 (old hnsc), PRAD PTEN 0.33 (old prad), BLCA CDKN2A 0.25 (F blca_tp53),
LIHC MYC 0.30 (F lihc_cna), LGG IDH 0.24 (old lgg grade). All under 0.5. Within the panel, the largest is LGG TERT vs LGG IDH (0.34).
Excluded by this rule: PRAD methylation cluster (V 0.55 with old prad) and PRAD mRNA cluster (V 0.51).

### 2.6 Candidates checked and left out
| Candidate | Why left out |
|---|---|
| BRCA ERBB2 amplification (76 of 757) | coverage 0.71 (much BRCA methylation is the 27K array); also V 0.47 with PAM50. Tier 2 below. |
| STAD ERBB2 amplification (48 of 365) | coverage 0.83. Tier 2. |
| MYC or EGFR amplification in BRCA, STAD | coverage under 0.90 |
| EGFR amplification or IDH in GBM | GBM has almost no 450K methylation |
| MSI in other cancers | MSI-H (MANTIS above 0.4) with all omics: BRCA 13, CESC 8, HNSC 4, KIRC 4, ESCA 3, LIHC 3, PRAD 3, BLCA 2. All under 25. Only UCEC, STAD, COAD reach 25, and their MSI class is already an old label. |
| CIMP in colorectal | the TCGA 2012 CIMP calls cover 4 patients with 450K in our store; COAD coverage 0.65; the old coadread label already holds MSI |
| CIMP category in stomach | stad is an old set (EBV, MSI classes); coverage 0.80 |
| TMPRSS2-ERG | the old prad label already is the ETS fusion class (ERG 151) |
| THCA RET fusion | about 24 RET fusions in the thca_tcga_pub fusion field (CCDC6-RET 18, NCOA4-RET 3, others 3), under 25 after the omics filter [near the bar, not counted exactly] |
| SARC MDM2 or CDK4 amplification | MDM2 amplification defines dedifferentiated liposarcoma, a class of the F label f_sarc_hist |
| ESCA CCND1, ERBB2, SOX2 amplification | they follow the squamous vs adenocarcinoma split, which F excluded as near-trivial |
| HNSC HPV status (71 vs 413) | viral label other than EBV, rule 4. Mechanism is not single-gene and not methylation. |
| KIRP methylation cluster | n 148 (CIMP class 9) |
| PCPG mRNA cluster | two classes under 25, n 129 |
| BRCA ER status | near PAM50 (Basal vs luminal); BRCA coverage 0.70 |

### 2.7 Tier 2 (optional, coverage 0.65 to 0.90; run only after the main tier; never enters a pass or kill rule)
BRCA ERBB2 amplification (driver), STAD ERBB2 amplification (driver), UCEC endometrioid vs serous histology (expression; run the overlap
check with old ucec first, serous is close to CN-high and may fail V below 0.5), BRCA ductal vs lobular (expression by the rule;
marked, since lobular is tied to CDH1 loss). Reason to run: ERBB2 is the clearest driver label in TCGA. Reason it is not main: the
methylation coverage rule of F.

### 2.8 Contamination and what the paper must say
1. Same patients, new labels: HNSC, PRAD, LGG were old sets; THCA, LIHC, BLCA were F sets; KIRP patients were a class in old kipan.
   PCPG is new to the classifier work. The panel tests new labels, not new patients.
2. LGG IDH and TERT labels were read in the v213 biology check (no classifier). We already know methylation PC1 agrees with IDH
   in 96 percent of tumours, so the IDH route is partly informed. Sensitivity row: all results without E1.
3. PCPG, THCA and LIHC methylation clusters and THCA mRNA clusters are v199 bank tasks. They were pretraining targets for a method we
   dropped (same caveat as F).
4. BRM itself was shaped after seeing the old sets and F. The panel is its first clean test.
5. Five of 15 labels are circular for one input omic. They make the epigenetic class easy for LE-type models and hard for MRNA.
   The non-circular subset is reported for every rule.

---

## 3. What to run

### 3.1 Build (new script `scripts/build_mech_v214.py`, a copy of build_fresh_v208.py)
1. Fetch labels and save the raw responses with the date to `data/raw/mech_v214/`: cBioPortal REST API (GISTIC discrete copy number
   for hnsc, blca, prad, lihc PanCanAtlas studies; clinical fields of prad_tcga, blca_tcga, kirp_tcga), plus files already on disk
   (TCGASubtype, CDR table, the Ceccarelli table). No website block was seen in these checks.
2. Write `data/mech_v214/labels.csv` (task, patient, label, source, field, download date).
3. Reproduction check first, as in v208: rebuild prad and hnsc blocks and compare with the stored npz (must pass, else stop).
4. Per task: cleaning rules of 2.3, the omics intersection, the 25, 150 and 0.90 rules, keep columns measured in at least 90 percent
   of the cohort, write `data/raw/bench_v192/sets/m_*.npz` and the fold file with `bench_data_v193.folds(name, y)`
   (5 x 5 repeated stratified, seed 2026; the set names are new, so these are fresh fold files that depend on labels only).
5. Print class counts and feature counts only. Write `counts_mech_v214.json` to the sets folder and to `docs/mech_v214/`.
CPU, about 30 to 45 minutes, about 20 to 25 GB memory [estimate from v208].

### 3.2 Rows per task (folds 0 to 9)
| Row | Code | Command |
|---|---|---|
| LE (tuned late fusion, all omics) | `late_equal` | `python3 scripts/run_simple_baselines_v193.py --dataset m_x --device cpu --max-folds 10` |
| ENET | `enet_concat` | same run |
| XGB | `xgboost` | same run (CPU, `tree_method='hist'`) |
| L2C | `l2_concat` | same run |
| MRNA | `mrna_only_lr` | `python3 scripts/pilot_harness_v204.py --method mrna_only_lr --datasets m_x --folds 10` (after the line above, it reads the stored late_equal) |

The same run also writes `svm_rbf`, `late_stack` and `best_simple` (pick by inner CV). They are reported, but they are not in the
set of five rows that defines "best" and "regret".
All panel rows use `--device cpu`, so XGB differs a little from the GPU XGB of the old sets and F. Inside the panel all tasks use the same device.

### 3.3 Scoring script (new, `scripts/brm_score_v214.py`, written and tested before the panel is built)
- Inputs: the five rows' `folds.csv` for folds 0 to 9, the frozen route table (a dict in the script, copied from 2.3), and nothing else.
- Smoke test on the old sets only (post hoc): it must reproduce the table in 1.1 to 3 decimals when L2C is left out.
- `--sets` has no default, so it cannot score the panel by accident. One scoring run; the output goes to `docs/BRM_RESULT_v214.md`.

---

## 4. Pre-registered rules

### 4.1 Definitions
- s_r(t): mean macro-F1 over folds 0 to 9 of row r on task t, r in {LE, ENET, XGB, MRNA, L2C}.
- best(t) = max over the five rows. regret_r(t) = best(t) - s_r(t). The best is picked in hindsight, so every policy pays the same
  winner's luck; with 5 rows it is smaller than with the 20 rows of F.
- Policies compared: BRM; always-LE; always-ENET; always-XGB; always-MRNA; always-L2C. Reported only: BRM-b, best_simple (inner-CV pick), oracle.
- The rules use the 15 main tasks. If the builder drops tasks and reserves cannot fill them, the test still runs if there are at least
  12 tasks and at least 4 per class; otherwise the result is "not testable" and no claim is made.

### 4.2 Rules for BRM
- **B1 mean regret.** Mean regret of BRM is below that of every fixed policy, and at least 0.005 below always-LE.
- **B2 wins.** On tasks where BRM's row is not LE (driver and expression tasks, 10), count BRM minus LE: wins above +0.002,
  losses below -0.002, the rest ties (dropped). One-sided sign test p below 0.05. With 10 tasks and no ties this needs 9 wins.
  Also reported, not a rule: the same count against the best fixed policy, and a one-sided Wilcoxon signed-rank test.
- **B3 the biology matters (needed only for the wording "the label's mechanism picks the model").** Shuffle the class labels across the
  15 tasks (keep 5 per class), route, and compute mean regret; 10,000 shuffles, seed 2026. p = share of shuffles with mean regret
  at or below BRM's. Rule: p below 0.05.
- **B4 safety.** No task has BRM regret above 0.050, and no task has BRM minus LE below -0.030.

### 4.3 Outcomes
- **Pass**: B1, B2 and B4. With B3 too, the claim is "a label's mechanism, read before any data, picks a near-best model on new tasks".
  Without B3, the claim is only "this fixed mix of three models beats any single model", and the biology wording is dropped.
- **Works for enough cases** (a weaker, still useful result): B1 and B4 pass, BRM regret is at most 0.010 on at least 10 of 15 tasks,
  and in at least 2 of 3 classes the routed row has the lowest class-mean regret of the five rows or is within 0.005 of it.
  Paper wording: "a simple rule of thumb that is safe and near-best on most new tasks", next to the class table.
- **Kill** (any one): K1 mean regret of BRM is at or above always-LE; K2 B4 fails on 2 or more tasks; K3 in both the driver and
  the expression class the routed row has a higher class-mean regret than LE (the mechanism rule then adds nothing over LE).
  A kill is written up as a pre-registered negative next to P3-X, PaD, QAGG, EBSEL, ARB and DFF.
- Anything else (for example B1 and B4 pass, B2 fails): "safe and better on average, not significant". No change of rules or routes after scoring.

### 4.4 Always reported (decided now)
- Class table: mean regret and mean gain over LE for each of the five rows, per class (driver, epigenetic, expression), and the share
  of tasks where each row is best. This answers "does the winning family follow the mechanism" whatever BRM does.
- Splits: non-circular subset (10 tasks); without LGG IDH (14); cancer level (average per cancer, 8 units, sign test, since tasks in
  one cancer share patients); pathology vs mRNA-cluster tasks inside the expression class.
- BRM-b with the same B1 to B4 numbers, marked secondary.
- BRM vs best_simple. Reading fixed now: if best_simple has lower mean regret than BRM, the honest message is that inner-CV choice is
  enough on these tasks and the biology rule is only an explanation.
- Per-task table with all eight rows and the route.

### 4.5 What the panel cannot show
15 tasks give claims about averages and worst cases over tasks, not about one task. Per-task differences of 0.01 to 0.02 are inside
fold noise (per-set standard error about 0.01 to 0.02). The test is still TCGA (same platforms), so it says nothing about other cohorts.

---

## 5. Compute plan

### 5.1 Cost (from old-set timings on Deepmed2, folds 0 to 9, per fold: hnsc 320 s, prad 453 s, lgg 487 s, ucec 277 s for all simple rows,
XGB 165 to 255 s of that on GPU; mRNA-only 11 s per fold)
| Item | Per task (one worker, 6 to 8 cores) | 15 tasks |
|---|---|---|
| build (all tasks at once) | | 0.5 to 0.75 h, about 25 GB |
| simple rows on CPU (XGB on CPU may be 1 to 2 times slower than GPU here, data are small) | 1.0 to 2.3 h | 15 to 35 worker-hours |
| mRNA-only | 2 to 5 min | under 1 h |
| scoring | | minutes |
All numbers are estimates. Largest tasks: m_hnsc_ccnd1 (506), m_lgg_idh (506), m_prad_pten and m_prad_gleason (about 485).
Tier 2 adds about 8 to 15 worker-hours (BRCA n about 760 is the biggest cost).

### 5.2 Where
- **Main choice: ARC tinkercliffs CPU nodes, 4 workers.** 4 Slurm jobs, 8 cores and 48 GB each, 12-hour limit, `--requeue`; each job takes
  about 4 tasks (big and small mixed) and runs simple rows then mRNA-only per task; each script already resumes from `folds.csv`.
  Stage the new npz and fold files to `<cluster-root>` as for the sealed and F runs; copy results back to Deepmed2.
  Expected wall time 4 to 9 hours after the jobs start. CPU queue wait and partition name not checked yet **[unverified]**; check with
  `squeue` and `sinfo` on the day. No GPU, so the gpu-queue-pick skill is not needed.
- **Fallback: Deepmed2 with 2 workers** (tmux `mosaic_v214_w0`, `mosaic_v214_w1`). At 18:38 on 2026-11-05 it had 20 cores, load about 9 from
  other users and 33 GB free. Four workers at 6 threads each would oversubscribe it. About 10 to 18 hours wall.
- GPU only if XGB on CPU takes more than 3 times its GPU time on the first task. Then move only XGB to one GPU after running the
  gpu-queue-pick skill, and use the same device for every panel task (rerun XGB on the tasks done on CPU).
- Never stop or pause other users' jobs. Save `folds.csv` after every fold (the scripts already do).

### 5.3 Order and what is frozen when
| Step | What | Frozen before it | Compute |
|---|---|---|---|
| 1 | Commit this plan and `docs/FREEZE_v214.md` (sections 2 and 4 copied, plus the code hash of the scoring script). Git, no AI co-author lines. | routes, tasks, rules | none |
| 2 | Write `brm_score_v214.py`; smoke test on old sets (must reproduce 1.1) | step 1 | minutes |
| 3 | Write and run `build_mech_v214.py`; commit `counts_mech_v214.json` and any reserve swap with its reason | step 1 | under 1 h |
| 4 | Run the five rows on 15 tasks | step 3 commit | 4 to 9 h wall on ARC |
| 5 | One scoring run; write `docs/BRM_RESULT_v214.md`; add v214 to `docs/EXPERIMENT_LEDGER.md` | | minutes |
| 6 | Tier 2 if wanted | | 8 to 15 worker-hours |
Allowed between steps 3 and 5: crash fixes that change no setting, each logged with its commit. Not allowed: changing a route, a task,
a cleaning rule, a row, a fold, a threshold.

---

## 6. Honest chance estimate

| Part | My chance | Reason |
|---|---|---|
| Builder keeps at least 12 tasks with 4 per class | 85 to 90 percent | counts are checked; KIRP (152) and PCPG (173) are near the n bar |
| Driver class: ENET mean regret below LE | 50 to 60 percent | prostate says yes, but binary copy-number labels are easier and LE also sees the gene |
| Expression class: MRNA mean regret below LE | 35 to 45 percent | mRNA clusters favour MRNA, but pathology labels went the other way on 5 of 7 old and F sets, and 4 of 5 expression tasks here are pathology |
| B1 | 35 to 45 percent | |
| B2 (9 of 10 wins) | 10 to 15 percent | a high bar with 10 tasks and fold noise of 0.01 to 0.02 |
| B4 | about 70 percent | the mRNA-only route on a pathology task is the main risk |
| B3 | 20 to 30 percent | with 15 tasks a shuffle test is weak unless the class signal is large |
| Full pass (B1, B2, B4) | 10 to 15 percent | |
| Works for enough cases | 30 to 40 percent | |
| BRM-b beats BRM | about 60 percent | it removes the known weak route, but it was written after seeing that weak route |

What we get even if BRM fails: 15 new pre-registered benchmark tasks (36 cohorts in total with old and F) and the class table of 4.4,
which tests the paper's central explanation (the winning model family follows the label's biology) on tasks picked before any score.
That table is the main value of the run. A BRM pass would add a small, readable rule of thumb, not a headline method.
