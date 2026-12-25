# Pre-registration v219: non-circular epigenetic labels (Part 1) and the A4 spike-in (Part 2)

Status: lead reviewed 2026-11-14 (see "Lead review"). Frozen at commit C1.
No model was fit. No new label was compared with any omic value. The only server work was a label-only check (section 1.2):
labels from cBioPortal, the list of store patients that have all three omics, and the `y` and `ids` arrays of earlier sets.

Read before writing: docs/PREREG_v217_mechanism_panel.md (all sections, including 5 on A4 and 8 to 10),
docs/RESULT_v217_mechanism_panel.md, docs/STATUS_v217.md, docs/FREEZE_v217.md, docs/mech_v217/*.json,
docs/EXPERIMENT_LEDGER.md (tail, E10 to E26), scripts/check_labels_v214.py, scripts/check_labels_v217_a1.py,
scripts/bench_data_v193.py, scripts/arc_mech_v217.slurm, and on Deepmed2 scripts/dosesplit_lib_v215.py (gene table) and the
fold timing columns of artifacts/bench_v193/simple/r_*/folds.csv.

---

## Lead review (2026-11-14, before the C1 commit)

- Part 1 verdict is NOT TESTABLE. Only one non-circular epigenetic task passes the rules (HNSC NSD1, 228 new patients). The lead accepts this.
- SETD2 and every other gene stay unmarked. HPV and BRAF are not added. The SETD2 decision slot in 1.5 is closed as "not marked".
- NSD1 runs as the descriptive check only, exactly as 1.7 says. No pass or fail, no p value, never pooled into the v217 test.
- Part 2 (A4 spike-in) runs as planned: GRCh37 BioMart gene-midpoint rule (2.2) and in-job planting (2.3).
- Commit points: C1 = this file, the two scripts, docs/mech_v219/*.json and docs/FREEZE_v219.md. C4 = A4 freeze (2.5), before any A4 row is fit.
- Result text uses ratios and relative changes, not signed point differences.

---

## 0. Short answer

- **Part 1 result of the label check: only 1 non-circular epigenetic task passes the frozen rules.** It is HNSC NSD1 mutation on
  the 228 HNSC patients outside the 2015 marker-paper cohort (mut 32, wt 196). It is "marked" (NSD1 was accepted by the lead in
  v217, decision 9.9). Every other candidate fails: by the class rule (HPV, BRAF V600E, chromatin genes), by size (IDH outside
  glioma, MLH1 splits within MSI), or by overlap (MSI and EBV are the old ucec, stad and coadread classes, V 0.85 to 1.0, with
  at most 7 fresh patients in any class).
- **Primary endpoint (fixed now, for this and any later round):** on the new non-circular epigenetic tasks, L2C must have the lowest
  mean regret of the three mapped rows (ENET, MRNA, L2C), and its edge over the other two mapped rows must be larger than on a
  frozen comparison set of 16 non-circular driver and expression tasks (class-shuffle, exact enumeration, one-sided p below 0.01).
  Minimum: 4 non-circular epigenetic tasks.
- **Verdict now: NOT TESTABLE (1 task, minimum 4).** The round still runs the one task as a pre-registered single-task check
  (descriptive, no p value) and the paper uses the fallback wording of section 1.8.
- **Power, if 4 to 8 tasks existed:** 0.08 to 0.60 at the bar if the true effect is like the 4 earlier non-circular epigenetic
  labels (MSI and EBV subtypes, IDH); above 0.98 if it is like the methylation clusters of v217. So even a full panel would be weak
  in the realistic case. Against expression tasks alone the realistic power is near 0: on non-circular epigenetic labels seen so far,
  the L2C edge (0.002 to 0.011) is the same size as on expression tasks (mean 0.005).
- **HPV:** a new round cannot put HPV in the class test. Rule 4 of the frozen class rule names "viral labels other than EBV" as
  outside. Adding it now would change the rule after the result is known (section 1.4).
- **Part 2 (A4) gene-position rule:** gene positions come from the repo file `data/raw/dose_v215/biomart_grch37_genes.tsv`
  (Ensembl GRCh37 BioMart export, sha256 `4120b842...d9444`), read by the frozen v215 function `gene_table()`. The 5 nearest genes are
  the 5 set mRNA columns on the same chromosome with the smallest distance between gene midpoints. Planting runs inside each ARC job
  from the three parent sets, from a small frozen plant file, so no synthetic set is written to disk.
- **A4 changes from v217 section 5 (each with a reason, section 2.4):** the coupled mRNA drop of the epigenetic plant now scales with
  the strength; the null check uses an upper bound only; the four strengths of one replicate share classes and genes; the driver gene
  must have its 5 neighbours within 2 Mb. Grid (108 + 9 tasks), strengths (oracle AUC 0.70, 0.80, 0.90, 0.97) and the pass bar are unchanged.
- **Compute:** about 45 to 75 GPU-hours on falcon A30 (Part 1 about 1, A4 about 40 to 70) plus 1 to 2 CPU-hours (A4 calibration).
  About 22 GPU jobs. One build process on Deepmed2. Ledger rows E27 to E33.

---

## 1. Part 1: epigenetic labels defined without methylation data

### 1.1 What is fixed from v217 and not changed
- Class rule: PREREG_v217 section 1.1 (from PLAN_v214 2.1, frozen at commit 828bc81). Rule 1 (epigenetic) covers a label defined by
  DNA methylation, by mismatch-repair failure (MSI), by EBV, or by a mutation whose main known effect is a genome-wide methylation change
  (IDH1 or IDH2). Rule 4 puts outside: point mutations that change a protein but not its mRNA amount (TP53, KRAS, PIK3CA, BRAF V600E),
  stage, survival, and viral labels other than EBV.
- Size and coverage: primary tumours, one sample per patient, all three omics in data/pretrain_v198; classes under 25 dropped;
  n at least 150 and at least 2 classes; tier A coverage at least 0.90, tier B 0.65 to 0.90.
- Overlap: dropped if Cramer's V is 0.5 or more with any label already used with omics in the same cancer, on the shared patients
  (at least 50 shared, else not computable and the task stays). Earlier labels now include the 23 v217 r_* tasks.
- Class-to-row map: docs/mech_v217/class_map_v217.json (driver ENET, epigenetic L2C, expression MRNA). Not recomputed.
- Rows, folds, metric: as v217 section 2 (five rows, 5 x 5 repeated stratified folds, seed 2026, folds 0 to 9, macro-F1, regret against
  the best of five). XGB on cuda, falcon A30.
- Circular: a label defined from one of our input omics. "Non-circular epigenetic" here means: epigenetic by rule 1, and defined
  from DNA mutation, virus status, a fusion, or a clinical assay that does not read DNA methylation.

### 1.2 How the candidates were checked (2026-11-14, labels only)
- Script `scripts/check_labels_v219.py` (sha256 `6da780d4c81fd3b5f2534d66d7f03a970972a789eeefb1220eb1939593202412`), run once on
  Deepmed2 in tmux `mosaic_v219_labels`, nice 10, one process. Log `logs/v219_label_check.log`.
- Store patients with all three omics: `artifacts/bench_v219/have3_ids.csv` (the v214 `have3()` function; sha256 `f92fa36c...b0`).
- Sources: cBioPortal PanCanAtlas MC3 mutations (`<study>_tcga_pan_can_atlas_2018_mutations`, sample list `_sequenced`, primary
  tumours, non-silent), PanCanAtlas clinical attributes `SUBTYPE` and `MSI_SCORE_MANTIS` (MSI-H if above 0.4, as v214).
- Overlap V: against the `y` of every earlier set in `data/raw/bench_v192/sets/` whose patients are in the same cancer.
- "Fresh-patient version": if a candidate fails V against an earlier set, the script also counts the candidate on the patients who carry
  no label of that earlier set. Such a version is a new label on patients never used with the failing label, so the overlap rule is met
  as written. It was chosen after seeing label-only V values, never a score, and it is flagged in every table.
- Outputs: `docs/mech_v219/label_check_v219.json` (sha256 `3b565c9e...84b0`), `docs/mech_v219/overlap_v219.json` (sha256 `199b5239...4b0`),
  server `artifacts/bench_v219/cand_labels_v219.csv.gz` and `artifacts/bench_v219/nsd1_fresh_labels.csv`.

### 1.3 Candidate table
Counts are labelled patients, then those with all three omics. "V max" is the largest V with any earlier label of the same cancer.

| # | Candidate | Cancer | Label source, column | Counts (all 3 omics) | Cov., tier | V max (with) | Class by frozen rule | Non-circ. | Citation | Verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | HPV status | HNSC | PanCanAtlas patient `SUBTYPE` (HNSC_HPV+ / HNSC_HPV-) | 487 / 484: HPV+ 71, HPV- 413 | 0.994 A | 0.527 (old hnsc) | outside (rule 4) | yes | TCGA HNSC 2015, Nature 517:576, PMID 25631445 | **out: rule 4** (and V fails on the full cohort; fresh version 34 vs 177) |
| 2 | HPV status | CESC | not queried | almost all HPV positive | | | outside (rule 4) | yes | TCGA CESC 2017, Nature 543:378, PMID 28112728 | **out: rule 4**; no negative class of 25 is expected **[count unverified]** |
| 3 | IDH1 R132 or IDH2 R140/R172 | all non-glioma cohorts | MC3 mutations, `proteinChange` | largest: CHOL 7 of 36; LIHC 6 of 357; PRAD 4 of 489; SKCM 4 of 71; SARC 1 of 252; others 0 to 2 | | | epigenetic (rule 1) | yes | Figueroa 2010, Cancer Cell 18:553, PMID 21130701; CHOL: Farshidfar 2017, Cell Rep 18:2780, PMID 28297679 | **out: size**. LAML is not in the store. TCGA SARC has no chondrosarcoma |
| 4 | NSD1 non-silent, full cohort | HNSC | MC3, Entrez 64324 (as v217 E14) | 515 / 503: mut 59, wt 444 | 0.977 A | 0.600 (m_hnsc_meth) | epigenetic (marked, lead 9.9) | yes | Papillon-Cavanagh 2017, Nat Genet 49:180, PMID 28067913; Weinberg 2019, Nature 573:281, PMID 31485078 | **out: V** (same as v217) |
| 5 | **NSD1, fresh patients** | HNSC | same label, on patients not in `hnsc` or `m_hnsc_meth` (the 276 tumours of the 2015 cohort) | mut 32, wt 196 (228) | 0.977 A (cohort value) | 0.131 (m_hnsc_grade); 0.107 m_hnsc_ccnd1; 0.06 r_hnsc_cdkn2a; 0.03 d_hnsc_egfr; 0.028 r_hnsc_sox2; hnsc and m_hnsc_meth not computable (0 shared) | epigenetic (marked) | yes | as row 4 | **KEPT** as `n_hnsc_nsd1f` |
| 6 | MSI-H (MANTIS above 0.4) | UCEC | PanCanAtlas sample `MSI_SCORE_MANTIS` | 526 / 413: MSI-H 130, MSS 283 | 0.785 B | 0.849 (old ucec); 0.581 r_ucec_meth | epigenetic (rule 1) | yes | Kautto 2017, Oncotarget 8:7452, PMID 27980218; Bonneville 2017, JCO Precis Oncol, PMID 29850653; Simpkins 1999, Hum Mol Genet 8:661, PMID 10072435 | **out: V**; fresh version 3 vs 3 |
| 7 | MSI-H (MANTIS) | STAD | same | 437 / 367: MSI-H 64, MSS 303 | 0.84 B | 1.0 (old stad) | epigenetic | yes | TCGA STAD 2014, Nature 513:202, PMID 25079317 | **out: V**; fresh 5 vs 26 |
| 8 | MSI-H (MANTIS) | COAD+READ | same | 553 / 370: MSI-H 63, MSS 307 | 0.669 B | 0.916 (old coadread) | epigenetic | yes | Herman 1998, PNAS 95:6870, PMID 9618505 | **out: V**; fresh 7 vs 21 |
| 9 | Within MSI-H: MLH1 mutated vs not | UCEC / STAD / COADREAD | MANTIS plus MC3 MLH1 | UCEC 16 vs 107; STAD 9 vs 55; COADREAD 12 vs 50 | | | epigenetic (MSI split) | partly (the "not mutated" group mixes silenced and other causes; silencing itself needs methylation) | as rows 6 to 8 | **out: size** |
| 10 | Within MSI-H: any MMR gene mutated vs not | same | MLH1, MSH2, MSH6, PMS2 | UCEC 50 vs 73 (V 0.508 with old ucec); STAD 22 vs 42; COADREAD 26 vs 36 | | | epigenetic (MSI split) | partly | as above | **out: size** |
| 11 | BRAF V600E | COAD+READ | MC3 `proteinChange` V600E | 530 / 366: mut 36, wt 330 | 0.691 B | 0.590 (old coadread) | outside (rule 4 names BRAF V600E) | yes | Weisenberger 2006, Nat Genet 38:787, PMID 16804544 (CIMP link) | **out: rule 4** (and V) |
| 12 | SETD2 non-silent | KIRC | MC3 | 402 / 276: mut 40, wt 236 | 0.687 B | only `kipan` (one KIRC class, V 0) | not clearly rule 1: main effect is loss of H3K36me3; DNA methylation change is downstream | yes | Tiedemann 2016, Oncotarget 7:1927, PMID 26646321; TCGA KIRC 2013, Nature 499:43, PMID 23792563 | **out by default** (lead may mark it before C0, see 1.5) |
| 13 | BAP1, PBRM1 non-silent | KIRC | MC3 | BAP1 25 vs 251; PBRM1 108 vs 168 | 0.687 B | kipan only | not rule 1 (histone deubiquitinase; SWI/SNF) | yes | TCGA KIRC 2013 | **out: rule** |
| 14 | ARID1A, KMT2D, KMT2C, EZH2 | UCEC, STAD, BLCA, HNSC, LUSC, LUAD, PRAD, LIHC | MC3 | e.g. UCEC ARID1A 174 vs 230 (V 0.578 old ucec); STAD ARID1A 91 vs 275 (V 0.611); BLCA KMT2D 114 vs 289 (V 0.185) | | | not rule 1 (chromatin regulators; rule 4 point mutations) | yes | | **out: rule** |
| 15 | EBV | STAD | PanCanAtlas `SUBTYPE` STAD_EBV vs rest | 383 / 343: EBV 29, other 314 | 0.896 B | 1.0 (old stad) | epigenetic (rule 1) | yes | TCGA STAD 2014 | **out: V**; fresh: 0 EBV |
| 16 | DNMT3A or TET2 non-silent | LUAD | MC3 | 514 / 451: mut 28, wt 423 | 0.877 B | 0.159 (r_luad_meth) | not clearly rule 1: 21 of 28 are missense of unknown effect; truncating or DNMT3A R882 only 7 | yes | Figueroa 2010 (TET2 in LAML only) | **out: rule** (functional version fails size) |
| 17 | DNMT3A or TET2; SDHx or FH | UCEC | MC3 | 49 vs 355; 31 vs 373 (mostly passengers in hypermutated tumours) | 0.781 B | 0.531 and 0.564 (old ucec) | not clearly rule 1 | yes | | **out: V** |
| 18 | DNMT3A/TET2, SDHx/FH in other cohorts | all | MC3 | all under 25 mutants (largest: COADREAD 23, BLCA SDHx/FH 20) | | | | yes | | **out: size** |
| 19 | Germline SDHx | PCPG | no downloadable label (v217 9.2) | | | | epigenetic (marked) | yes | Letouze 2013 | **out: no label** |

Note on KIRC coverage: v217 9.2 gave 0.55 to 0.58. That figure used all KIRC store patients. For a mutation label the denominator is
the labelled (sequenced) patients, which gives 0.687 (tier B). It does not change any verdict here, because the KIRC genes fail the class rule.

### 1.4 HPV: can a new round include it?
No, not in the class test. Reasons:
1. Rule 4 of the frozen class rule says "viral labels other than EBV" are outside the panel. v217 amendment 1 (9.2) applied it.
2. The claim being tested is "the class read from the label by the frozen rule predicts the winning row". Moving HPV into rule 1
   after the v217 result is known would change the rule, so the result would no longer test the frozen claim.
3. The biology is not a clean fit either. HPV acts mainly through the E6 and E7 proteins on p53 and RB. Methylation changes in HPV
   positive tumours are real but secondary.
4. Even if it were allowed, the full-cohort label fails overlap (V 0.527 with the old hnsc mRNA clusters, where the Atypical class is
   enriched for HPV). Only the fresh-patient version (34 vs 177) would pass size and overlap.
If the lead wants it, HPV can be run once as a labelled probe outside the rule, reported apart and never pooled into any test.
This file does not include it.

### 1.5 Kept list (applied once; frozen at C1)
| Set | Cancer | Class | Tier | Circular | n | Classes | Definition |
|---|---|---|---|---|---|---|---|
| n_hnsc_nsd1f | HNSC | epigenetic (marked) | A | no | 228 | wt 196, mut 32 | NSD1 any non-silent MC3 call vs sequenced with no call; primary tumours; patients not in `hnsc.npz` or `m_hnsc_meth.npz`; label file `artifacts/bench_v219/nsd1_fresh_labels.csv` |

Lead decision slot (to fill before C0, one line, as v217 9.9): KIRC SETD2 (row 12) is out by default. If the lead marks it as
epigenetic by the NSD1 precedent (both are H3K36 writers whose loss changes DNA methylation), it is added as `n_kirc_setd2`
(tier B, mut 40, wt 236). Either way the count stays below the minimum of 4.

### 1.6 Primary endpoint (fixed now; applies to this round and to any later round that adds tasks)
- **Units.** E = the new non-circular epigenetic tasks. C = a frozen comparison set: the 16 non-circular driver and expression tasks of
  v217 (10 driver: r_hnsc_cdkn2a, r_hnsc_sox2, r_blca_ccnd1, r_prad_myc, r_cesc_sox2, r_sarc_cdkn2a, r_lgg_cdkn2a, r_esca_cdkn2a,
  r_sarc_rb1, r_esca_myc; 6 expression: r_cesc_hist, r_paad_hist, r_stad_lauren, r_brca_lobular, r_ucec_grade, r_stad_grade).
- **Why this null and not a new matched set.** (a) No new non-circular expression task passes the rules: every unused histology or grade
  label failed size or overlap in v217 section 8 and 10, and none new was found here. A matched new set would be drivers only.
  (b) The 16 tasks were scored after the map was frozen, so they are out of sample for the map. Earlier tasks (old 9, v214 15) are not
  used because the map was chosen to fit them, which would make L2C look worse there by construction. (c) Their scores are known now, so
  the comparison distribution is fixed before any E task exists; there is no choice left after the E scores are seen.
- **Per-task edge.** A(t) = mean(regret_ENET(t), regret_MRNA(t)) minus regret_L2C(t). Positive means L2C beats the other two mapped rows.
- **Condition 1 (within class).** Over E, mean regret of L2C is below the mean regret of ENET and below the mean regret of MRNA.
- **Condition 2 (class-shuffle).** T = mean of A over E. Null: choose |E| tasks at random from E plus C and take the mean of A; exact
  enumeration of all subsets (100,000 random subsets, seed 2026, if there are more). p = share of subsets with mean A at or above T.
  One-sided.
- **Pass:** condition 1 holds and p below 0.01.
- **Minimum:** at least 4 tasks in E (the v217 per-class minimum). Fewer: NOT TESTABLE, no claim either way.
- **Secondary (never decides):** the same test with C restricted to the 6 expression tasks; per-task table with all eight rows; the
  Nadeau and Bengio corrected paired t statistic over folds 0 to 9 for L2C vs ENET and L2C vs MRNA in each E task (descriptive).
- **Power** (`scripts/power_v219.py`, sha256 `ca56be38...b6`; tasks drawn from a reference set with N(0, 0.01) noise on each row score,
  300 panels per cell, 2,000 subsets). Chance of a pass at p below 0.01, with condition 1:

| Reference effect for E | k = 1 | k = 2 | k = 4 | k = 6 | k = 8 |
|---|---|---|---|---|---|
| Realistic: the 4 earlier non-circular epigenetic tasks (old ucec, stad, coadread, m_lgg_idh; A from 0.002 to 0.011) | 0 (lowest possible p is 1/17) | 0.00 | 0.08 | 0.32 | 0.60 |
| Same, expression-only comparison set | 0 | 0 | 0.00 | 0.00 | 0.00 |
| Optimistic: the 5 v217 methylation-cluster tasks (A from 0.05 to 0.15) | 0 | 0.98 | 1.00 | 1.00 | 1.00 |

  Plain reading: the comparison set has A of minus 0.053 on drivers (L2C is poor there) and plus 0.005 on expression tasks. On the 4
  earlier non-circular epigenetic labels, A was only 0.002 to 0.011, and L2C had the lowest regret of the three mapped rows on 1 of 4
  (stad; m_lgg_idh was a tie with ENET at 0.0000 vs 0.0000). So if those labels are typical, a pass would come mostly from L2C being
  poor on drivers, and the edge over expression tasks would not be seen at all. This is stated in the paper whatever the outcome.

### 1.7 Verdict now and what still runs
- E has 1 task (2 if the lead marks SETD2). Minimum 4. **Primary: NOT TESTABLE.** No new driver or expression task is built.
- Still run, as a pre-registered single-task check (descriptive, no p value, never pooled into the v217 test): `n_hnsc_nsd1f`
  (and `n_kirc_setd2` if marked). Pre-registered prediction: L2C has the lowest regret of ENET, MRNA and L2C. Reported as hit or miss
  with the full row table and the secondary t statistics. A miss is not strong evidence against the claim, and a hit is not evidence for
  it; one task cannot speak for a class.
- Also reported (stored scores, already known, in-sample for the map): the table of the 4 earlier non-circular epigenetic tasks in 1.6.

### 1.8 Fallback wording for the paper (fixed now)
Main text, after the v217 result:
> "On 23 new tasks chosen before any score, the mechanism class predicted the winning model family (p = 0.00036). The epigenetic part
> of this result rests on labels defined by DNA methylation clusters, which favour methylation-heavy models by construction. Labels that
> act through DNA methylation but are defined without methylation data are rare in TCGA: after the size and overlap rules only one
> remained (NSD1 mutation in head and neck cancer, on patients outside the 2015 cohort), too few for a class-level test. On the four such
> labels used to fix the map (MSI and EBV subtypes and IDH mutation), the epigenetic row was within 0.013 of the best row but was the best
> of the mapped rows on only one. We therefore do not claim that the epigenetic arm holds for labels that are not defined by methylation."

Then one sentence for the NSD1 task (hit: "On the one such new task, the epigenetic row had the lowest regret of the mapped rows";
miss: "On the one such new task, it did not"), and one sentence for the A4 epigenetic arm (section 2), which is the controlled test of a
methylation-acting signal on labels that are not methylation clusters. Limitations: list the candidate table of 1.3 in the appendix.
Not allowed in any case: "biology decides which model wins for epigenetic labels" without the circular caveat; any pooled test that
mixes the NSD1 task into the v217 primary.

---

## 2. Part 2: A4 spike-in simulation (replaces v217 section 5 where stated)

### 2.1 Unchanged from v217 section 5
Cohorts HNSC, BLCA, PRAD from the parent sets `r_hnsc_cdkn2a` (506), `r_blca_ccnd1` (401), `r_prad_myc` (484) with their real label
thrown away; 2 classes with class 1 a random 25 percent; 3 replicates; three plants (driver, epigenetic, expression program) plus null;
strengths set by oracle AUC 0.70, 0.80, 0.90, 0.97 by bisection on the synthetic data only; 3 x 3 x 4 x 3 = 108 tasks plus 9 null tasks;
the five rows plus the reported rows, same code; folds 0 to 4 from `bench_data_v193.folds` on the synthetic labels; set names
`s_<cohort>_<mech>_<strength>_<rep>`; the map of FREEZE_v217; the pass bar of 5.5 (map wins in at least 22 of the 27 cells with oracle
AUC at least 0.80, and in at least 6 of 9 such cells for each mechanism; a win is best or within 0.005 of best); the reported items of 5.5
and the limits of 5.6.

### 2.2 Gene-position rule (the blocker)
- File: `data/raw/dose_v215/biomart_grch37_genes.tsv`, already in the repo (Deepmed2), sha256
  `4120b842d0a409348873f2e4efa4b25cd58d2ae22df119145774df08a17d9444`, 67,198 lines, columns NCBI gene id, HGNC symbol, chromosome,
  gene start, gene end. It is an Ensembl GRCh37 BioMart export made for v215 on 2026-11-05 (hg19 coordinates). The exact BioMart archive
  release was not written down **[unverified; the implementer records it in FREEZE_v219 if the v215 log shows it]**. The hash pins the
  file, so the rule is fixed either way. Copy it to ARC in the same tar stream as the scripts (2 MB).
- Reader: the frozen v215 function `gene_table()` in `scripts/dosesplit_lib_v215.py`, unchanged: autosomes 1 to 22 only, rows without a
  symbol dropped, one row per symbol (lowest start), midpoint = (start + end) / 2.
- A set mRNA column (HGNC symbol) has a position if its symbol is in that table. Columns without a position are never planted.
- The 5 nearest genes of a planted gene g: among positioned set mRNA columns on the same chromosome, excluding g, the 5 with the smallest
  absolute midpoint distance to g; ties by symbol in alphabetical order.
- Driver gene pool (new restriction, label-free): positioned genes in the middle 50 percent of median and of SD (as v217), whose 5th
  nearest neighbour is within 2 Mb of the gene. Reason: a real focal amplicon is small (CCND1 to FGF19 and CTTN is under 1 Mb); without a
  cap, a gene in a gene-poor region would drag neighbours many Mb away.

### 2.3 In-job planting (no synthetic set is written)
- New module `scripts/spike_v219.py` with `build(name)` that returns `(blocks, y, ids)` for an `s_*` name. It loads the parent npz,
  replaces `y` with the random classes, applies the plant to copies of the arrays in memory, and checks the result against the plant file.
- One branch added to `bench_data_v193.load`: if the name starts with `s_`, return `spike_v219.build(name)`. Nothing else in the loader
  changes, so every row and `pilot_harness_v204.py` (which calls the same loader) see the same synthetic data. This is a code
  path change that changes no setting for any existing set; its diff and hash go into FREEZE_v219.
- Plant file `artifacts/spike_v219/plant_spec.json` (small; made by the calibration job, section 2.5): for each task, parent set, seed,
  class-1 patient ids, planted gene symbols or probe ids, signs, strength value, achieved oracle AUC, and a sha256 of `y`.
- Guard in `build()`: the rebuilt `y` hash must match, and the oracle AUC must match the file within 0.001; otherwise the job stops.
- Only fold files (labels only, small) and row outputs are written. Memory: about 3 to 5 GB per task (parent arrays plus one planted copy).

### 2.4 Changes to v217 section 5, each with its reason
1. **Epigenetic plant, mRNA echo.** v217: "lower their mRNA by 0.25 x SD per gene", a fixed size. With 100 genes this gives a pooled
   mRNA signal that does not shrink with the strength; by a rough estimate (mean gene correlation 0.05 to 0.1) its oracle AUC is about
   0.7 **[estimate, not measured]**, as large as the weakest methylation target. Then the "epigenetic" cells at 0.70 and 0.80 would be
   mRNA plants. New rule: the per-gene mRNA drop m (in SD units, same for all 100 genes) is set by bisection so that the mRNA-only oracle
   (minus the mean z-score of the 100 genes' mRNA) has AUC = 0.5 + 0.25 x (target - 0.5): 0.55, 0.575, 0.60, 0.6175. The mRNA channel
   is then always a weak echo of the methylation signal.
2. **Epigenetic plant, probes.** "Promoter beta" of a gene = mean of its promoter probes (TSS1500, TSS200, 5'UTR, 1st exon) from
   `pad_features_v210.load_cpg_map()`, the map used by share_prep_v217. The plant adds g to every such probe (clip to 0 to 1). The gene
   pool is genes whose promoter median beta (all patients) is below 0.2 and that have an mRNA column (as v217).
3. **Null check.** v217: "macro-F1 within 0.05 of 0.5". With 25 percent class 1, a model that predicts only the larger class scores
   about 0.43, so the old check could stop the run with no fault. New: each row's mean macro-F1 over the 9 null tasks is at most 0.55,
   and no null task has a row above 0.60. Else stop and debug, before any planted task is scored.
4. **Pairing across strengths.** Classes and planted genes depend on (cohort, mechanism, replicate) only. Seed = 2026 + 100 x cohort
   index (HNSC 0, BLCA 1, PRAD 2) + 10 x mechanism index (driver 0, epigenetic 1, program 2, null 3) + replicate (0 to 2). The four
   strengths of one replicate differ only in strength. v217 did not say; this makes strength steps cleaner.
No other change. Program plant, strengths, grid, rows, folds and pass bar are as in v217.

### 2.5 Calibration and A4 freeze
- One ARC tinkercliffs CPU job (normal_q, tc_normal_short, 8 cores, 48 GB, 2 h) runs `spike_v219.py --calibrate` on the three parent
  sets: draws classes and genes, bisects delta, g, e and the echo m to within 0.005 of each target AUC, runs the unit tests (oracle AUC
  within 0.01; null classes give oracle AUC within 0.5 +/- 0.05 for a random gene score), writes `plant_spec.json`.
- Copy `plant_spec.json` back (one ssh call), write `docs/FREEZE_v219_A4.md` with its sha256, commit (C4) **before any A4 row is fit**.

---

## 3. Part 3: build and run plan

### 3.1 Steps and commit points
| Step | What | Where | Compute | Commit |
|---|---|---|---|---|
| 0 | Lead review; fill the SETD2 decision line (1.5); commit this file, `scripts/check_labels_v219.py`, `scripts/power_v219.py`, `docs/mech_v219/*.json` as "v219 prereg". No AI co-author lines | local, then Deepmed2 repo | none | C0 |
| 1 | Write `docs/FREEZE_v219.md`: kept list (1.5), primary rule (1.6), A4 rules (2.2 to 2.4), sha256 of every script and data file named here, the ledger E27 row | Deepmed2 | minutes | **C1 "v219 freeze": before any set is built and before A4 calibration** |
| 2 | Build `n_hnsc_nsd1f` (and `n_kirc_setd2` if marked): copy `scripts/build_mech_v217.py` to `scripts/build_mech_v219.py`, read labels from `artifacts/bench_v219/nsd1_fresh_labels.csv`; write `data/raw/bench_v192/sets/n_*.npz`, fold files, `docs/mech_v219/counts_v219.json` | Deepmed2, tmux `mosaic_v219_build`, nice 10, one process (about 25 GB, about 1 h; the slow part is loading the omics tables) | 1 process | C2 |
| 3 | Write `scripts/spike_v219.py` and the loader branch (2.3); local unit test on a tiny fake set | local | minutes | with C3 |
| 4 | Stage to ARC in **one tar stream**: n_* sets, their fold files, new scripts, `biomart_grch37_genes.tsv`, slurm files (3.2). Check sha256 in the same ssh call | Deepmed2 to Mac to ARC | under 1 h at about 3 MB/s (one set about 0.5 GB) | C3 (scripts) |
| 5 | A4 calibration job (2.5); copy back `plant_spec.json` | ARC tinkercliffs CPU | 1 to 2 CPU-h | **C4 "v219 A4 freeze"** |
| 6 | gpu-queue-pick, then submit Part 1 (1 job) and all A4 GPU jobs (3.4) in **one ssh call** | ARC falcon A30 | 3.4 | none |
| 7 | Null check on the 9 null tasks first (they are in the first job of each cohort); stop if 2.4 item 3 fails | ARC, one ssh call | | none |
| 8 | Copy results back in one tar stream; score Part 1 once (`scripts/score_v219.py`: per-task table, condition 1, secondary t, NOT TESTABLE verdict for the primary); write `docs/RESULT_v219_epigenetic.md` | Deepmed2 or local | minutes | C5 |
| 9 | Score A4 once (`scripts/score_spike_v219.py`, pass bar 2.1); write `docs/RESULT_v219_spikein.md` | Deepmed2 or local | minutes | C6 |

Runner guards: refuse any `n_*` or `s_*` name unless `docs/FREEZE_v219.md` exists and its commit hash is in the ledger; for `s_*` also
require `docs/FREEZE_v219_A4.md` and a matching `plant_spec.json` hash. No score file of an `n_*` or `s_*` task is read before step 8 or 9.

### 3.2 ARC rules
- ARC refuses many quick logins. Use at most one ssh call per action: one for staging (tar stream plus hash check), one for the
  calibration sbatch, one for all GPU sbatch lines, then one status check every 30 to 60 minutes (a single call:
  `squeue -u sajib -M falcon,tinkercliffs` plus a `ls COMPLETE` listing). No loops of ssh calls. If a login is refused, wait 15 minutes.
- Staging command shape (one stream, resumable by re-running for missing files only):
  `ssh deepmed2 'cd MOSAIC && tar cf - <files>' | ssh arc 'cd <cluster-root> && tar xf - && sha256sum <files>'`.
- Parent sets for A4 are already on ARC from v217. Check their sha256 in the staging call; restage only if a hash differs.
- GPU jobs: `sbatch -A <account> -M falcon -p a30_normal_q --gres=gpu:a30:1 --qos=fal_a30_normal_short -t 5:00:00 --requeue`, 16 cores,
  64 GB, as `scripts/arc_mech_v217.slurm`. New file `scripts/arc_spike_v219.slurm`: for each task, `run_simple_baselines_v193.py --dataset
  <s_name> --device cuda --max-folds 5`, then `pilot_harness_v204.py --method mrna_only_lr --datasets <s_name> --folds 5`; same done-guards.
  Part 1 uses `arc_mech_v217.slurm` unchanged with `--max-folds 10`.
- Run the gpu-queue-pick skill before every GPU submission. Keep A30 (the device of v214 and v217) even if the skill picks another GPU,
  as v217 did; log the check in `logs/gpu_queue_checks.md`. Spread jobs over the four accounts used in v217 (computeomics, genefunc,
  plantsinglecell, YOUR_ACCOUNT).
- No LLM API calls in this plan.

### 3.3 Deepmed2 rules
Heavily loaded (load about 52 on 2026-11-14). At most 2 of our processes at a time; this plan needs 1 (the build). nice 10, tmux. Never
stop or pause another user's job.

### 3.4 Compute
Timings from v217 folds.csv (2-class tasks, falcon A30): all simple rows take about 100 to 230 s per fold; mRNA-only 2 to 5 min per task.

| Item | Per task | Tasks | Jobs | Total |
|---|---|---|---|---|
| Part 1 rows, folds 0 to 9 (n_hnsc_nsd1f, plus n_kirc_setd2 if marked) | 0.5 to 1 GPU-h | 1 to 2 | 1 | 0.5 to 2 GPU-h |
| A4 rows, folds 0 to 4, incl. two in-job builds (rows and mRNA-only) | 20 to 35 min | 117 | 21 (7 per cohort, at most 6 tasks each, null tasks in the first job) | 40 to 70 GPU-h |
| A4 calibration | | 1 | 1 CPU job | 1 to 2 CPU-h |
| Part 1 build | | 1 to 2 | Deepmed2, 1 process | about 1 h |
| Total | | | 22 GPU jobs, 1 CPU job | **about 45 to 75 GPU-h A30** |
Wall time: about 1 day after the A4 freeze if 8 to 12 jobs run at once.

### 3.5 Ledger rows (numbers continue after E26; if another project takes a number first, use the next free one and note it)
| E | What |
|---|---|
| E27 | v219 planner label-only check (labels only, no omic value read against a label; Deepmed2 tmux mosaic_v219_labels): 1 non-circular epigenetic task kept (n_hnsc_nsd1f); primary NOT TESTABLE; FREEZE_v219 hash |
| E28 | v219 build of n_* sets on Deepmed2 (counts, any build-failure drop) |
| E29 | v219 Part 1 rows on ARC falcon A30 (job id) |
| E30 | v219 Part 1 one scoring run (single-task check, descriptive) |
| E31 | v219 A4 calibration and plant_spec.json (A4 freeze hash) |
| E32 | v219 A4 rows on ARC falcon A30 (job ids), null check |
| E33 | v219 A4 one scoring run (pass bar of v217 5.5) |

### 3.6 No rescue
After C1: no change of kept list, class, map, rows, folds, device, metric, statistic, bar or minimum. No new candidate is searched for in
this round; the candidate list of 1.3 is complete for TCGA under the frozen rules. After C4: no change of plants, strengths, seeds or
pass bar. Allowed: crash fixes that change no setting, each logged with its commit.

---

## 4. What this round cannot show
- It cannot close the circularity gap for the epigenetic class with TCGA. The labels that would do it (MSI, EBV, IDH) were already used
  to build the map, and the rest are too rare or fail the class rule. An honest fix needs a new cohort with all three omics and an MSI or
  IDH label not used so far (for example CPTAC methylation cohorts) **[unverified that any such cohort has all three omics]**. That is a
  separate project, not a change to this file.
- A4 shows what each row can read when the mechanism is planted. It does not show that real epigenetic labels act this way.
- The one NSD1 task is one task. Its patients are later TCGA accruals with the same platforms.

## Appendix. Files and hashes
- `scripts/check_labels_v219.py` 6da780d4c81fd3b5f2534d66d7f03a970972a789eeefb1220eb1939593202412
- `scripts/power_v219.py` ca56be38edd738fcdf282845be9e3d3cabae016d3a132492f2fe7b89a61ea4b6
- `docs/mech_v219/label_check_v219.json` 3b565c9ef6ebf3be22088918b0a15fd53cea12dfceafa729b9d709a0bb8cee9d
- `docs/mech_v219/overlap_v219.json` 199b5239d16bddac7374d803fcac50b51a9335bbcc3477899c8cc2c45b504783
- `artifacts/bench_v219/have3_ids.csv` (Deepmed2) f92fa36c02b3ea6bfe2b86382efbfb805638d24726d83fbfe94cb92249c384b0
- `data/raw/dose_v215/biomart_grch37_genes.tsv` (Deepmed2) 4120b842d0a409348873f2e4efa4b25cd58d2ae22df119145774df08a17d9444
- `data/raw/dose_v215/cytoBand.txt.gz` (Deepmed2, read by gene_table, not used for distances) f9b82309b2bca1eb9d91a5cb2c6aa0528351158e6e20b51d82cca36d01735cba
- Citations above were checked in PubMed on 2026-11-14 (PMIDs as listed), except Letouze 2013 (from v217 9.2, not rechecked).
