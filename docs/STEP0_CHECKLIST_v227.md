# Step 0 checklist for v227 (readability frontier)

For the implementer. Plan: docs/PREREG_v227.md. Write the answers to docs/STEP0_v227.md (ledger row E87).
Step 0 reads labels, sample ids and counts only. It fits no model on a real label.
The only fits allowed are the timing probe (item 10) and the checks on planted directions (item 8).

Stop and ask the lead if any item cannot be done as written. Do not fix a rule on your own.

## Before you start

- [ ] Pull the repo on Deepmed2 and read docs/PREREG_v227.md in full. Note the commit hash in STEP0_v227.md.
- [ ] Long jobs go in named tmux sessions (for example `mosaic_v227_step0`). Do not stop or change any other project's job.
- [ ] Before any GPU job run the gpu-queue-pick check and log it in logs/gpu_queue_checks.md.

## 1. Files and hashes (plan section 4.3)

- [ ] Hash (sha256) every file of plan section 4.1 on Deepmed2 and on ARC. Write docs/v227/SHA256SUMS_v227.txt.
      Stored values must match: mRNA a00532ec..., miRNA 9708a1d6..., RPPA 06246573..., MC3 MAF cb0caa0e...
- [ ] **Thresholded copy number.** data/raw/v223/tcga/all_thresholded.by_genes_whitelisted.tsv failed its md5 check
      (gdc_md5_check.txt: got a534aa34..., the GDC says 6d983890c5693a556621142eead3d3bb) and has no .done file. Download it
      again (GDC file 7d64377f-2cea-4ee3-917f-8fcfbcd999e7), check the md5, and only then build copy-number labels.
- [ ] Copy to ARC the files it lacks: the MC3 MAF, the thresholded copy-number table and merged_sample_quality_annotations.tsv.
      Or build all labels on Deepmed2 and copy the label files. Say which.
- [ ] Hash the methylation table (14,176,577,895 bytes on both servers). It has no stored sha256.
- [ ] CPTAC: check the 10 caches in data/processed/v225 on ARC against the hashes in docs/FREEZE_v225_pilot.md section 3.
      Check docs/v225/tasklist_v225.json (sha256 4088d832...).

## 2. Patient set (plan sections 4.1 and 4.2)

- [ ] Apply the sample rule: sample type 01, one sample per patient (first vial by sorted barcode), not marked Do_not_use.
- [ ] Count patients with all four layers. The header count is 5,773, and 5,752 in 29 cancer types after the 30-patient
      rule. Report your counts per cancer type next to the plan's and explain any gap (the whitelist may remove a few).
- [ ] List the cancers with 300 or more patients (plan: breast, lower grade glioma, thyroid, prostate, bladder, uterus,
      lung adenocarcinoma). K0 needs at least 6.
- [ ] Duplicate check L1: per-gene z-scored mRNA inside each cancer type, threshold 0.98.
- [ ] Write docs/v227/patients_v227.json (ids, cancer type) and hash it.

## 3. Real labels and cells (plan section 6.1)

- [ ] Write scripts/labels_v227.py. It applies rules 1 to 5 in the list order of the plan and prints counts only.
- [ ] Mutation calls: MC3 MAF with the variant classes of v222 section 5.2. Copy number: 2 is an amplification, -2 is a deletion.
- [ ] Report per label: the positive share in the pool, the cells that pass (each class at least 20), and their counts.
- [ ] **K0.** At least 12 labels, 50 cells and 12 cancer types. If fewer than 12 labels pass, apply fallback B as written
      (share 2 to 98 percent, smallest size 500) and say so. If K0 still fires, stop and report.
- [ ] Mark the first 8 labels of the list that pass. These are the pilot labels of P1.
- [ ] Mark cells where the label gene has its own RPPA antibody (L12).
- [ ] Batch check L11: per cell, balanced accuracy of a model on tissue source site alone (5 folds, labels and ids only).
- [ ] Write docs/v227/tasklist_v227.json with one sha256 per label file.
- [ ] CPTAC: recount the pooled events and cells by the CPTAC rule of plan section 6.1 (share 10 to 90 percent, cells in at
      least 2 cohorts). Report the count. A verdict word in S13 needs 15 cells in 6 cohorts.

## 4. Folds and subsample orders (plan section 5.2)

- [ ] Build the outer folds (5 folds, seed 2026, by cancer type in the pooled arms, by label in the single-cancer arm).
- [ ] Build the nested subsample order per label and draw, stratified by cancer type and class.
- [ ] Check for every label, fold, draw and size: at least 8 patients of each class in the subsample. Report the smallest count.
- [ ] Hash all fold and order files (docs/v227/fold_hashes_v227.json).

## 5. Caches

- [ ] Build one pooled TCGA cache (mRNA, methylation, miRNA, RPPA, cancer type) on ARC. Record its size and sha256.
- [ ] Check memory: the methylation block is about 9 GB as float32. Say which node type the fits need.
- [ ] Build the pooled CPTAC cache from the v225 caches with one cohort column.

## 6. Code and unit tests (all must pass before Freeze 1)

- [ ] Start from scripts/v225_lib.py and fit_v225.py. New files end in _v227.
- [ ] Tests: test rows do not change the fit. The mRNA head of LE equals MRNA to 1e-12. A subsample lies inside its
      training fold and the sizes are nested. The cancer-type block is in every block and is not filtered out. Planting
      leaves every feature hash unchanged. z_R is uncorrelated with z_M inside each cancer. Shuffled layers keep mRNA,
      labels and cancer type in place. A zero score is set to 0.01. The INT pick and its tie rule. TOST equals the v222
      function. The chance value c(p, q) equals a simulated blind caller. The slope and its CR2 standard error on a toy table.
- [ ] Fit scripts write calls and print no metric. `score_pilot_v227.py` and `score_v227.py` are the only files that score.

## 7. Planted labels and the oracle (plan section 6.2)

- [ ] Build the layer-only matrices R (ridge on 5,000 genes, out of fold, seed 2027). Record the out-of-fold R2 per layer.
- [ ] Draw all planted labels of the table in plan section 6.2. Write hashes to docs/v227/planted_hashes_v227.json.
- [ ] Unit check: at u = 0 the layer-only direction has no weight. Positive share is 30 percent inside every cancer type.
- [ ] Oracle rows: balanced logistic regression on z_M, and on z_M and z_R, plus the cancer-type block in pooled arms.

## 8. K6, the planted part must be layer-only

- [ ] For every planted z_R: out-of-fold R2 from mRNA with XGB on the 5,000 genes (5 folds). No real label is used.
- [ ] K6 fires if the mean R2 is above 0.10 or any value is above 0.20. Stop and report. Do not change the planting rule yourself.

## 9. Power numbers ready for the pilot

- [ ] Run scripts/power_v227_plan.py and check it prints the table of plan section 7.4.
- [ ] Write the K1 power function with the real cell counts per cancer type (from item 3). Test it against the planning script.

## 10. Timing probe (the only fits of step 0)

- [ ] One fold of one planted u = 0 label in the pooled TCGA arm at each of the five sizes, all rows. CPU rows on one
      tinkercliffs node with 16 cores. XGB rows on one falcon A30 card.
- [ ] One fold at 100 and 240 patients in one single cancer, and at 100, 300 and 800 in pooled CPTAC.
- [ ] One TabPFN-Wide fit at 240 patients. Record the peak GPU memory.
- [ ] Fill the table of plan section 17 with measured seconds and redo the totals.
- [ ] **K5.** If the full study passes 460 CPU node-hours or 340 GPU-hours, apply the trim list of plan section 17 in its
      order and report. If it still passes the caps, stop.

## 11. Shuffle seeds for the pilot

- [ ] Draw and hash the layer permutations of P1 (inside cancer type, seed 2026 plus the label index).
- [ ] Draw and hash the label permutations of P3 (5 per cancer in the single-cancer arm, 3 in the pooled arm).

## 12. Literature search

- [ ] Search PubMed and the web for studies of fusion against gene expression across training sizes, and for planted or
      simulated tests of what multi-omic models can read. Add checked entries (first author, year, title, PubMed id, no
      venue) to the references of the plan in a new commit. Say plainly if a close study exists.

## 13. Write up and freeze

- [ ] docs/STEP0_v227.md: verdict on K0, K5 and K6 at the top, then one section per item above, then every deviation and
      every reading the plan did not fix. Send open readings to the lead before the freeze.
- [ ] Ledger row E87.
- [ ] Freeze 1: docs/FREEZE_v227_pilot.md and FREEZE_v227_pilot.hash, with the rules, code hashes, data hashes, task list,
      fold hashes, planted hashes and permutation hashes. Ledger row E88. No pilot statistic exists before this commit.
- [ ] Commit with no co-author line. No journal or conference name in any file, folder or message.

## Not allowed in step 0 or in the pilot

- No fused row with real layers on a real label.
- No score of any kind outside the two score scripts.
- No change of a label, cell, rule, row, seed, margin or bar after Freeze 1.
