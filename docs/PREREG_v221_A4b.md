# Pre-registration v221: A4b, a clean rerun of the A4 spike-in simulation

Status: DRAFT for lead review, written 2026-11-18 by the planner. Not frozen. Nothing was run for this file. No row was fit, no plant
was drawn, no parent set was read. Numbers marked [v219] come from the scored v219 run; numbers marked [estimate] are not measured.

Read before this file: docs/RESULT_v219.md (why A4 failed), docs/PREREG_v219.md section 2, docs/FREEZE_v219_A4.md,
scripts/spike_v219.py, tests/test_spike_v219.py, docs/PREREG_v217_mechanism_panel.md section 5 (5.5 is the bar).

---

## 0. Short answer

- **Claim under test (unchanged).** When the mechanism is known by construction, the class decides the best row: driver to ENET,
  epigenetic to L2C, expression program to MRNA (map of FREEZE_v217).
- **Why a rerun.** v219 A4 failed its bar (5 of 27 cells), but the failure came from the plant. Adding a shift moved exact zeros of the
  expression table, so "value is not zero" marked class 1 (indicator AUC 0.999 on one planted gene, at most 0.56 on unplanted genes).
  XGB read that step and won every program and epigenetic cell. A4 as frozen says nothing about the map.
- **New plant: rank-shift reassignment.** For each planted column, the values themselves never change. Only which patient holds which
  value changes: patients are re-ordered by their own normal score plus a class-1 shift, and the column's sorted values are handed back
  in that order. Zeros, the floor and ceiling of each column, and NaN cells are frozen and never move. So each column keeps the exact same
  set of values: same mean, SD, min, max, number of distinct values, decimals, zero count and NaN pattern. Within each class, patients
  keep their original order.
- **Leak gates before any row is fit (CPU, in the calibration job).** G1 zero and bound indicators; G2 single-feature shallow trees;
  G3 a small XGB and an L2 model on the planted columns only; G4 prefilter survival; G5 moments (reported). The gates must also catch
  the v219 plant (positive control) and pass on null classes (negative control). Any gate failure stops A4b before the GPU.
- **Kept from v219.** Cohorts, parent sets, classes (same seeds, so the same class-1 patients), strengths (oracle AUC 0.70 to 0.97), rows,
  folds 0 to 4, map, pass bar, reported items. Changes are listed in section 3, each with a one-line reason.
- **Compute.** Two stages: the 27 tasks at oracle AUC 0.97 first, the rest only for mechanisms that a row can read at 0.97. The 9 null
  tasks are reused from v219 (their data are bit-identical). About 6 to 8 A30 GPU-hours for stage 1 and **about 22 to 32 GPU-hours in
  total** if all three mechanisms go on (v219 used 21 jobs, about 25 to 30 GPU-hours measured from its fold times). 1 to 4 CPU-hours for
  calibration and gates.
- **Honest power note (section 7).** v219 linear rows, which cannot read the zero step, stayed near chance on program plants at oracle
  AUC 0.80 and 0.90 (macro-F1 0.48 to 0.53) and on every epigenetic plant. A clean plant may leave those two mechanisms unreadable for
  all rows. The plan therefore has a pre-registered NOT TESTABLE outcome per mechanism, decided by the best row only, never by which row
  wins.

---

## 1. Background: what went wrong in v219 and what else could go wrong

v219 added `delta x SD` (driver), `e x SD` (program) or `g` (methylation, clipped to 0 and 1) to class-1 values. Three things broke:

1. **Zero mass moved.** 10.9 percent of planted mRNA values were exact zeros in the parent. After the plant, class-1 zeros became small
   positive or negative values. A tree splits at zero and gets a near-perfect class marker. 0.9 percent of planted values went below the
   parent minimum of 0.0, which is a second marker.
2. **Bound mass moved.** The beta clip at 0 and 1 piled class-1 values at the bounds or moved them off the bounds.
3. **Variance went up** for planted columns (a shift adds between-class variance). The prefilter keeps the 20,000 most variable features
   per omic, so planting changed which features the rows saw. For methylation (395,466 probes, 20,000 kept) the low-beta promoter probes
   of the epigenetic plant are low-variance probes; most were probably dropped by the prefilter [estimate, not checked in v219]. This
   is the likely reason no linear row read the epigenetic plant even at oracle AUC 0.97 (L2C 0.51 [v219]).

Other ways a tree, or any row, could find the plant from something that is not the signal, and how A4b handles each (details in 4 and 5):

| Channel | Risk | Design answer | Check |
|---|---|---|---|
| Exact zeros, floor mass | step at zero marks class 1 | floor mass frozen, never reassigned | G1, unit test T2 |
| Bound mass (beta 0 or 1, column min or max mass) | step at the bound | ceiling and floor mass frozen; no clip needed (no value leaves the column's own set) | G1, T1, T2 |
| Values outside the parent range | new min or max marks class 1 | impossible: the set of values is unchanged | T1 |
| Column variance and moments | prefilter picks planted columns; scale cues | column mean, SD, skew, min, max unchanged | G4, G5, T1 |
| Within-class variance | a depth-2 tree can read a class with a tighter or wider spread | rank shift keeps each class's internal order; checked, not assumed | G2, G5 |
| Rounding, distinct values, decimals | new off-grid values exist only in class 1 | impossible: no new value is made | T1, T8 |
| NaN pattern | NaN moved or created in one class | NaN cells are never touched | T2 |
| Column order, names, dtype | planted columns moved or renamed | arrays changed in place; float32 kept | T3 |
| Row order, ids, folds | label order leaks | ids and row order unchanged; folds from `bench_data_v193.folds` on the new labels | T3, T11 |
| Unplanted columns | accidental writes | must be bit-identical to the parent | T3 |
| Many planted columns together | a joint artifact no single-feature check sees | G3 small XGB vs L2 and vs the oracle on the planted columns only | G3, positive control |
| Any residual artifact | rows read something the oracle cannot | post-hoc tripwire: no row may beat the oracle macro-F1 ceiling by more than 0.03 | K5 |

---

## 2. Unchanged from v219 (PREREG_v219 2.1 to 2.5 unless named in section 3)

- Cohorts and parents: HNSC `r_hnsc_cdkn2a` (506), BLCA `r_blca_ccnd1` (401), PRAD `r_prad_myc` (484); real labels thrown away.
- Classes: 2 classes, class 1 a random 25 percent; seed = 2026 + 100 x cohort index + 10 x mechanism index + replicate, as v219. The
  class-1 patients are drawn first from that seed, so they are the same patients as in v219 (pairing check T12). Planted genes will
  differ where the pools changed (section 3).
- Mechanisms and sizes: driver (1 gene plus 5 nearest neighbours at half strength, neighbours within 2 Mb), epigenetic (100 genes,
  promoter methylation up plus a weak mRNA echo down), program (200 random genes, random sign per gene), null.
- Strengths: oracle AUC targets 0.70, 0.80, 0.90, 0.97, set by bisection on the synthetic data only, tolerance 0.005. Oracle scores as
  v219: driver = the planted gene's value; epigenetic = mean promoter beta of the planted genes; program = signed mean z of the 200
  genes; echo = minus the mean mRNA z of the 100 genes, with target 0.5 + 0.25 x (target - 0.5).
- Pairing across strengths: classes and genes depend on (cohort, mechanism, replicate) only.
- Grid: 3 cohorts x 3 mechanisms x 4 strengths x 3 replicates = 108 planted tasks, plus 9 null tasks.
- Rows: LE, ENET, XGB, MRNA, L2C plus the reported rows, same code (`run_simple_baselines_v193.py --device cuda --max-folds 5`, then
  `pilot_harness_v204.py --method mrna_only_lr --folds 5`). Device cuda on falcon A30, as v214, v217 and v219.
- Folds 0 to 4 from `bench_data_v193.folds` on the synthetic labels.
- Gene positions: frozen `gene_table()` on `biomart_grch37_genes.tsv` (sha256 4120b842...d9444); promoter probes from the `promoter`
  flag of `cpg_gene_map.tsv.gz` (sha256 ba5359f0...fea), joined by HGNC symbol (FREEZE_v219_A4 clarifications 1 and 2).
- In-job planting from the parent and a plant file, with the y-hash and oracle guards of v219.
- **Pass bar (PREREG_v217 5.5, unchanged):** a cell is cohort x mechanism x strength; cell score per row = mean macro-F1 over its 3
  replicates; a map win = the mapped row is best of the five rows or within 0.005 of best; **pass = at least 22 of the 27 cells with
  oracle AUC 0.80 or more, and at least 6 of 9 such cells for each mechanism.**
- Reported items (unchanged): class-shuffle test on the 108 tasks (100,000 shuffles, seed 2026); map wins at 0.70; which row wins each
  cell; best multi-omic row over MRNA by mechanism (as a ratio).
- Null check (unchanged): each row's mean macro-F1 over the 9 null tasks at most 0.55, no null task with a row above 0.60.

---

## 3. Changes from v219, each with its reason

| # | Change | Reason (one line) |
|---|---|---|
| 1 | Plant by rank-shift reassignment (section 4), not by adding to values | Adding to values moved zeros and bounds; reassignment cannot create a new value |
| 2 | Floor mass and ceiling mass are frozen (never planted) | Moving them is exactly the v219 leak |
| 3 | Strength parameters delta, g, e, m are in normal-score units, not raw SD or beta units | Follows from change 1; the oracle AUC targets are what stay fixed |
| 4 | No beta clip | Not needed: no value leaves the column's own set |
| 5 | Every planted column must be in the parent's top 20,000 by variance for its omic (all patients, same median fill as `prefilter`) | With variance now unchanged by the plant, a column outside that list is dropped by every row and tests the prefilter, not the rows |
| 6 | Epigenetic: plant only the promoter probes that pass change 5; a gene needs at least 3 such probes; the oracle uses only those probes | In v219 most planted probes were likely invisible to all rows; the oracle should measure what a row can see |
| 7 | Driver gene pool adds: floor-mass share at most 0.02 | With frozen floor mass f, the highest reachable single-gene AUC is about 1 - f + f^2/2, so 0.97 needs f near 0.03 or less |
| 8 | Program and echo genes: floor-mass share at most 0.50 | A gene that is mostly frozen zeros carries almost no signal and only dilutes the program |
| 9 | Set names `sb_<cohort>_<mech>_<auc3>_<rep>` and loader branch `sb_` | `s_*` result folders from v219 exist with COMPLETE markers and would be skipped or mixed |
| 10 | Leak gates G1 to G5 with positive and negative controls, in the calibration job, before the freeze | The v219 plan had no guard against plant artifacts |
| 11 | Null tasks reused from v219 (no rerun), after a bit-identity check of the built arrays and fold files | A null task has no plant, so its data are the same; saves 9 tasks |
| 12 | Two-stage run: stage 1 = the 27 tasks at oracle AUC 0.97; stage 2 = the 81 others, only for readable mechanisms (section 6) | Saves GPU when a mechanism cannot be read at all |
| 13 | Readability rule and per-mechanism NOT TESTABLE outcome (section 8) | A cell where every row is at chance cannot show which row wins |
| 14 | Oracle macro-F1 ceiling stored per task, and a tripwire (K5) | Catches any artifact the gates missed, as XGB 0.98 at oracle AUC 0.70 would have been caught |

No other change. If the lead rejects change 5 or 6, the epigenetic plant is expected to stay unreadable (section 7).

---

## 4. The plant (rank-shift reassignment)

For one planted column x (one mRNA gene or one methylation probe), class-1 row set C1, shift s (normal-score units), sign k (+1 or -1):

1. **Frozen cells.** NaN cells. Floor mass: cells equal to the column minimum, if that value occurs in 2 or more patients (this covers the
   exact zeros of the expression table). Ceiling mass: cells equal to the column maximum, if it occurs in 2 or more patients. For
   methylation, cells exactly 0.0 or 1.0 are also frozen. All other cells form the movable set A.
2. **Normal scores.** Within A, rank the values (ties broken by patient index, so the result is fixed), u = (rank - 0.5) / |A|,
   z = Phi^-1(u).
3. **Shift.** t = z + s x k for patients in C1, t = z for the others.
4. **Reassign.** Sort the values of x on A. Order the patients of A by t (ties by z, then by patient index). Give the smallest value to
   the first patient in that order, and so on.

Properties (each is a unit test): the multiset of values in the column is unchanged (bit-identical sorted float32 array); frozen cells
are unchanged; within each class the order of patients is unchanged; s = 0 returns the parent exactly; the oracle AUC is nondecreasing in
s, so bisection works; there is no random step, so a rebuild from the plant file is exact.

Per mechanism:
- **Driver.** Gene with shift delta (k = +1), its 5 neighbours with shift 0.5 x delta. Oracle = the gene's value.
- **Program.** 200 genes, each with shift e and its own random sign. Oracle = signed mean z (z from the parent mean and SD, which the
  plant does not change).
- **Epigenetic.** Every visible promoter probe (change 6) of the 100 genes with shift g, k = +1. mRNA echo: the 100 genes with shift m,
  k = -1, m set by bisection on the echo oracle as v219. Oracle = mean over genes of the mean visible promoter beta.
- **Null.** No plant.

Known cost of this design (stated as a limit): a planted gene loses a little of its correlation with unplanted genes inside class 1,
because class-1 patients jump up as a block. This is a real property of a class-wide change, not a step, and a linear row reads it as
easily as a tree. Moments reported in G5 show its size.

---

## 5. Leak gates (run before any row is fit)

All gates run in the CPU calibration job, after the plants are drawn and calibrated, on the planted data in memory. They use the
synthetic class and folds 0 to 4. They fit no row of the panel. **A gate result can only stop A4b. It cannot change a strength, pool,
seed, row or bar.** Output: `artifacts/spike_v221/gates_v221.json`, copied to `docs/mech_v221/`.

For an indicator or score, "folded AUC" = max(AUC, 1 - AUC) against the synthetic class.

**G1. Zero and bound indicators (per planted feature, per task).**
- Indicators: is-zero (x == 0), at-floor (x == column min), at-ceiling (x == column max); for methylation also x == 0.0 and x == 1.0.
- Reference R: the maximum folded AUC of the same indicator over 200 random unplanted features of the same omic (fixed seed, same task
  classes, only features where the indicator is not constant).
- Pass for a feature: folded AUC at most R + 0.02. Because a task can plant up to about 1,100 probes, a few features can pass R by
  chance with no leak at all. A feature that fails R + 0.02 still passes if its folded AUC equals the same feature's value in the
  unplanted parent with the same classes (within 0.002): that shows the chance link was there before the plant.
- Under the design every indicator is identical to the parent, so G1 must pass for every feature of every task.

**G2. Single-feature shallow trees (per planted feature, per task).**
- Fit a depth-1 and a depth-2 decision tree (sklearn, `min_samples_leaf` 5, class weight balanced) on one planted feature, out of fold
  over folds 0 to 4; out-of-fold AUC.
- Pass: the tree AUC is at most the task's oracle AUC + 0.03 (the rule asked for), **and** at most the feature's own folded rank AUC + 0.03.
  The second part is the sharp one: the v219 zero step gave a tree far more than the gene's own rank AUC.

**G3. Joint probe on the planted columns only (per task).**
- Two probe models, out of fold over folds 0 to 4, on the planted columns of the task only (mRNA and methylation as planted, no
  prefilter): a small XGB on CPU (depth 2, 200 trees, learning rate 0.1, seed 2026) and an L2 logistic model (C = 1, standardized).
- Pass: XGB probe AUC at most oracle AUC + 0.03, **and** XGB probe AUC at most L2 probe AUC + 0.05. Under a clean shift a tree has no
  reason to beat a linear model on the planted columns by much.

**G4. Prefilter survival (per task, per fold).**
- Run `bench_data_v193.prefilter` on the training part of each fold for the planted data and for the parent. Count planted features kept.
- Pass: the counts differ by at most max(2, 2 percent of planted features) in every fold. Reported: the kept share of planted features
  per mechanism (expected above 0.9 after change 5 [estimate]).

**G5. Moments (reported, not a gate).** Per planted feature: log ratio of class-1 SD to class-0 SD, class skew difference; the same
over 200 unplanted features. Reported as the share of planted features outside the unplanted 1st to 99th percentile range. A
within-class spread a tree could read is caught by G2.

**Controls (both required, else stop).**
- Positive control: run G1, G2 and G3 on the v219 additive plant (frozen plant_spec_v219.json, rebuilt with `spike_v219.apply`) for the
  9 program groups and 9 epigenetic groups at oracle AUC 0.70 and 0.97. G1 or G3 must fail on at least 15 of these 36 tasks, and must
  fail on `s_hnsc_program_070_0` (the case found in RESULT_v219 section 3). If the gates cannot see the known leak, they are too weak.
- Negative control: run G1 to G3 on the 9 null tasks, with 200 random genes treated as "planted" and the oracle taken as 0.5. All must pass.

---

## 6. Run plan

### 6.1 Steps and commit points

| Step | What | Where | Compute | Commit |
|---|---|---|---|---|
| 0 | Lead review of this file; decide the open item in 6.3 | | | C0 "v221 A4b prereg" |
| 1 | Write `scripts/spike_v221.py`, the `sb_` loader branch, `scripts/score_spike_v221.py`, `scripts/arc_spike_v221.slurm`, `tests/test_spike_v221.py` (section 9); all unit tests pass locally on fake data | local | minutes | C1 "v221 code" with hashes in `docs/FREEZE_v221.md` |
| 2 | Calibration job: draw, calibrate, gates, controls, null bit-identity check, write `plant_spec.json` and `gates_v221.json` | one CPU job (ARC tinkercliffs normal_q or Deepmed2, whichever is free; at most 1 process on Deepmed2, nice 10, tmux) | 1 to 4 CPU-h | none |
| 3 | If every gate and control passes: write `docs/FREEZE_v221_A4.md` with the plant_spec and gates sha256 | | | **C2 "v221 A4b freeze", before any row is fit** |
| 4 | gpu-queue-pick, then submit stage 1 (27 tasks at 0.97, 5 jobs) in one ssh call | ARC falcon A30 | 6 to 8 GPU-h | none |
| 5 | Readability check on stage 1 only (`score_spike_v221.py --readability`): prints, per mechanism, readable yes or no. It does not print row names or which row wins | | minutes | C3 (readability json) |
| 6 | Submit stage 2 (the 0.70, 0.80, 0.90 tasks of readable mechanisms, up to 81 tasks, up to 14 jobs) in one ssh call | ARC falcon A30 | up to 16 to 24 GPU-h | none |
| 7 | Copy results back in one tar stream; null check (reused v219 nulls); tripwire K5; one scoring run (`--score`); write `docs/RESULT_v221_A4b.md` | | minutes | C4 |

Runner guards as v219: `sb_*` names refused unless `docs/FREEZE_v221_A4.md` exists and the plant_spec hash matches; `--score` refused
unless the null check passes and the readability json is committed. No score file of an `sb_*` task is read before step 5, and in step
5 only the best-row value per cell is read by the script.

### 6.2 ARC and server rules (as v219 3.2 and 3.3)

At most one ssh call per action; a status check every 30 to 60 minutes as a single call; wait 15 minutes if a login is refused. Do not
log in to ARC while another agent holds the shared key. 16 cores, 64 GB, `--requeue`, 5 hour limit, at most 6 tasks per job, spread over
the four accounts of v217. Run gpu-queue-pick before each GPU submission; keep A30 even if another GPU is faster (device must match
v214 to v219); log the check in `logs/gpu_queue_checks.md`. Never stop or pause another user's job. No LLM API calls.

### 6.3 Open item for the lead (decide before C0)

The power note (section 7) says program and epigenetic plants may be unreadable at oracle AUC 0.80 to 0.90 by any clean row, because
200 genes (program) and about 100 genes (epigenetic) share a signal that is weak per gene. Default (this file): keep the v217 sizes, so
the result stays comparable, and accept a possible NOT TESTABLE for those mechanisms. Alternative (not in this plan): smaller plants
(for example 50 program genes, 25 epigenetic genes) so each gene carries more signal. That would be a change to v217 5.2 and would need
its own reason in section 3.

### 6.4 Ledger rows (next free E numbers after the v220 rows; note any number taken by another project)

| E | What |
|---|---|
| E_a | v221 A4b calibration, gates and controls (job id, gates_v221.json hash, pass or stop) |
| E_b | v221 A4b freeze (FREEZE_v221_A4 hash) |
| E_c | v221 stage 1 rows (job ids), readability result |
| E_d | v221 stage 2 rows (job ids) |
| E_e | v221 one scoring run (null check, tripwire, bar, outcome) |

---

## 7. Power note

**Is the bar reachable when the map is right?** From the v219 driver cells (no plant artifact for linear rows), the SD of a
paired difference between two rows, per replicate, is about 0.021 (ENET vs MRNA) to 0.036 (ENET vs L2C); for a cell mean over 3
replicates, about 0.012 to 0.021 [v219]. Take 0.012 against the closest rival, and the 0.005 tie margin:

| True lead of the map row over the closest rival (macro-F1) | P(win one cell) | P(at least 6 of 9) | P(at least 22 of 27) |
|---|---|---|---|
| 0.00 (tie) | 0.66 | 0.64 | 0.07 |
| 0.01 | 0.89 | 0.99 | 0.94 |
| 0.02 | 0.98 | 1.00 | 1.00 |

So the bar has good power when the map row leads by about 0.01 or more in most cells, and fails when rows are tied. A wider rival SD
(0.021) lowers the 0.01 row to about 0.72 per cell and 0.75 for 6 of 9 [estimate]. The bar cannot pass by luck when rows tie.

**Can any row read the signal at all?** A clean plant removes the tree-only step, so the linear rows of v219 are a fair preview,
because they could not read the step [v219]:
- Driver: ENET 0.70 to 0.96 across strengths; readable at 0.80 and above. Expected to be informative.
- Program: MRNA 0.48 to 0.53 at oracle AUC 0.80 and 0.90, and 0.56 to 0.64 at 0.97. The per-gene shift was 0.05 to 0.23 SD, which gives
  a per-gene t of about 1.5 at 0.97 with 25 percent class 1 and about 450 patients; ANOVA top-k then picks mostly noise genes.
  Likely readable only at 0.97, and only just.
- Epigenetic: L2C about 0.51 at every strength. Changes 5 and 6 should make the planted probes visible, which may change this, but the
  per-probe signal stays weak (about 100 genes share it) [estimate]. Possibly unreadable.
- Consequence: the likely outcomes are "driver tested, program and epigenetic NOT TESTABLE" or "driver and program at 0.97 only". The
  plan says so now, so that a NOT TESTABLE result is not read later as a failure of the rows or of the map.

---

## 8. Kill rules, outcomes and the paper sentence for each

Readability (fixed now): a cell is **readable** if its best row (max of the five rows, cell mean) has macro-F1 at least 0.60 (above the
null maximum of 0.536 [v219] and the null bar of 0.55). A mechanism goes to stage 2 if at least 2 of its 3 cells at 0.97 are readable.
A mechanism is **testable** if at least 6 of its 9 cells at oracle AUC 0.80 or more are readable.

| Rule | Trigger | Action |
|---|---|---|
| K1 Calibration | any oracle target not reached within 0.005, or a pool too small (fewer than 300 epigenetic genes with 3 visible probes, fewer than 50 driver genes) | stop before the freeze; no GPU; any fix is a new draft (v222) |
| K2 Leak gates | any task fails G1, G2, G3 or G4, or a control fails | stop before the freeze; no GPU; gate log goes in the ledger; a fix is a new draft |
| K3 Null | null bit-identity check fails, or the null check of section 2 fails | stop before stage 1 scoring; debug |
| K4 Readability | a mechanism has fewer than 2 of 3 readable cells at 0.97 | its stage 2 tasks are not run; it is NOT TESTABLE |
| K5 Tripwire | in any cell, a row's cell mean beats the mean oracle macro-F1 ceiling of the cell's 3 tasks (best-threshold macro-F1 of the oracle score, in sample) by more than 0.03 (cell means, so one noisy task cannot trip it) | the whole result is flagged as artifact and not used for the claim; reported as such |
| No rescue | after C2 | no change of plant, pools, strengths, seeds, rows, folds, device, bar or readability rule; crash fixes that change no setting are allowed and logged |

Outcomes (scored once at step 7; per-mechanism counts are always reported):

| Outcome | Condition | Paper sentence |
|---|---|---|
| A. PASS | all three mechanisms testable, bar met | "In a spike-in simulation with a plant that keeps every column's values, the row the class map names was best or within 0.005 of best in X of 27 cells (driver a, epigenetic b, program c of 9)." |
| B. FAIL | all three testable, bar not met | "When the mechanism is known by construction, the mapped row did not win as the class map predicts (X of 27 cells; driver a, epigenetic b, program c of 9). The class-to-row link we see on real tasks is not reproduced in simulation." |
| C. PARTIAL | one or two mechanisms NOT TESTABLE | "At the planted strengths no row read the [program / epigenetic] signal (best macro-F1 below 0.60 in most cells), so the simulation cannot test that part of the map. For [driver] plants the mapped row won a of 9 cells (bar 6)." The pooled 22 of 27 is reported but not judged. |
| D. NOT TESTABLE | no mechanism testable | "No row read any clean planted signal at these strengths, so the simulation cannot test the map." |
| E. STOPPED | K1 or K2 | "We could not build a plant that passed the leak checks, so the spike-in check is reported only as the v219 limit." |
| F. ARTIFACT | K5 | "A row beat what the planted signal allows, so the simulation result is not used." |

In every case the paper keeps the v219 limit sentence: the frozen v219 simulation failed its bar because of a planting fault.

---

## 9. Code changes and unit tests (to write, not written)

### 9.1 `scripts/spike_v221.py` (copy of spike_v219.py, then)
1. Constants: VERSION v221, `SPEC_PATH = artifacts/spike_v221/plant_spec.json`, `GATES_PATH`, `FREEZE_A4 = docs/FREEZE_v221_A4.md`,
   prefix `sb_`; `task_list(stage=None)` returns the 108 planted tasks, stage 1 = auc 0.97, stage 2 = the rest; null names map to the
   v219 `s_*_null_*` tasks.
2. New `frozen_mask(x, omic)` and `rank_shift(x, rows1, s, sign)` (section 4); deterministic tie rules; float32 in, float32 out.
3. `plant_driver`, `plant_program`, `plant_epi` call `rank_shift`; remove the additive code and the beta clip.
4. New `visible(P, omic)`: parent top 20,000 by variance with the `prefilter` median fill, all patients. Pools: driver adds floor
   share at most 0.02 and visible; program and echo genes floor share at most 0.50 and visible; epigenetic genes need 3 or more visible
   promoter probes; `epi_groups` uses visible probes only.
5. `draw()`: same seed and same first draw (class-1 ids) as v219, then the new pools.
6. `calibrate_group()`: bisect s in normal-score units (start bracket 0 to 1, expand); raise on unreachable targets (K1); store the
   oracle macro-F1 ceiling per task.
7. New `gates.py` part (inside spike_v221 or `scripts/gates_v221.py`): `g1_indicators`, `g2_shallow_tree`, `g3_probe`,
   `g4_prefilter`, `g5_moments`, `positive_control_v219`, `negative_control_null`; write `gates_v221.json`; calibration returns failure
   if any gate or control fails.
8. `null_identity_check()`: the v219 null build and the v221 null build give bit-identical arrays, y hash and fold file hash.
9. `build(name)`: as v219 with the new guard and spec; the y-hash and oracle guards kept.
10. `bench_data_v193.load`: one new branch `if name.startswith('sb_')`, before the `s_` branch; nothing else changes.
11. `score_spike_v221.py`: `--readability` (stage 1, prints readable yes or no per mechanism only), `--score` (null check on the reused
    v219 nulls, tripwire K5, bar, readability, outcome A to F, reported items, and a paired table of XGB in v219 over XGB in v221 per
    cell, as a ratio).
12. `arc_spike_v221.slurm`: as v219 with `sb_` names and `logs/v221_*` logs.

### 9.2 `tests/test_spike_v221.py` (fake parent as in test_spike_v219.py, plus columns with 20 percent exact zeros, a 2-decimal grid
column, beta columns with exact 0 and 1 cells, and NaN cells)
- T1 Multiset: every planted column's sorted values are bit-identical to the parent; dtype float32; min, max, mean, SD unchanged.
- T2 Frozen cells: zero, floor, ceiling, beta 0 and 1, and NaN masks are bit-identical to the parent.
- T3 Untouched: unplanted columns, column names and order, ids and row order, miRNA block are bit-identical.
- T4 Order: within each class, the order of patients on movable cells is unchanged (Spearman 1 on untied values).
- T5 Monotone: oracle AUC is nondecreasing over a grid of s; s = 0 returns the parent exactly.
- T6 Calibration: all targets within 0.005; a rebuild gives the same y hash and the same oracle AUC within 1e-9.
- T7 Gates catch leaks: G1 fails on a v219-style additive plant of a column with 20 percent zeros; G2 fails on a planted step feature;
  G3 fails on a task where class-1 zeros are replaced by a small constant; all gates pass on the clean plant and on null classes.
- T8 Grid: a 2-decimal column stays on its grid; the count of distinct values is unchanged.
- T9 Reach: the driver pool excludes genes with floor share above 0.02; `solve` raises when a target cannot be reached.
- T10 Epigenetic pool and oracle use only visible probes with at least 3 per gene; G4 counts match between planted and parent.
- T11 Null identity: the v221 null build equals the v219 null build (arrays, y hash, fold file hash).
- T12 Pairing: class-1 ids of each v221 group equal the v219 group with the same seed.
- T13 Routing and guards: `sb_` routes to spike_v221 and `s_` still to spike_v219; output folders differ; `build` refuses without the
  FREEZE_v221_A4 hash or with a changed plant_spec; `--score` refuses without the readability json.
- T14 Stages: stage 1 has 27 tasks (all at 0.97), stage 2 has 81, together the 108 planted tasks.

---

## 10. Compute estimate

Measured from the v219 A4 fold files (117 tasks, falcon A30): the sum of method times per fold has median 104 s and 90th percentile
128 s (late fusion is counted twice in that sum, so about 93 s of real time). Per task: 5 folds about 8 minutes, plus two in-job builds
and the mRNA-only row about 4 to 7 minutes, so **about 0.2 to 0.27 GPU-h per task** (only XGB uses the GPU; the rest is CPU work on the
same node).

| Item | Tasks | Jobs | GPU-h (A30) |
|---|---|---|---|
| Calibration, gates, controls | | 1 CPU job | 0 (1 to 4 CPU-h) |
| Stage 1 (0.97, all mechanisms) | 27 | 5 | 6 to 8 |
| Stage 2, all three mechanisms readable | 81 | 14 | 16 to 22 |
| Stage 2, driver only | 27 | 5 | 6 to 8 |
| Null tasks | 0 (reused from v219) | 0 | 0 |
| **Total** | 54 to 108 | 10 to 19 | **about 12 to 16 (driver only) up to 22 to 30 (all), plus up to 2 for requeues** |

The v219 plan budgeted 45 to 75 GPU-h for 117 tasks in 21 jobs; its fold times suggest about 25 to 30 were used. A4b costs at most about
the same as v219 used, and about half if only the driver plant is readable. Wall time: about 3 to 4 hours for stage 1 if the 5 jobs run
together, then about one more day of queue and run time for stage 2.

---

## 11. What A4b cannot show (limits, unchanged in spirit from v217 5.6)

Random classes on real omics keep real noise and correlation but not real class structure. A one-gene, a 100-gene and a 200-gene plant
are simple models of real mechanisms. A row may win in simulation for reasons other than biology (ENET reads one-gene signals well by
design). The rank-shift plant moves class-1 patients as a block inside each column, which keeps values but slightly weakens their
correlation with unplanted genes inside class 1. A PASS supports the map only for signals of these shapes; a FAIL or NOT TESTABLE does not
undo the real-task panel result, and never changes it.

---

## Amendment A1 (lead decision, 2026-11-18, before any row was fit and before any freeze)

A1 replaces the parts of sections 4 and 5 named below. Everything else is unchanged. It was decided after the unit tests on fake data
and one label-free check on real data. No gate had been run on real data, and no row had been fit.

**A1.1 G2 becomes a matched-null rule (replaces the G2 pass rule in section 5).**
- For each planted task, the depth-1 and depth-2 trees are fit on each planted feature and on the same column of the unplanted parent,
  with the same classes and folds 0 to 4.
- A feature fails only if a tree AUC beats the parent's tree AUC of the same depth by more than 0.03, or beats the oracle AUC + 0.03.
- The 9 null tasks must pass the new G2. On a null task there is no plant and no oracle, so only the parent part applies.
- Reason: the old absolute rule failed on null classes by chance (3 of 3 fake null tasks), so it measured chance, not leakage.

**A1.2 Frozen cells (replaces step 1 of section 4).** NaN cells, every exact zero in every column (whatever the column minimum is), and
every cell equal to the column minimum or maximum (even if it occurs once) are frozen. For methylation, cells exactly 1.0 are also frozen.
- Reason: in PRAD (r_prad_myc) 2,912 mRNA columns hold exact zeros but have a negative minimum, so the first rule left those zeros movable.
- The floor share used by changes 7 and 8 is the share of cells equal to the column minimum or exactly 0.

**A1.3 G1 is unchanged.** It must still flag the v219 plant (positive control as in section 5).

**A1.4 Found while implementing A1 (for the lead, filled in from the fake-data run):**
- The A1.1 rule as written flags real signal, not only leaks. A planted feature that carries the plant gives a much higher tree AUC
  than the same column in the parent, where the classes are random. On the fake parent (n 200, clean rank-shift plant, no leak by
  construction), it failed 3 to 6 of the 6 driver features in every driver task (6 of 6 at oracle AUC 0.90 and 0.97; median tree gain over
  the parent 0.04 at 0.70 up to 0.42 at 0.97). It failed 64 to 199 of 600 features in the epigenetic tasks, more as the plant gets
  stronger. Every clean task fails, so A1.1 cannot pass on any real task either.
- A second reading was also measured (reported only): the excess of tree AUC over the feature's own rank AUC, planted vs parent. It
  fails 1 to 2 of 6 driver features and 64 to 134 of 600 epigenetic features. That is more than the old absolute rule (0 to 1 and 23 to
  43), because the difference of two noisy numbers is noisier.
- On null tasks, planted equals parent, so the parent part passes by construction and the oracle part is off. So A1.1 passes the null
  tasks, but only trivially.
- So no per-feature G2 rule tried so far separates chance from leakage. A rule with a chance allowance is needed (for example a
  per-task count of failing features compared with the parent twin's count, or a cap set from the null tasks). That is a lead decision.
  It is not made here. A1.2 (frozen zeros, min and max) is in the code. G1 and the positive control are unchanged.
- Fake-data gate file: Deepmed2 logs/v221_fake_gates_A1.json (hnsc driver and epigenetic tasks only; run stopped after these).

**A1.5 Task-level gating (lead decision, 2026-11-18, replaces A1.1 and the G3 pass rule of section 5; before any calibration on real data).**
1. G2 is no longer a gate. It is still computed (A1.1 matched-null form) and reported as descriptive only.
   Reason: a feature that carries a real rank signal always beats its random-class parent, so no per-feature tree rule can tell signal from leak (A1.4).
2. G3 is the task-level gate, with limits from null data.
   - Statistic: out-of-fold AUC (folds 0 to 4 of the task) of the small XGB on the planted columns, minus the oracle AUC.
   - Null limit: each cohort has 20 random-class twins (same class sizes, seeds 2026 + 5000 + 100 x cohort index + i). Each twin is fit on
     the same columns of the unplanted parent. Limit = max(0.03, 99th percentile over the twins of XGB AUC minus 0.5).
   - A planted task fails G3 if XGB minus oracle is above that limit.
   - L2 side, same rule: the task fails if XGB minus L2 is above max(0.03, 99th percentile over the twins of XGB minus L2). This replaces
     the fixed + 0.05. (Implementation reading of "the L2 side uses the same rule".)
   - The limits are computed per task group (cohort x mechanism x replicate), because the group fixes the columns. The 9 null tasks use
     their 200 random columns and must pass.
3. G1 and G4 are unchanged.
4. Positive control, required before the freeze: G1 or G3 must flag every v219 program and epigenetic task (all 36 on real data, during
   calibration; all 12 hnsc tasks on fake data in the unit tests). Any miss is a K2 stop.
5. If the new G3 fails clean fake tasks at oracle AUC 0.97, the implementer reports to the lead before going on and does not change G3.

**A1.6 G3 limits and null rule (lead decision, 2026-11-18, replaces the limit and null parts of A1.5; before any calibration on real data).**
1. 50 random-class twins per cohort, not 20 (same seeds rule: 2026 + 5000 + 100 x cohort index + i, i = 0 to 49).
2. Limit = the twin maximum of the statistic + 0.02, on both the oracle side (XGB AUC - 0.5) and the L2 side (XGB AUC - L2 AUC); never below 0.03.
   Reason: the 99th percentile of 20 twins is about the twin maximum, so about 1 null task in 10 would fail by chance (fake run: 1 of 3).
3. Null rule: at most 1 of the 9 real null tasks may fail G3; a second null failure is a K2 stop. G1 must pass on every null task.
   Reason: a gate with about a 3 to 5 percent false-alarm rate per task should give zero or one hit over 9 tasks.
4. The positive control must still flag every v219 program and epigenetic task under the new limit (12 of 12 on fake data, 36 of 36 on real data).
5. One fake rerun confirms the null tasks; after that no more tuning. If the real gates fail beyond these rules: K2 stop, RESULT written as STOPPED.
