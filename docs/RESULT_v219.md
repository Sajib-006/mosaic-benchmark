# v219 result: non-circular epigenetic check (Part 1) and A4 spike-in (Part 2)

## Verdict

- **Part 1 (non-circular epigenetic labels): NOT TESTABLE.** Only one task passed the frozen rules (HNSC NSD1, 228 new patients). The minimum is 4. The lead accepted this before the freeze. The paper uses the fallback wording of PREREG_v219 1.8.
- **Part 1 single-task check (descriptive, no p value): MISS.** On NSD1 the epigenetic row (L2C) was not the best of the three mapped rows. ENET was best (macro-F1 0.858), then L2C (0.854), then MRNA (0.845). The three rows are within one standard error of each other. This is not evidence against the class claim, and a hit would not have been evidence for it.
- **Part 2 (A4 spike-in), scored once against the frozen bar: FAIL.** The mapped row won in 5 of the 27 cells with oracle AUC at least 0.80 (bar: 22). By mechanism: driver 5 of 9, epigenetic 0 of 9, program 0 of 9 (bar: 6 of 9 each).
- **The A4 failure is mostly a planting fault, not a finding about the rows.** XGB is best in every epigenetic and program cell and reaches macro-F1 0.98 on program plants whose oracle AUC is only 0.70. A signal of that size cannot give 0.98. A label-free check (section 3) shows the cause: the plant moves exact zeros, and a tree reads "this value is not zero" as a near-perfect class marker (AUC 0.999 for one planted gene, against 0.56 at most for unplanted genes). The frozen plan did not guard against this. By the freeze, no plant was changed and nothing was refitted. A4 as frozen says nothing about whether the map rows win on a clean plant.

## 1. Part 1: NSD1 (n_hnsc_nsd1f, folds 0 to 9)

Task: HNSC, NSD1 non-silent mutation (32) vs wild type (196), patients outside the 2015 cohort. Device cuda on falcon A30 (job 863624), as v217.

| Row | Macro-F1 (mean) | SE | Regret |
|---|---|---|---|
| ENET | 0.858 | 0.030 | 0.000 |
| L2C | 0.854 | 0.029 | 0.004 |
| MRNA | 0.845 | 0.025 | 0.012 |
| LE | 0.828 | 0.028 | 0.030 |
| XGB | 0.818 | 0.024 | 0.039 |

Pre-registered prediction (L2C lowest regret of ENET, MRNA, L2C): miss. Secondary, Nadeau and Bengio corrected paired t over 10 folds: L2C vs ENET t -0.22 (p 0.83); L2C vs MRNA t 0.52 (p 0.62). Both are far from any threshold. Files: docs/mech_v219/nsd1_check_v219.json and .csv, figures/v219 panel e.

Paper sentence (fallback of PREREG_v219 1.8): "On the one such new task, it did not." Nothing is pooled into the v217 test.

## 2. Part 2: A4 spike-in (117 tasks, folds 0 to 4, scored once)

Null check passed before any planted task was scored: row means over the 9 null tasks 0.47 to 0.51 (bar 0.55), highest single value 0.536 (bar 0.60).

Map win = mapped row best or within 0.005 of best. A cell is cohort x mechanism x strength, mean over 3 replicates.

| Mechanism (map row) | Wins, AUC 0.80 or more | Bar | Wins, AUC 0.70 | Mean F1 of the map row (AUC 0.80+) | Mean F1 of the best row |
|---|---|---|---|---|---|
| Driver (ENET) | 5 of 9 | 6 | 2 of 3 | 0.835 | 0.879 |
| Epigenetic (L2C) | 0 of 9 | 6 | 0 of 3 | 0.511 | 0.667 |
| Program (MRNA) | 0 of 9 | 6 | 0 of 3 | 0.534 | 0.981 |
| All | 5 of 27 | 22 | 2 of 9 | | |

Reported items of PREREG_v217 5.5:
- Class-shuffle test on the 108 tasks: mean regret of the map rows 0.220, mean over 100,000 shuffles 0.245, one-sided p 0.00001. The map rows beat shuffled assignments, but only because ENET is the right row for driver plants (where it is close to the best) and L2C and MRNA are about equally poor everywhere. It does not rescue the bar.
- Best multi-omic row over MRNA (ratio of cell scores, mean over cells): driver 1.17, epigenetic 1.26, program 1.87. The program ratio is the artifact (section 3).
- Which row wins: driver cells at AUC 0.80 or more: ENET 5, XGB 4. Epigenetic: XGB 9. Program: XGB 9.
- Driver plants behave as expected where there is no artifact effect: ENET, XGB and MRNA rise with strength, LE and L2C lag (figure panel a). HNSC and PRAD driver cells at 0.90 and 0.97 are won by ENET. BLCA driver cells are won by XGB at every strength.
- Epigenetic plants (methylation signal plus a weak mRNA echo): ENET, L2C, LE and MRNA stay near 0.5 at all strengths, even at oracle AUC 0.97. Only XGB rises (0.56 to 0.73). L2C did not read a 100-gene promoter methylation signal. This may also be real (a mean of about 1,100 probes spread over 100 genes is hard for a penalised linear model after the 20,000-feature prefilter) but it cannot be separated from the artifact on this run.

Files: docs/mech_v219/a4_cells_v219.csv, a4_tasks_v219.csv, a4_score_v219.json; figures/v219 panels a to d.

## 3. Why XGB wins program and epigenetic cells: zeros are moved

Label-free check after scoring (one task, s_hnsc_program_070_0, nothing refitted, scripts/diag_tmp3.py, log logs/v219_diag3.log):
- 10.9 percent of the values of the 200 planted genes are exact zeros in the parent set (floor of the expression table); 32.5 percent of planted genes have at least one zero.
- After planting, class 1 patients get a shift of e x SD with a random sign. Zeros move to a small positive or negative value. For one planted gene the indicator "value equals 0" separates the classes with AUC 0.9987 (63 planted genes have a usable indicator). For 200 unplanted control genes the best such indicator has AUC 0.558.
- 0.9 percent of planted values became negative, below the parent minimum of 0.0.
- A tree model can read this directly. A linear model cannot, because the signal sits in a step at zero. This explains XGB at 0.94 to 0.99 for program plants with oracle AUC 0.70 to 0.97, and the weaker rise of XGB for epigenetic plants (the mRNA echo moves zeros too; the beta clip at 0 and 1 does the same for methylation values at the floor or ceiling).
- Driver plants shift one gene and its 5 neighbours the same way, so XGB also gains a little there (it beats ENET in 4 of the 9 big driver cells).

The A4 pass bar was written for rows that read the planted signal. Here the best row reads a plant artifact. So the 5 of 27 cannot be used to say how the map rows behave. It also cannot be used to say the map is wrong.

## 4. What this means for the paper, and what is open

- Do not cite A4 as support for the class-to-row map. Do not cite it as evidence against the map either. State that the frozen simulation failed its bar and that the failure traces to the plant (zero values), as a limit.
- Part 1 stays as the fallback wording: one non-circular epigenetic task, descriptive, a miss.
- A clean A4 needs a new pre-registration with a plant that keeps the value distribution (for example add the shift only to non-zero values and keep the floor at 0 and the ceiling at 1, or plant by swapping real patient values between classes). That is a new round with a new freeze, not a change to this one (no rescue after C4, PREREG_v219 3.6). The cost is again about 45 to 75 GPU-hours on A30.

## 5. Run record

- C1 88fc035 (prereg, lead review, FREEZE_v219.md). Code 318aba7, fix 953247f (columns are HGNC symbols, found when calibration job 8698884 failed in 12 s). C4 02262e1 (FREEZE_v219_A4.md, plant_spec sha256 667ce771...c848, all 117 oracle AUCs within 0.005, 117 of 117 unit tests pass).
- Jobs: Part 1 falcon 863624 (A30). A4 falcon 863951 to 863971 (A30, 21 jobs, all COMPLETE). Calibration tinkercliffs 8702141.
- Scored once each: Part 1 with scripts/score_v219.py, A4 with scripts/score_spike_v219.py --score (null check first).
- Ledger E27 to E33 on the Deepmed2 repo.
