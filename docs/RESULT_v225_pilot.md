# Result v225 pilot: protein layer test

Verdict: **KILL**. K1, K2 and K4 fire. K0 does not fire. The rules were applied once, as frozen in docs/FREEZE_v225_pilot.md (sha256 5e06162b8a34ba767161b3d5a6ffc92261207355d8ee9767dd1ec67b9cc29c27, checked before scoring, and the code hashes of the freeze match the scripts that ran). No rule was changed. The main test was not run and no fused row with real layers was scored on a real label.

Plan: docs/PREREG_v225.md section 10. Scoring: scripts/score_pilot_v225.py, one run, output docs/v225/pilot_scores_v225.json. Figure: figures/v225_pilot/fig_v225_pilot.png and .pdf, one CSV per panel in the same folder. Ledger rows E74 to E76.

## 1. The number for each rule

| Rule | Value | Bar | Fires |
|---|---|---|---|
| K0, tasks and cohorts | 48 tasks, 10 cohorts | at least 30 and 8 | no |
| K1, power of the low-side test at a true ratio of 1.0, pair A | 0.478 | at least 0.70 | **yes** |
| K1, same, pair B | 0.968 | at least 0.70 | no |
| K2, gate G1 (share detected at u = 0, pair B) | 0.100 (3 of 30) | at most 0.20 | no |
| K2, gate G2 (share detected at u = 0.5, dense, pair B) | 0.133 (4 of 30) | at least 0.80 | **yes** |
| K4, shuffled-label mean macro-F1 by row | 0.437 to 0.504 | 0.45 to 0.55 | **yes** (late_stack 0.437) |
| K6, plex leak (step 0) | 5 of 48 tasks at 0.60 or more | more than a quarter | no |

K1 and K2 each stop the plan. K4 alone says stop until the cause is found, and a code fix needs a new freeze.

## 2. K1, noise of the test under shuffled protein layers (P1)

48 tasks, repeats 0 and 1. Pair A is MRNA against LE3 with shuffled layers. Pair B is INT_M against INT with shuffled layers.

| | Pair A | Pair B |
|---|---|---|
| Mean log ratio (ratio) | 0.156 (1.168) | 0.028 (1.028) |
| Task SD of the log ratio | 0.110 | 0.093 |
| Cohort SD | 0.078 | 0.000 |
| Power at ratio 1.0 | 0.478 | 0.968 |
| Power with twice the cohort SD (not a rule) | 0.230 | 0.968 |

Mean pooled macro-F1 over the 48 tasks: MRNA 0.655, LE3 with shuffled layers 0.556, INT_M 0.656, INT with shuffled layers 0.640.

Reading. Pair A fails because two blocks of noise cost equal-weight late fusion a lot at about 100 patients: LE3 with noise heads scored 0.556 against 0.655 for MRNA, a ratio of 1.17. Pair B keeps the cost small (ratio 1.03) because the cross-validation pick can drop the noisy fused rows, and its power is 0.97. The plan did not give pair A a margin for this, so the bar of 0.70 for both pairs is not met. The power rests on a ratio of 1.0, and a true ratio of 1.0 is not what the noise-only fused row gives here.

## 3. K2, planted labels (P2)

210 planted labels (10 cohorts, shares u of 0, 0.25, 0.5 and 0.75, dense and sparse kinds, 3 draws), real layers, repeat 0. Detected means INT_M / INT below 0.95. Table CSV: figures/v225_pilot/panel_d.csv and panel_c.csv.

| u | Dense, pair B | Sparse, pair B | Dense, pair A | Sparse, pair A |
|---|---|---|---|---|
| 0 | 0.100 | none | 0.067 | none |
| 0.25 | 0.233 | 0.167 | 0.067 | 0.100 |
| 0.5 | 0.133 | 0.167 | 0.133 | 0.100 |
| 0.75 | 0.233 | 0.333 | 0.167 | 0.067 |

Smallest u with 0.80 detected: not reached for the dense kind or the sparse kind (best share 0.33 at u = 0.75).

Mean pooled macro-F1 of the planted labels, dense kind: at u = 0 MRNA 0.742, INT_M 0.734, INT 0.729. At u = 0.75 MRNA 0.570, INT_M 0.562, INT 0.560. So as the label moves onto the protein-only part, every row loses score and the fused rows with the real proteome and phosphoproteome do not recover it. The ratio INT_M / INT stays at 0.995 to 1.029 at every u. At this size (about 100 patients and 10,000 or more protein features) the fused models do not read protein-only signal that is known to be there. A tie in the main test could not be told apart from a test that cannot see protein, which is what K2 is meant to catch.

## 4. K4, shuffled labels (NC2)

One task per cohort (the first in the task list), labels permuted, repeat 0. Mean pooled macro-F1 over the 10 cohorts.

| Row | Mean macro-F1 | Against 0.45 to 0.55 |
|---|---|---|
| MRNA | 0.490 | inside |
| ENET_M | 0.491 | inside |
| L2C_M | 0.488 | inside |
| XGB_M | 0.452 | inside |
| LE3 | 0.465 | inside |
| late_stack | 0.437 | outside |
| ENET | 0.504 | inside |
| L2C | 0.472 | inside |
| XGB | 0.472 | inside |
| INT_M | 0.479 | inside |
| INT | 0.459 | inside |

One row lies outside the band: late_stack at 0.437. XGB_M (0.452) and INT (0.459) are close to the lower edge. Most rows sit below 0.5. Macro-F1 under shuffled labels with 20 patients per test fold and a 20 to 30 percent small class is expected to sit below 0.5 for balanced-weight models (the small class is called too often), and the band of 0.45 to 0.55 was set without a measured spread of this mean over 10 cohorts. The cause of the K4 firing was not studied further, because K1 and K2 already stop the plan and no rule may change after the freeze. This is a reading, not a finding.

## 5. Checks

- Freeze hash and code hashes checked before scoring (match).
- All prediction files existed (P1 1,920, P2 4,200, NC2 200). Five extra XGB top-up jobs (falcon A30, 1018108 to 1018112) shared the backlog. Done-guards skipped any fold whose file existed, so no fold was refit and no file was overwritten.
- Scoring ran once. Nothing was rerun after seeing the numbers.
- Unit tests: 11 passed before the freeze.

## 6. What this means

Paper sentence for the kill by K1 and K2 (plan section 8): "A test of the proteome and phosphoproteome was planned and stopped before any score, because cohorts of about 100 patients gave too little power for the pre-set margin, and a check with planted labels showed that the models could not detect protein-only signal at this cohort size."

Next steps from plan section 12, ranked: (1) the pooled-training design (S10) as its own pre-registered primary test, because the planted gate shows that about 100 training patients are too few for protein-only signal and pooling cohorts is the one way in the plan to give the models more; any such plan needs its own pilot with a pair A margin that allows for the cost of noise heads; (2) therapy response in trial cohorts; (3) write the v224 paper as it is.

Decision for the lead: the pilot is a clean KILL by the frozen rules. Do not start the main test.
