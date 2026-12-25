# v213 driver-first fusion (DFF) pilot result (2026-11-05)

Rules: `docs/DECISION_v213.md` section 2.2 and `docs/EXPERIMENT_LEDGER.md` (v213), written before any run. Applied once. Old sets only, folds 0 to 9, CPU only, LE = stored late_equal predictions.
Source: `artifacts/bench_v213/driverfirst/` (server). Script: `scripts/run_dff_v213.py`, `scripts/analyze_dff_v213.py`.

## Outcome: DFF is DROPPED

Step 0 (prad per-class gap, LE vs ENET): 97.8 percent of the 0.104 macro-F1 gap sits in ERG, ETV1 and ETV4 (class F1 gaps 0.006, 0.115, 0.386). Passed, so the pilot ran.

| Rule | Result | Fires |
|---|---|---|
| K0a any set below -0.010 | sets below: brca_tcga (-0.010), stad (-0.012) | yes |
| K0b prad gain below +0.040 | prad gain +0.072 | no |
| K0c fewer than 2 of 3 prad fusion classes fire (at least 5 of 10 folds) | firing classes: 1-ERG, 2-ETV1, 3-ETV4 | no |
| K0c fires in coadread, ucec or brca_tcga, or stad other than EBV with CIMP | brca_tcga:Basal fired in 10 of 10 folds; stad:EBV fired in 7 of 10 folds, 7 not EBV with CIMP (top feature meth:ARPC1B (high)); stad:MSI fired in 2 of 10 folds, 2 not EBV with CIMP (top feature mrna:MLH1 (low)) | yes |

## Per set (mean over folds 0 to 9, macro-F1)

| Set | LE | DFF | Gain | Test rows changed | Gate fired (class: top feature, folds fired) |
|---|---|---|---|---|---|
| brca | 0.749 | 0.749 | +0.000 | 0 of 1750 | never |
| brca_tcga | 0.848 | 0.838 | -0.010 | 20 of 1534 | Basal: mrna:MLPH (low), 10/10 |
| rosmap | 0.817 | 0.817 | +0.000 | 0 of 702 | never |
| lgg | 0.708 | 0.708 | +0.000 | 0 of 1016 | never |
| kipan | 0.948 | 0.955 | +0.007 | 12 of 1282 | KICH: mirna:hsa-miR-1197 (low), 10/10; KIRC: mirna:hsa-miR-126-3p (high), 9/10; KIRP: mirna:hsa-miR-126-5p (low), 3/10 |
| ucec | 0.808 | 0.808 | +0.000 | 0 of 796 | never |
| stad | 0.878 | 0.867 | -0.012 | 8 of 672 | EBV: meth:ARPC1B (high), 7/10; MSI: mrna:MLH1 (low), 2/10 |
| coadread | 0.835 | 0.835 | +0.000 | 0 of 694 | never |
| prad | 0.829 | 0.901 | +0.072 | 52 of 628 | 1-ERG: mrna:ERG (high), 10/10; 2-ETV1: mrna:ETV1 (high), 10/10; 3-ETV4: mrna:ETV4 (high), 10/10; 5-SPOP: mrna:CCDC141 (high), 7/10 |
| hnsc | 0.846 | 0.846 | +0.000 | 0 of 552 | never |

Method for all rows: DFF (frozen spec). Gain is DFF minus LE on the same test rows. "Feature" is omic:gene and the direction of the class (high or low).

Unit test, shuffled training labels on ucec folds 0 to 2: classes fired 0, test rows changed 0 (the gate should almost never fire).

## What it means

Because at least one K0 rule fired, the method is dropped by the memo. No FREEZE_v213 and no panel run.
