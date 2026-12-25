# v210 PaD pilot result (2026-11-05)

Stage S2 of `docs/PLAN_v210_interpretable_method.md`: ten old sets, folds 0 to 9, spec fixed (with the one revision in section 11). Gates applied once. Source: `artifacts/bench_v210/pad/analysis.json` (server).
These are development sets that were read before, so the numbers are a go or no-go gate, not a paper result.

## Outcome: PaD is killed (G1 fails)

| Gate | Rule | Result | Pass |
|---|---|---|---|
| G1 safety | PaD minus LE at least -0.015 on 9 of 10 sets, at least -0.030 on all | 4 sets pass -0.015; rosmap -0.102, coadread -0.056, brca_tcga -0.044 are below -0.030 | no |
| G2 weak spots | prad at least +0.05, hnsc at least +0.03 | prad +0.081, hnsc +0.010 | no |
| G3 near-best | mean regret at most 0.012, max at most 0.035 | mean 0.041, max 0.108 (rosmap) | no |
| G4 biology | 6 of 8 gold checks and better than ENET in 5 of 6 comparisons | 5 of 8 checks; better than ENET in 2 of 6 | no |
| G5 prior control | 3 or more passed checks fail in 2 of 3 random draws | 3 checks fail in 2+ draws (checks 2, 4, 6) | yes |
| G6 stability | top-50 Jaccard at least ENET on 7 of 10 sets | 2 of 10 | no |

Per the plan: G1 fails, so kill. G4 also fails, so the biology claim is dropped too.

## Macro-F1, mean of folds 0 to 9 (PaD, then LE, LST, ENET, mRNA-only LR)

brca 0.739, 0.749, 0.767, 0.742, 0.767. brca_tcga 0.804, 0.848, 0.851, 0.835, 0.860. rosmap 0.715, 0.817, 0.823, 0.777, 0.753. lgg 0.707, 0.708, 0.713, 0.709, 0.693.
kipan 0.965, 0.948, 0.970, 0.973, 0.943. ucec 0.779, 0.808, 0.797, 0.804, 0.783. stad 0.853, 0.878, 0.872, 0.869, 0.864. coadread 0.779, 0.835, 0.832, 0.820, 0.837.
prad 0.910, 0.829, 0.879, 0.933, 0.874. hnsc 0.856, 0.846, 0.902, 0.846, 0.909.

PaD fixes the PRAD failure of late fusion (+0.081 over LE) and ties LE on hnsc and lgg, but it loses 0.03 to 0.06 on four other sets. S1 (folds 0 to 2) looked better on ucec (+0.028); on folds 0 to 9 it is -0.029, so three folds were too few.

## Gold checks (not gates on their own)

Passed: 2 (estrogen and proliferation programs in brca_tcga), 3 (ERG, ETV1, ETV4 top of their classes in prad), 4 (MLH1 top of MSI in at least 2 of 3 cohorts), 5 (CIMP largest for EBV in stad), 6 (hypoxia and CA9 in kipan).
Failed: 1 (PAM50 recovery, 8 genes in the top 50, need 10), 7 (hnsc programs), 8 (cross-cohort MSI agreement: ucec-stad 0.032 and ucec-coadread 0.002 are below the null 95th percentile; stad-coadread 0.055 passes).
Against ENET (same gold items, same rule): PaD is strictly better in 2 of 6 (coadread MLH1 rank 1 vs 2, kipan CA9 rank 8 vs 44), tied in 3 (PAM50 8 vs 8, prad rank sum 3 vs 3, ucec MLH1 1 vs 1, stad MLH1 1 vs 1 count as ties), so it does not read the biology better than a plain elastic net.
Pre-registered methylation-share hypothesis: methylation share of the score is higher for MSI (and EBV) than for CIN in stad (MSI 0.43, EBV 0.59, CIN 0.29) and coadread (0.16 vs 0.04), so 2 of 3 cohorts support it. This is reported only.
Top-50 gene lists are less stable across folds than ENET's on 8 of 10 sets.

## Caveats

- The G5 pass is weak: it only says some checks also pass with random gene sets. Check 4 (MLH1) fails in all 3 random draws, which is the one clean sign that the real prior matters.
- rosmap and brca use the MOGONET "reduced" blocks. In rosmap none of the 200 methylation feature names mapped to a gene (0 of 200), and no Hallmark set had 3 mapped genes (a constant program column was added to avoid a crash, 2026-11-05). So rosmap PaD has no methylation signal. This does not change the G1 verdict (coadread and brca_tcga fail on full data), but the rosmap number is a floor.
- ENET refits for the gene comparison are lighter than the stored baseline (k 1000, 10 settings). G5 used folds 0 to 4. Both were fixed in plan section 11 before results.
- Hyperparameter search is only 20 random settings out of about 8,000 grid points, which may hurt PaD on the dense sets.

## What it means

PaD is safe on none of the "never much worse than LE" tests and is not more readable than ENET. By the plan it is dropped as the method. The useful by-products for the benchmark paper are: the late-fusion failure on PRAD is fixed by gene-level outlier features, and MLH1 promoter methylation and low expression mark MSI in ucec, stad and coadread. Candidate B should not run (it builds on A). The next method idea is a decision for the user.
