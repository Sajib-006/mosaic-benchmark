# v192: a benchmark setup that matches the field (written 2026-10-13, before any run)

## Why
Most recent papers (docs/LITERATURE_PROTOCOLS_2026-10.md) test on random splits inside one TCGA cohort. Our earlier
headline tests used a different cohort and platform (TCGA to CPTAC), which is much harder and not comparable. From now
on the main benchmark uses the field's setting, with fairer rules; cross-cohort stays as a separate robustness section.

## Datasets (all public, all rebuilt the same way)
Omics for every TCGA set: mRNA, DNA methylation, miRNA (the field's standard three), from the TCGA PanCanAtlas files.
| Set | Label | Classes | Approx. samples | Role |
|---|---|---|---|---|
| BRCA (MOGONET release) | PAM50 subtype | 5 | 875 | development, direct comparison with published numbers |
| ROSMAP (MOGONET release) | Alzheimer's vs control | 2 | 351 | development, direct comparison |
| KIPAN | kidney type (KICH, KIRC, KIRP) | 3 | 650-700 | development |
| LGG | grade 2 vs 3 | 2 | about 510 | development |
| UCEC | genomic subtype (POLE, MSI, CN-low, CN-high) | 4 | about 400 | **sealed** |
| STAD | molecular subtype (EBV, MSI, GS, CIN) | 4 | about 300 | **sealed** |
| COADREAD | genomic subtype (CIN, GS, MSI) | 3 | about 300 | **sealed** |
| PRAD | molecular subtype (ERG, ETV1, ETV4, SPOP, other) | 5 | about 300 | **sealed** |
| HNSC | HPV status or expression subtype | 2 to 4 | about 400 | **sealed** |
Why this mix: BRCA and ROSMAP let us quote published numbers; KIPAN and LGG are also used by MOGONET, MOGOLA and MOTCS.
The sealed sets mostly have labels defined from DNA or pathology, not from RNA, so other omics can really add
information. Sealed sets are built and checked for counts only, then not opened until the method is frozen.

## Split
- 5 repeats of stratified 5-fold cross-validation (25 test folds), fixed seeds, the same folds for every method.
- For BRCA and ROSMAP also the released 70/30 split and 5 random 70/30 splits, to match published tables.
- Classes with fewer than 10 samples are dropped before splitting (decided by counts).

## Settings that keep it fair
1. Everything that learns from data (feature filtering and selection, scaling, ComBat if any, model settings) is fit
   on the training part of each fold only. The test fold is used once, for scoring.
2. Every method, ours and the baselines, gets the same tuning budget: settings chosen by 3-fold CV inside the
   training part, from a grid written before the run.
3. Baselines: (a) tuned simple models: logistic regression per omic, early concatenation, stacking, random forest,
   XGBoost, SVM; best_simple = the one picked by inner CV; (b) published methods run from their official code with
   their own settings: MOGONET, and others with public code (MOTCS, MoGCN, HyperTMO if available).
4. Metrics: accuracy, macro-F1, weighted F1, and AUC for 2-class tasks. Mean and standard error over the 25 folds.
   Paired comparisons with the corrected resampled t-test (Nadeau-Bengio) and per-dataset win counts.

## Order and pass rule
1. Build all 9 sets; record counts (no model run on sealed sets).
2. Development on BRCA, ROSMAP, KIPAN, LGG: baselines and our candidate methods; pick our method by inner-CV score only.
3. Freeze the method and its settings in a committed file.
4. Run once on the 5 sealed sets.
Pass: on the sealed sets, our method beats both best_simple and the best published method by at least 0.02
macro-F1 on average, with a 95% interval above zero, and loses clearly on none. Reported whatever it shows.
Cross-cohort TCGA to CPTAC results are reported separately as robustness, not as the main test.
