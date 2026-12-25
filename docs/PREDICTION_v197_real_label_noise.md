# v197: real label-noise test, predictions written before the run (2026-10-17)

Method under test: CoLate (scripts/run_colate_v196.py), frozen at commit 4fcb5e2. No setting is changed for this test.

## Data
- New set `brca_tcga`: TCGA BRCA primary tumours, PAM50 label from TCGASubtype.20170308 (LumA, LumB, Basal, Her2,
  Normal), mRNA + gene-level methylation + miRNA from the same sources and filters as the other v192 sets
  (scripts/build_bench_v192.py). Same 5 x 5 fold scheme (seed 2026).
- Independent evidence (never used in training or tuning): ER status by IHC; HER2 status by FISH when available,
  otherwise IHC (Equivocal or missing = unknown). From data/raw/orthogonal_labels_v125/brca_tcga_data_clinical_patient.txt.
- Conflict rules from docs/LABEL_EXPECTATIONS_v173.md (written 2026-09-30): LumA conflicts if ER- or HER2+; LumB if ER-;
  Her2 if HER2- and ER+; Basal if ER+ or HER2+. Normal-like: no rule (left out of conflict tests).

## Tests and predictions
1. Flags find real errors. In each outer training part (real labels, no planted noise), the co-teaching score s
   is computed as in CoLate. Prediction: AUROC of (-s) for "label conflicts with IHC" (patients with a rule and known
   IHC) is above 0.60 and above the single-model trust score, averaged over the 25 folds.
2. Better on verified patients. Test patients whose PAM50 label agrees with IHC (known IHC, no conflict) form the
   verified subset. Prediction: CoLate beats tuned late_equal on macro-F1 of the verified subset, paired over 25 folds,
   interval above zero.
3. Shuffled weights (colate_shuf) do not show the gain in test 2.
If 1 fails, the "finds real label errors" claim is dropped. If 2 fails, the BRCA clean-label gain is not shown to
come from real label noise.

## Next prediction (sealed sets, run once after this test)
CoLate beats late_equal on HNSC (expression-defined subtypes) and shows no gain (within 0.01) on UCEC, STAD,
COADREAD, PRAD (DNA-defined subtypes).
