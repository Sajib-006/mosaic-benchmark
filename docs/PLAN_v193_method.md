# v193: method design and test plan (written 2026-10-13, before any code is run)

Builds on `docs/PLAN_v192_benchmark_setup.md` (datasets, splits, sealed sets) and `docs/deepdive/00_SYNTHESIS.md`
(what other methods show works). Working name of our method: **NAMO** (noise-aware multi-omics). Name can change.

## 1. The method
Inputs per omic (mRNA, methylation, miRNA). Feature selection inside each training fold: variance filter, then ANOVA
top-k per omic (k tuned from {500, 1000, 2000}), z-score with training statistics.

**Backbone (only ingredients with ablation evidence elsewhere):**
1. Per-omic encoder: Linear -> LayerNorm -> GELU -> dropout -> Linear to d (d in {64, 128}).
2. Input masking with a consistency loss: each training step, mask a random 30-50% of each omic's features;
   the encoder output of the masked input must match the unmasked one (cosine loss, weight in {0.1, 0.5, 1}).
3. Modality dropout: drop each whole omic with probability 0.2 (never all).
4. One token per omic plus a learned omic embedding; 1-2 layers of attention over the omic tokens (4 heads).
5. Per-sample omic confidence: a head on each token predicts the true-class probability of that omic's own
   classifier (TCP target, detached); tokens are scaled by it before pooling.
6. Classifier on the pooled vector. Class-balanced cross-entropy (inverse class frequency, correct direction).

**New part: noise-aware training (the claim of novelty).**
- Inside the training fold only: 5-fold cross-fitted out-of-fold probabilities from a fast model (tuned elastic net on
  all omics) give each training patient a label-trust score t_i = p_oof(given label) relative to its class average.
- Loss per patient: t_i * CE(given label) + (1 - t_i) * CE(soft target), where the soft target mixes the given label
  with the cross-fitted probabilities. Patients whose label is strongly contradicted by the non-RNA omics get the
  lowest trust (this uses the finding of our v173 audit).
- Nothing about the test fold is used.

**Training:** AdamW, lr in {3e-4, 1e-3}, weight decay 1e-4, batch 64, up to 300 epochs, early stopping on an inner
validation split (20% of the training fold) by macro-F1. Never on the test fold.

## 2. Baselines (same folds, same feature selection, same tuning budget)
Tuning budget for every method: 20 random settings, chosen by inner 3-fold CV on the training part.
- Simple: elastic net / L1 logistic per omic and concatenated; stacking; XGBoost; SVM; best_simple (inner-CV pick).
- Tabular foundation model: TabPFN-Wide (in-context, no tuning needed).
- Published deep methods, official code, adapted only to our folds and to validation-based stopping:
  MOGONET, MMDynamics, CMGL. (CLCLSA if time allows.)
- Our backbone without the noise-aware part (to measure what the new part adds).

## 3. Tests
**A. Main benchmark** (v192): 5 x 5-fold CV. Development sets BRCA, ROSMAP, KIPAN, LGG; sealed sets UCEC, STAD,
COADREAD, PRAD, HNSC, run once after the freeze.

**B. Label-noise tests (to show the new part works for the right reason).**
1. Planted noise: flip 10% and 20% of training labels at random (and, more realistic, between neighbouring
   classes such as LumA/LumB); score on the original test labels. Expected: NAMO loses less than all baselines.
2. Real noise, checked independently: TCGA BRCA PanCanAtlas PAM50, scoring only on test patients whose label agrees
   with clinical ER/HER2 status ("verified" labels, as in v173). Labels flagged and down-weighted by NAMO must
   conflict with ER/HER2 or DNA evidence more often than unflagged ones (permutation test).
3. Control: shuffle the trust scores across patients; the gain must disappear.

**C. Ablations** (development sets): remove each of masking, modality dropout, attention, confidence, noise-aware loss.

## 4. Pass rule (fixed now)
- Sealed sets: NAMO beats best_simple and the best published method (rerun) by at least 0.02 macro-F1 on average,
  with a 95% interval above zero (corrected resampled t-test over folds, and bootstrap over sets), and loses clearly
  on none.
- Planted noise at 20%: NAMO keeps at least half of its clean-label score margin over best_simple.
- The trust-shuffle control removes the noise-aware gain.
Results are reported whatever they show; if the rule fails, the paper is the clean benchmark plus the analysis.

## 5. Order
1. Baselines on the 4 development sets (also gives our version of the published numbers under a clean protocol).
2. NAMO and ablations on the development sets; settings chosen by inner CV only.
3. Freeze NAMO in a committed file.
4. Sealed sets once; label-noise tests B1-B3.
