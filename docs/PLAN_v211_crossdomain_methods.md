# v211: methods from other fields, one shared cheap screen (plan, 2026-11-04)

Planner only. No model was fit and no job was launched. No f_* (F) set, fold, cache, log or result was opened, listed or scored.
Numbers below were read on 2026-11-04 from stored old-set files only (read-only):
`artifacts/bench_v193/simple/<set>/folds.csv`, `artifacts/bench_v193/deep/{mmdynamics,cmgl,tabpfnwide,mogonet}/<set>/folds.csv`,
`artifacts/bench_v204/mrna_only_lr/<set>/folds.csv`, `artifacts/bench_v208/stage0_choose_10sets.log`, `poster/old_means.csv`,
and the key list of `artifacts/bench_v208/cache/prad/fold0.npz`. Paths were built from explicit old-set names, never by listing a parent folder.

Decision sets (9): brca, brca_tcga, lgg, kipan, ucec, stad, coadread, prad, hnsc. rosmap is run and reported but never used in a decision.
PaD (PLAN_v210) is in its S2 pilot. Nothing here repeats it. If PaD passes, it can become an anchor or an expert in round 2 (section 9).

---

## 1. What the stored numbers say (the target)

### 1.1 Stored single rows, mean macro-F1

Folds 0 to 9 (the full screen) and folds 0 to 2 (stage 1). Regret = best stored row on that set minus the row (hindsight, so biased up a little).

| Set | LE | LST | ENET | L2C | SVM | XGB | mRNA-only | MM | CMGL | best row (0-9) | best row (0-2) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| brca | 0.749 | 0.767 | 0.742 | 0.759 | 0.748 | 0.675 | 0.767 | **0.796** | 0.789 | MM 0.796 | MM 0.807 |
| brca_tcga | 0.848 | 0.851 | 0.835 | 0.845 | 0.847 | 0.845 | 0.860 | 0.860 | **0.865** | CMGL 0.865 | LE 0.852 |
| lgg | 0.708 | 0.713 | 0.709 | 0.695 | 0.719 | 0.721 | 0.693 | 0.712 | 0.692 | TabPFN-Wide 0.722 | TabPFN-Wide 0.726 |
| kipan | 0.948 | 0.970 | 0.973 | 0.967 | **0.977** | 0.976 | 0.943 | 0.950 | 0.958 | SVM 0.977 | ENET 0.976 |
| ucec | **0.808** | 0.797 | 0.804 | 0.795 | 0.798 | 0.769 | 0.783 | 0.799 | 0.749 | LE 0.808 | ENET 0.818 |
| stad | **0.878** | 0.872 | 0.869 | 0.877 | 0.859 | 0.848 | 0.864 | 0.851 | 0.826 | LE 0.878 | LE 0.870 |
| coadread | 0.835 | 0.832 | 0.820 | 0.832 | 0.804 | 0.816 | **0.837** | 0.743 | 0.791 | mRNA-only 0.837 | LST 0.836 |
| prad | 0.829 | 0.879 | **0.933** | 0.769 | 0.725 | 0.927 | 0.874 | 0.742 | 0.719 | ENET 0.933 | ENET 0.937 |
| hnsc | 0.846 | 0.902 | 0.846 | 0.870 | 0.843 | 0.842 | **0.909** | 0.834 | 0.803 | mRNA-only 0.909 | LST 0.907 |

Mean / max regret over the 9 sets (rows with all 9 sets):

| Row | folds 0-9 | folds 0-2 |
|---|---|---|
| LST late_stack | **0.016 / 0.054** | **0.021 / 0.041** |
| ENET enet_concat | 0.022 / 0.063 | 0.022 / 0.066 |
| mRNA-only LR | 0.022 / 0.059 | 0.032 / 0.056 |
| LE late_equal | 0.031 / 0.104 | 0.037 / 0.077 |
| XGB | 0.034 / 0.121 | 0.038 / 0.116 |
| L2C | 0.035 / 0.164 | 0.040 / 0.203 |

Fold-to-fold SD of the paired gap (row minus LE) is 0.015 to 0.06 on most sets and up to 0.12 on prad.
So a 3-fold set mean has a standard error of about 0.02 to 0.03 per set, and about 0.006 for a 9-set mean. Stage 1 can only catch large effects.

### 1.2 The existing combiners are already close to the hindsight best (important)

From `artifacts/bench_v208/stage0_choose_10sets.log` (10 folds, bag test predictions). Regret there is against the best of stored rows plus every
expert bag and full row, so it is a little stricter than 1.1. Values for the 9 decision sets:

| Combiner | regret per set (brca_tcga, brca, lgg, kipan, ucec, stad, coadread, prad, hnsc) | mean | max | gain vs LE, worst set |
|---|---|---|---|---|
| P3-X (frozen for F, anchor LE) | 0.001, 0.001, 0.012, 0.021, 0.000, 0.004, 0.025, 0.027, 0.030 | 0.013 | 0.030 | -0.000 |
| **P4-X** (bagged ensemble selection, no anchor) | 0.000, -0.001, 0.003, 0.009, 0.000, 0.007, 0.013, 0.003, 0.013 | **0.005** | **0.013** | +0.001 (rosmap -0.014, not a decision set) |
| P6-X (anchor best OOF expert) | 0.016, -0.007, 0.008, 0.002, -0.000, 0.023, 0.007, 0.015, 0.005 | 0.008 | 0.023 | -0.015 (stad) |
| P7-X | 0.006, -0.005, 0.002, 0.002, -0.003, 0.010, 0.026, 0.015, 0.018 | 0.008 | 0.026 | -0.002 |
| S3 (top 3 by OOF, equal) | 0.004, -0.005, -0.002, 0.003, 0.004, 0.018, 0.000, 0.012, 0.015 | 0.005 | 0.018 | -0.010 (stad) |

Reading:
1. With rosmap out of the decision, **P4-X is the incumbent** (mean regret 0.005, max 0.013). Any new combiner must beat it, not only P3-X.
   The room left for a combiner on the old 9 sets is small: about 0.005 on the mean.
2. The best single row (LST) has mean regret 0.016 and max 0.054. There is clear room for a better **single model**.
3. Where the combiners still lose: hnsc and coadread (the hindsight best is mRNA-only LR, which is **not** in the 10-expert cache), kipan (SVM).

### 1.3 Four failure modes a method must cover

| Mode | Sets | What wins | What loses | Biological or statistical reason |
|---|---|---|---|---|
| M1 one outlier gene per class | prad | ENET 0.933, XGB 0.927 | L2C 0.769, SVM 0.725, LE 0.829 | ERG, ETV1, ETV4 fusions make one gene very high in that class. A threshold or a sparse weight catches it; dense L2 and averaging wash it out. |
| M2 label made from one omic | hnsc (also coadread a little) | mRNA-only 0.909, LST 0.902 | LE 0.846, ENET 0.846 | The label is an mRNA cluster. Methylation and miRNA heads add noise under equal weights. The signal is a dense program, so pure sparsity fails. |
| M3 thresholds or bends | kipan, lgg | SVM 0.977, XGB 0.976 | LE 0.948 | Histology classes differ by on/off programs (hypoxia in clear cell). Non-linear models gain a little. |
| M4 smooth non-linear signal in curated features | brca, brca_tcga | MM 0.796, CMGL 0.865 | LE 0.749, XGB 0.675 | MOGONET-release features (1,000 per omic). Deep models gain about 0.03 on brca; trees do not. |

---

## 2. Brainstorm (wide), one line each

Kept ideas are in bold and are worked out in section 3. "Prior review" points to `docs/crossfield_review/`.

| Field | Idea | Verdict and reason |
|---|---|---|
| Statistical learning theory | **Q-aggregation with a prior on LE (exact oracle inequality)** | Kept (Q). The theory says what P3 and P6 get wrong: convex mixing cannot track the best expert, plain selection is noisy. Q-aggregation is the proven middle. |
| Bayesian decision theory, meta-analysis | **Empirical Bayes selection across cohorts** | Kept (E). P6 failed from OOF noise. Shrinking each fold's OOF gap with a prior learned from the other old cohorts is the Bayes answer to "when to leave late fusion". |
| Control and estimation (Kalman update), boosting | **Anchored residual boosting: dense anchor plus tree corrections** | Kept (A). One model that covers M1 to M3. The anchor is the prior mean, trees are a damped update, early stopping is the gain. |
| Aerospace sensor fusion (information filter, covariance intersection), forecast combination | **Information filter over a per-omic sensor array** | Kept (I) at low rank. Overlaps with C1 of prior review 02 (never piloted). New part: sensors include sparse per-omic heads, which LST lacks for prad. |
| Kernel and neural tangent theory | **Per-omic MKL with NTK, linear and outlier kernels** | Kept (K) at low rank. Only idea aimed at M4 without training choices. Prior review 03 ranked it low (SVM-RBF ties). |
| Coding theory | **Class-wise model choice (one-vs-rest code)** | Kept (C) at low rank. Classes in one cohort differ in signal type (fusion classes vs "other"). Cheap form on the cache. |
| Economics (forecast combination puzzle) | Equal weights beat estimated weights | Used as a reason inside Q and E, not a method. |
| Optimal transport | Align omics or cohorts | Dropped. Omics come from the same patients; no shift inside a TCGA cohort. Fits external transfer only. |
| Information theory | Partial information decomposition to route omics | Dropped. PID estimates at n 170 to 800 are noisier than the OOF scores E already uses. |
| Information theory | Information bottleneck nets | Dropped. Deep arm already lost; same training-choice problems. |
| Physics, random matrix theory | Eigenvalue cleaning inside LDA | Dropped. Prior review 01 (2.7): ties L2 logistic at best. |
| Physics, diffusion | Heat-kernel smoothing on gene networks | Dropped. Smooths away single-gene outliers (M1); composite gene-set features rarely beat single genes. |
| Signal processing | Matched filters, outlier hinges, sparse plus dense | Dropped as a separate idea: PaD already has hinges and programs plus drivers. |
| Signal processing | Smoothing methylation along the genome | Dropped. PaD's promoter means already pool CpGs per gene. |
| Robust statistics | Rank (nonparanormal) features, robust losses | Dropped. Rank transforms cap the outliers that carry M1; real label noise was not found (C5). |
| Control, fault detection | Per-sample omic routing on quality | Dropped. v106 to v118 routers never switched. |
| Pattern recognition | Per-patient dynamic expert choice (local competence) | Dropped for now. Neighbourhoods at n 200 are too small; per-sample weighting lost before (v127, v152). |
| Belief functions | Evidential fusion with discount rates | Dropped. Prior review 02 C5: chance about 7 percent. |
| Bayesian | Horseshoe PaD | Owned by PLAN_v210 (candidate B). Not repeated. |
| Tabular foundation models | TabPFN as stacker on OOF probabilities | Reserve. Per-omic TabPFN and ICL failed (v203, v204). As a meta-learner it is untested. Round 2 only. |
| Statistics | Cooperative learning, macro-F1 decision offsets | Dropped. Both piloted in v204 and failed. |
| Causal inference | Invariance across tissue source sites | Dropped for this screen. Helps external transfer, not within-cohort CV. |

---

## 3. Six candidates

Notation: i patient, k class (K classes), e expert, o omic. OOF = cross-fitted out-of-fold probabilities on the outer training rows (cache key `oof_<e>`,
5 parts, split seed 2026 + fold + 7, part id in `cv_part`). Test probabilities are bagged (`te_bag_<e>`), as in FREEZE_v208.
The 10 cache experts: LE, SVM, TAB, TW, MM, CMGL, ENET, L2C, XGB, LST.

### A. ARB: anchored residual boosting (dense anchor plus sparse tree corrections)

**Core math.**
eta_ik = o_ik + sum_{m=1..M} nu * h_mk(x_i), p_i = softmax(eta_i).
o_i = row-centred log of the cross-fitted LST probabilities (training rows: `oof_LST`; test rows: `te_bag_LST`).
h_mk are depth 1 to 3 regression trees fit by second-order boosting on the multinomial loss (XGBoost with `base_margin` = o), on ANOVA top-k features per omic.
M is tuned by inner CV and **M = 0 is always one of the 20 settings**, which gives back the anchor exactly.
Kalman reading: o is the prior mean of the class log-odds, each tree is a measurement update on the residual, nu is the gain, and early stopping stops the update when the evidence is weak.

**Why it should beat tuned late fusion and the per-cohort best.**
M1 (prad): a depth-1 tree on ERG, ETV1 or ETV4 is exactly "gene above cut means this class". XGB alone reaches 0.927 this way, but it loses the dense signal that LST keeps for SPOP and "other".
Boosting from LST adds the cuts and keeps the dense part. M2 (hnsc): the anchor already holds the mRNA program (LST 0.902), so inner CV should pick a small M. M3 (kipan): trees add thresholds (XGB 0.976 vs LST 0.970).
M4 (brca): trees hurt alone (XGB 0.675), so the M = 0 option must protect it. Unlike XGB alone, trees here only model what the dense model misses, so they need far fewer splits.

**Interpretability.** Per class, the features with the largest total gain are "what late fusion misses". Expected on prad: ERG, ETV1, ETV4. The chosen M per set says how much the dense model leaves on the table.
Reported only, not a gate at stage 1.

**Cost.** 61 XGBoost fits per fold (20 settings x 3 inner folds + refit), CPU. About 5 to 10 min per fold with 4 threads [estimate]. Stage 1 (27 folds) about 3 to 5 CPU-h; stage 2 (63 more folds) about 10 CPU-h.

**Novelty risk.** Boosting from an offset is known (mboost offsets, CoxBoost with mandatory covariates, priority-Lasso offsets, XGBoost `base_margin`). Prior review 02 (C6) proposed linear sequential offsets.
New here: trees on a cross-fitted stacked multi-omic anchor for subtype calls, and the "what late fusion misses" reading. A reviewer may call it two-stage stacking. Not checked by a literature search in this session.

### Q. QAGG: Q-aggregation with a late fusion prior

**Core math.** Tempered OOF probabilities P_e (temperature per expert by OOF log-loss, as P3). Class-balanced Brier loss L(P) = mean_i v_i ||P_i - onehot(y_i)||^2, v_i = 1 / (K n_{y_i}) scaled to mean 1.
Weights w on the simplex minimise
Q(w) = (1 - nu) L(sum_e w_e P_e) + nu sum_e w_e L(P_e) + (beta / n) KL(w || pi).
nu = 1/2, beta = 2, pi_LE = 1/2, pi_e = 1/18 for the other nine. All three are fixed now, from theory, and never tuned on test.
nu = 0 is convex aggregation (P3-like). nu = 1 is exponential weights (selection with a prior). Q is convex in w.

**Why it should help.** Theory (Rigollet 2012; Dai, Rigollet and Zhang 2012; Lecué and Rigollet 2014) shows that with nu = 1/2 the result satisfies
loss <= min_e [ loss(e) + c * beta * log(1 / pi_e) / n ] with leading constant 1, the best possible rate for "do as well as the best expert".
Convex aggregation (P3) only reaches the slower sqrt(log M / n) rate for this goal, which is why P3 trails the best expert on prad, hnsc and kipan.
Plain selection (P6) has no protection against noise, which is why it dropped on stad. The KL prior turns "stay with LE unless the evidence is strong" into a threshold that grows like 1/n,
instead of the hand-made one-standard-error rule. Against P4-X: P4 has no anchor (rosmap -0.014) and is a greedy, bootstrapped approximation; Q is an exact convex solve with an anchor.

**Interpretability.** Per set and fold, the weights say which model family the cohort needs (sparse for prad, stacked for hnsc, kernel for kipan, deep for brca), with an evidence bar tied to n.

**Cost.** Seconds per fold. Under 0.2 CPU-h for both stages.

**Novelty risk.** The theory is known. Its use for multi-omic subtyping was not found by prior reviews (not searched again here). It is still a combiner; reviewers will call it an ensemble.

### E. EBSEL: empirical Bayes selection across cohorts

**Core math.** Candidates c: the 10 experts, P1 (equal over 10), P3-X and P4-X. For blends, OOF probabilities are nested: weights fit on the OOF rows of 4 parts, applied to the 5th (by `cv_part`).
Per cohort, fold and candidate: g = OOF macro-F1(c) - OOF macro-F1(LE); s = SD of g over 500 paired bootstrap draws of the OOF rows; t = test macro-F1(c) - test macro-F1(LE) (bag).
For a target cohort, the prior for each candidate comes only from the **other 8 old cancer cohorts** (leave one cohort out):
mu_c = mean of the cohort-mean test gaps; tau_c^2 = max(variance of cohort-mean test gaps - mean sampling variance of those means, 1e-5); b_c = mean of (OOF gap - test gap) (the OOF optimism).
Posterior mean of the true gap in the target fold: theta_c = mu_c + tau_c^2 / (tau_c^2 + s^2) * (g - b_c - mu_c). theta_LE = 0.
Choice: the candidate with the largest theta; LE if no theta is above 0. Prediction: that candidate's bag test probabilities.

**Why it should help.** P6 failed because OOF gaps are noisy at n 200 (stad, coadread drops). P3 fails when the true gap is large (prad).
The posterior mean shrinks a small, noisy OOF gap to the cross-cohort mean (often about 0), but lets a large gap through (prad: ENET OOF gap near +0.1).
It also removes each candidate's OOF optimism b_c, which is real here (LE and SVM are tuned on the same rows, MM and CMGL are not; PLAN_v206 section on OOF bias).
This is Robbins and Efron style empirical Bayes; the forecast combination puzzle says exactly this kind of shrinkage is what makes estimated choices pay.

**Interpretability.** A posterior probability that each candidate beats late fusion in this cohort. This answers the paper's practical question "when should a lab leave late fusion".
The fitted shrinkage factors tau^2 / (tau^2 + s^2) show how much OOF evidence is worth at a given n.

**Cost.** Nested blend OOF is the slow part (P4 inside 5 parts). About 1 min per fold, 90 old folds, about 1.5 CPU-h once. Decisions take seconds.

**Novelty risk.** Meta-learning for algorithm selection is known (warm starts in AutoML, Brazdil and others). Empirical Bayes shrinkage of CV gaps across datasets is less common. Moderate.
Disclosure needed: the prior uses test-fold results of other old cohorts. That is fair for any new cohort, but on the old sets it must be leave-one-cohort-out.

### I. IFF: information filter over a per-omic sensor array

**Core math.** Sensors s = omic x family: {mRNA, meth, miRNA} x {tuned L2 logistic, tuned elastic net logistic}, each cross-fitted with the same `cv_part`.
Per class k: z_sk = centred log-probability of class k from sensor s. Signal d_k = mean(z_k | y = k) - mean(z_k | y != k); noise Sigma_k = pooled within-group covariance (Ledoit-Wolf shrunk).
Fusion weights w_k = argmin_{w >= 0} w' Sigma_k w - 2 w' d_k (the information-filter weight Sigma^-1 d, kept non-negative so that correlated sensors are not double counted, the aim of covariance intersection).
Score s_ik = w_k' z_ik, then a small balanced multinomial logistic (C = 1) on the K scores.
A cheap form (I-a) uses the 10 cache experts as sensors and needs no new fits.

**Why it may help.** Per-class sensor weights: methylation counts for MSI only (ucec), mRNA for all hnsc classes (M2), and the per-omic **sparse** mRNA head carries the fusion genes (M1). LST has per-class weights but only dense heads, which is its prad failure.

**Interpretability.** Per class, the share of fused Fisher information from each omic (w_k' Sigma_k w_k split by omic). Same reading as PaD's omic share, but model-agnostic.

**Cost.** I-a: minutes. Full form: a new per-omic cache (6 heads x 5 parts x 90 folds), about 15 to 30 CPU-h [estimate].

**Novelty risk.** High. Bates and Granger combination, log opinion pools, LDA stackers and prior review 02 (C1) cover most of it.

### K. NTK-MKL: per-omic kernels from infinitely wide networks, weighted by alignment

**Core math.** Per omic, on ANOVA top-k standardised features: linear kernel, ReLU NTK of depth L (Arora et al. 2019 recursion:
lambda = Sigma(x,x') / sqrt(Sigma(x,x) Sigma(x',x')); Sigma_new = sqrt(Sigma(x,x) Sigma(x',x')) (lambda (pi - arccos lambda) + sqrt(1 - lambda^2)) / pi; Sigmadot = (pi - arccos lambda) / pi; Theta_new = Theta Sigmadot + Sigma_new),
and an outlier kernel on mRNA hinge features max(0, z - q90) and max(0, q10 - z) (training quantiles).
Kernel weights mu >= 0 by centred kernel-target alignment (ALIGNF, Cortes, Mohri and Rostamizadeh 2012) with a class-balanced one-hot target. Classifier: kernel ridge on balanced one-hot targets, softmax with a temperature fit on inner OOF.

**Why it may help.** M4: the deep models' gain on brca should be reachable by their infinite-width kernel, with no epoch choice, which also ties to the inflation finding. M3: non-linear kernels (kipan). M2: alignment gives the mRNA kernels the weight. M1: only through the outlier kernel, which is the weak point.

**Interpretability.** Kernel weights per omic and type (how much each omic and how much non-linearity). Weak at the gene level.

**Cost.** n <= 900, kernels are cheap. About 3 to 5 CPU-h per stage [estimate].

**Novelty risk.** High to moderate. MKL for multi-omics has a long history; NTK on small tables exists (Arora et al. 2020). Prior review 03 ranked it 5th with low chance.

### C. CWS: class-wise model choice (one-vs-rest code)

**Core math (cheap form on the cache).** For each class k, choose expert e_k = argmin_e balanced Brier_k(e) on OOF rows, with a one-standard-error rule toward LE (paired SE over rows).
p_ik = P_{e_k}(i, k) / sum_j P_{e_j}(i, j) (tempered). Raw form, only if the cheap form shows class-wise differences: per-class binary models with family chosen by inner CV, decoded by loss-based decoding (Allwein, Schapire and Singer 2000).

**Why it may help.** In one cohort the classes differ in signal type: prad fusion classes are single genes, "other" is a program. Macro-F1 weighs rare classes equally, so the right family per class matters.

**Interpretability.** Which model family suits which class (for example ENET for ETV4, LST for "other").

**Cost.** Cheap form: minutes. Raw form: about 10 CPU-h.

**Novelty risk.** High (ECOC, class-wise selection are old). Per-class choice is noisy for small classes.

---

## 4. The shared screen

### 4.1 Fixed for every idea
- Sets: the 9 decision sets. rosmap is run and reported, never used in a rule.
- Outer folds: `BD.folds` (shared 5 x 5, seed 2026). Stage 1 = folds 0, 1, 2. Stage 2 = folds 0 to 9 (survivors only).
- Everything learned is fit on the outer training rows only. Test labels are read only to score.
- Tuning budget for ideas with free settings (A, K, I-full, C-raw): 20 random settings (`ParameterSampler`, `random_state=2026`), inner `StratifiedKFold(3, shuffle=True, random_state=2026 + fold)`, scored by macro-F1. Same as `run_simple_baselines_v193`.
- Combiner ideas (Q, E, I-a, C-cheap): no free settings. Constants are fixed in this plan.
- Test predictions from the cache are bagged (`te_bag_*`), as in FREEZE_v208. Full (`te_full_*`) results are logged as a sensitivity row only.
- Metric: macro-F1 on the outer test rows, mean over the stage's folds.
- Each idea has **one primary row**. Only the primary row is judged. Other rows are logged and cannot be promoted without a new written round.
- CPU only on Deepmed2. At most 4 worker processes in total for v211 (PaD S2 also runs), started with `nice -n 10`. Never stop or pause other jobs. If a GPU is ever needed, run the `gpu-queue-pick` skill first.

### 4.2 What is reused (no refit)
- `artifacts/bench_v208/cache/<set>/fold<fi>.npz`: keys `oof_<e>`, `te_bag_<e>`, `te_full_<e>` for the 10 experts, `tr`, `te`, `y_tr`, `y_te`, `cv_part`, `info`. Feeds Q, E, I-a, C-cheap entirely, and the anchor of A.
- `artifacts/bench_v193/simple/<set>/folds.csv` and `pred_fold<fi>.csv` (LE, LST, L2C, ENET, SVM, XGB), `artifacts/bench_v193/deep/<m>/<set>/folds.csv` (MM, CMGL, TabPFN-Wide and MOGONET where they exist),
  `artifacts/bench_v204/mrna_only_lr/<set>/folds.csv` and `prob_fold<fi>.npy`: reference rows only.
- `scripts/combiners_v208.py` (`run_set`, `nb_t`, `holm`) and `scripts/combiners_v206.py` (`fit_T`, `temper`, `p3_weights`, `p4_weights`, `F1`): reference combiner rows and helpers.
- `scripts/bench_data_v193.py` (`load`, `folds`, `prefilter`) and `scripts/run_simple_baselines_v193.py` (`selector`): data and feature selection for A and K.

### 4.3 Reference rows and regret (computed once, before any idea runs, then frozen)
- **B1(set)** = best stored single row on the same folds: late_equal, late_stack, l2_concat, enet_concat, svm_rbf, xgboost, mmdynamics, cmgl, mrna_only_lr, plus tabpfnwide and mogonet where they exist (brca, kipan, lgg).
- **B2(set)** = best of B1 and every row we already have from the cache: P1, S1, S3, P2-X, P3-X, P4-X, P6-X, P7-X, P6-6, and each expert bag and full.
- gain = idea minus stored late_equal. regret1 = B1 minus idea. regret2 = B2 minus idea. "Win against LE" = gain > +0.005.
- The reference script writes these for folds 0-2 and 0-9 and records the file hash in the ledger before any idea starts.

### 4.4 Stage 1 advance rules (folds 0 to 2; all must hold)

Single-model ideas (A, K, I-full, C-raw):
- S1 safety: gain >= -0.025 on every set and >= -0.010 on at least 7 of 9.
- S2 near-best: mean regret1 <= 0.015 and max regret1 <= 0.035 (LST on these folds: 0.021 and 0.041).
- S3 the idea's own mechanism check (4.6).

Combiner ideas (Q, E, I-a, C-cheap):
- C1 safety: gain >= -0.010 on every set.
- C2 near-best: mean regret1 <= 0.012 and max regret1 <= 0.030.
- C3 not worse than the incumbent: mean regret1 <= (P4-X mean regret1 on folds 0-2) + 0.005. (3 folds cannot see smaller gaps.)
- C4 the idea's own mechanism check (4.6).

### 4.5 Stage 2 gates (folds 0 to 9; survivors only; applied once)
- G1 safety: gain >= -0.010 on at least 8 of 9 sets and >= -0.020 on every set; no set significantly worse than LE (corrected resampled t-test, test/train ratio 1/4, one-sided, Holm over 9, alpha 0.05).
  Combiners additionally: gain >= -0.005 on every set (the P3-X level).
- G2 near-best. Single models: mean regret1 <= 0.010 and max regret1 <= 0.030 (LST 0.016 and 0.054). Combiners: mean regret1 <= P4-X's and max regret1 <= P4-X's + 0.005.
- G3 better than all others (the user's goal): the idea has the highest 9-set mean macro-F1 of every row in B2; mean regret2 <= 0.002; wins against LE on at least 5 of 9 sets;
  one-sided Wilcoxon signed-rank test of the 9 gains p < 0.05.
- Outcomes. G1 + G2 + G3: write a FREEZE_v211 for that idea and ask the user about the clean test (section 8). G1 + G2 only: single model = "best single model" (round 2 adds it as an expert, section 9);
  combiner = "safe near-best combiner", reported, no headline. G1 fails: kill.

### 4.6 Kill rules per idea (pre-registered)

| Idea | Kill at stage 1 if any holds | Kill at stage 2 if any holds |
|---|---|---|
| A ARB (primary ARB-LST) | prad gain over its own anchor (the M = 0 row, i.e. LST bag) < +0.010 (the outlier-gene reason is false); any set below its anchor by more than 0.015 (trees add noise despite M = 0); M = 0 chosen in at least 80 percent of all folds (it is just LST); S1 or S2 fails | G1 or G2 fails; prad gain over anchor < +0.020 on 10 folds |
| Q QAGG | max regret1 not below P3-X's by at least 0.005 (it was meant to track the best expert where P3 cannot); any set gain < -0.010; a unit test fails | G1 or G2 fails |
| E EBSEL | mean regret1 not below P7-X's (the hand-made rule for the same question) by at least 0.003; any set gain < -0.015; median shrinkage factor tau^2 / (tau^2 + s^2) over candidates and folds < 0.1 (OOF evidence is worthless, it collapses to LE); dropping one more cohort from the prior changes the choice in more than 30 percent of folds | G1 or G2 fails |
| I IFF | I-a: mean regret1 not below P3-X's and LST's; full: prad gain over LST < +0.030 or hnsc below LST by more than 0.010 | G1 or G2 fails |
| K NTK-MKL | gain over LE < +0.020 on brca or on brca_tcga (its one target, M4); mean regret1 above LST's | G1 or G2 fails |
| C CWS | the per-class choice differs from the whole-model choice in fewer than 20 percent of (set, class, fold) cells (no class-wise signal); mean regret1 not below P6-X's | G1 or G2 fails |

Rules for reading: rules are applied by the eval script exactly as written; ties are not wins; no rule is changed after any stage-1 row of that idea is read.
A pass on the old sets is a go to the next step, not a result for the paper: these sets were all read during design.

---

## 5. Ranking by expected value per compute hour

P(pass) is my guess of passing stage 2 G1 and G2. Value: 1 = a combiner that ties the incumbent, 2 = a combiner with a clear reason and new reading, 3 = a single new model with a biological reading. EV = P x value.

| Rank | Idea | P(pass) | Value | EV | CPU-h (stage 1 + 2) | EV per CPU-h |
|---|---|---|---|---|---|---|
| 1 | Q QAGG | 0.25 | 2 | 0.50 | 0.2 | 2.5 |
| 2 | E EBSEL | 0.20 | 2.5 | 0.50 | 2 | 0.25 |
| 3 | C CWS (cheap) | 0.08 | 1 | 0.08 | 0.3 | 0.27 |
| 4 | I IFF (I-a cheap) | 0.08 | 1 | 0.08 | 0.3 | 0.27 |
| 5 | A ARB | 0.30 | 3 | 0.90 | 14 | 0.064 |
| 6 | K NTK-MKL | 0.12 | 2.5 | 0.30 | 10 | 0.030 |
| 7 | I IFF (full) | 0.12 | 2 | 0.24 | 30 | 0.008 |

**Screen first, in parallel: A (ARB), Q (QAGG), E (EBSEL).**
Why not strictly by EV per hour: for the minute-cost ideas, compute is not the limit. The limit is how many ideas we judge on the same 9 used sets before a pass means little.
So round 1 takes the two cheap ideas with the highest EV (Q, E) and the idea with the highest absolute EV, which is also the only single new model (A), since the user asked for a method and not one more ensemble.
C, I-a and K wait for round 2 (section 9).

---

## 6. Implementation specs (round 1)

### 6.0 Hard rules for every v211 script
1. A guard at the top of `main()`: `assert not any(a.lower().startswith('f_') for a in sys.argv)`, and `guard(d)` for every set name (raises unless `d` is in the explicit old list). No flag can turn it off.
2. Never `ls`, `os.listdir`, `glob` or `os.walk` a folder whose children are set names (`artifacts/bench_v208/cache/`, `artifacts/bench_v193/simple/`, `artifacts/bench_v193/deep/<m>/`, `artifacts/bench_v204/mrna_only_lr/`, `data/raw/bench_v192/sets/`).
   Build every path from the explicit list. This matters most for EBSEL, whose prior must read only the 9 old cohorts.
3. Never read `artifacts/bench_v204/mrna_only_lr/summary.csv`, `artifacts/bench_v208/F_result.json` or any `*F*` result file: they may hold F rows. Read only `<set>/folds.csv` and per-fold files for old sets.
4. Do not touch the running F chains (tmux `f208_g0`, `f208_g1`) or PaD sessions.
5. Every run resumes: skip a fold whose `row_fold<fi>.csv` exists. Write per fold as soon as it is done.
6. Add the ledger rows (section 7) before launch.

### 6.1 `scripts/screen_common_v211.py` (shared)
- `ROOT`, `SETS9 = ['brca','brca_tcga','lgg','kipan','ucec','stad','coadread','prad','hnsc']`, `REPORT = ['rosmap']`, `ALL = SETS9 + REPORT`, `EXP10 = combiners_v208.EXP10`, `SEED = 2026`.
- `guard(d)`: `assert isinstance(d, str) and not d.lower().startswith('f_') and d in ALL`.
- `load_cache(d, fi)`: guard, then `np.load(f'{ROOT}/artifacts/bench_v208/cache/{d}/fold{fi}.npz')` into a dict (drop `info`).
- `check_align(d, fi, z)`: `blocks, ystr, _ = BD.load(d)`; `y = LabelEncoder().fit_transform(ystr)`; `tr, te = BD.folds(d, ystr)[fi]`; assert `z['tr']==tr`, `z['te']==te`, `z['y_tr']==y[tr]`, `z['y_te']==y[te]`. Returns `blocks, y, tr, te`.
- `stored_rows(d, folds)`: long table (set, fold, row, f1) from the explicit files in 4.2 (method names as stored).
- `F1(y, p)`, `bal_weights(y, K)`, `softmax`, `write_rows(idea, d, fi, rows)` to `artifacts/bench_v211/<idea>/<d>/row_fold<fi>.csv` (columns: dataset, fold, row, primary (bool), f1_macro, acc, plus idea columns).

### 6.2 `scripts/screen_refs_v211.py` (run first, once)
- For d in ALL, folds 0-9: `stored_rows`, and the cache rows from `combiners_v208.run_set(d, EXP10)` (P0, P1, S1, S3, P2-X, P3-X, P4-X, P6-X, P7-X, P6-6, each expert bag and full).
- Write `artifacts/bench_v211/refs/refs_long.csv` and `refs_summary.json`: for stage "0-2" and "0-9", per set B1, B1 row, B2, B2 row, LE; per row mean and max regret1 and regret2 over SETS9.
- Print the stage 1 table. Record `sha256sum refs_long.csv` in the ledger. Cost: about 0.3 CPU-h (P2-X searches 1,023 subsets per fold).
- Check: the P3-X and P4-X 0-9 values must match `stage0_choose_10sets.log` to 0.001. Stop if not.

### 6.3 `scripts/screen_eval_v211.py --idea {arb,qagg,ebsel,...} --stage {1,2}`
- Reads `artifacts/bench_v211/<idea>/<d>/row_fold<fi>.csv` for d in ALL (explicit paths), keeps the primary row, joins `refs_long.csv`.
- Applies 4.4 or 4.5 and the idea's line of 4.6, with thresholds in one dict at the top that copies this plan (write the plan's git commit hash in the dict).
- Writes `artifacts/bench_v211/<idea>/decision_stage<k>.json` (every number, every rule true or false, final PASS or KILL with the reason) and a table `decision_stage<k>.md`. rosmap appears in the table, marked "report only".

### 6.4 A: `scripts/arb_v211.py`
CLI: `--sets ... --folds 0 1 2 --anchor LST --threads 4`. Primary row name `ARB-LST`. `--anchor LE` gives the logged row `ARB-LE` (stage 2 only, if A passes stage 1).
Per set d and fold fi:
1. `blocks, y, tr, te = check_align(d, fi, z)`; `pf = BD.prefilter(blocks, tr)`; `widths = {o: pf[o].shape[1]}`; `X = np.hstack(...)`; K classes.
2. Anchor: `O = log(clip(z['oof_'+anchor], 1e-6, 1))` for training rows, `Ot = log(clip(z['te_bag_'+anchor], 1e-6, 1))` for test rows; subtract each row's mean.
   For K = 2 use the binary objective with margin `O[:,1] - O[:,0]`.
3. Settings: setting 0 is `{'M': 0}` (anchor only). Settings 1 to 19 from `ParameterSampler(SPACE, n_iter=19, random_state=2026)`:
   `SPACE = {k: [500, 1000, 2000], M: [25, 50, 100, 200, 400], max_depth: [1, 2, 3], learning_rate: loguniform(0.01, 0.1), subsample: uniform(0.6, 0.4), colsample_bytree: uniform(0.2, 0.6), min_child_weight: [1, 3, 5], reg_lambda: [1, 10]}`.
4. Inner CV by hand (sklearn search cannot pass `base_margin` to scoring): `StratifiedKFold(3, shuffle=True, random_state=2026 + fi)` on the training rows. For each setting and split:
   M = 0: `p = softmax(O[va])`. Else `sel = selector(widths, k).fit(X[tr][a], y[tr][a])`; `XGBClassifier(n_estimators=M, ..., tree_method='hist', n_jobs=threads, random_state=2026)`;
   `fit(sel.transform(X[tr][a]), y[tr][a], base_margin=O[a])`; `p = predict_proba(sel.transform(X[tr][b]), base_margin=O[b])`. Score macro-F1. Pick the best mean; ties go to the smaller M, then the lower index.
5. Refit the chosen setting on all training rows, predict test with `base_margin=Ot`. Rows: `ARB-LST` (primary), `ANCHOR-bag` (M = 0 on test, must equal the F1 of `te_bag_LST`: unit test).
6. Save `pred_fold<fi>.npz` (p_te, te, y_te), `diag_fold<fi>.json` (chosen setting, inner F1 of all 20 settings), `imp_fold<fi>.csv` (top 30 features per class by total gain; class of a tree = tree index mod K; names from `<omic>_cols` in the set npz, column index for brca and rosmap).
7. Unit tests (`--selftest`, run before stage 1): (a) M = 0 row equals the anchor F1; (b) shuffled training labels on ucec fold 0 give near-chance macro-F1; (c) the inner split and the 20 settings are identical across two runs.
Outputs: `artifacts/bench_v211/arb/<set>/`. tmux `mosaic_v211_arb`, 2 workers x 4 threads (xargs over set names from the explicit list).

### 6.5 Q: `scripts/qagg_v211.py`
CLI: `--sets ... --folds 0 1 2`. Primary row `QAGG`.
Per set and fold: `O` = stack of `oof_<e>` over EXP10 (fixed order), `Tt` = stack of `te_bag_<e>`. `T_e = C6.fit_T(O_e, y)`; temper both.
Balanced Brier as in 3.Q. Solve min Q(w) over the simplex with nu = 0.5, beta = 2.0, pi_LE = 0.5, pi_other = 0.5 / 9:
exponentiated gradient with backtracking line search, start at pi, stop when the objective changes by < 1e-12 or after 20,000 steps; also solve with SLSQP and keep the lower objective (they must agree to 1e-6, else log a warning).
Test: `p = sum_e w_e * temper(Tt_e, T_e)`, argmax.
Logged rows (not judged): `QAGG-logloss`, `QAGG-b0.5`, `QAGG-b1`, `QAGG-b4`, `QAGG-nu0`, `QAGG-nu1`, `QAGG-piLE0.8`, `QAGG-full` (te_full).
Save weights `w_fold<fi>.json`. Unit tests (`--selftest`): (a) nu = 0, beta = 0 gives the plain simplex Brier minimum (compare with SLSQP); (b) beta = 1e6 gives w within 1e-3 of pi;
(c) finite-difference gradient check; (d) a synthetic case with one clearly best expert and n = 2,000 puts weight > 0.9 on it.
Outputs: `artifacts/bench_v211/qagg/<set>/`. tmux `mosaic_v211_comb` (one process).

### 6.6 E: `scripts/ebsel_v211.py`
Step 1, `--build-meta --sets <SETS9> --folds 0..9` (once, about 1.5 CPU-h): for each old cohort, fold and candidate
(10 experts, P1, P3-X, P4-X; blends nested by `cv_part` using `C6.p3_weights` and `C6.p4_weights` exactly as in `combiners_v208`) write one row to `artifacts/bench_v211/ebsel/meta_pairs.csv`:
set, fold, candidate, g, s (500 paired bootstrap draws, seed 2026 + fold), t (bag). The set list is the explicit SETS9; rosmap is written to a separate file `meta_pairs_rosmap.csv` and never enters a prior.
Step 2, `--decide --sets ... --folds 0 1 2`: for target set d, build the prior from the rows of the other 8 sets only (all their folds 0-9), formulas of 3.E. Choose per fold; score the chosen candidate's bag test prediction.
Primary row `EBSEL`. Logged rows: `EBSEL-ra` (choose by theta - posterior SD, posterior SD = sqrt(tau^2 s^2 / (tau^2 + s^2))), `EBSEL-reg` (t = alpha + beta g by weighted least squares across other cohorts, beta clipped to [0, 1]).
Step 3, `--stability`: repeat step 2 eight times, each time also dropping one more cohort from the prior; record the share of (fold, dropped cohort) with a changed choice.
Save `choice_fold<fi>.json` (theta, shrinkage factor and choice per candidate). Unit tests: (a) with tau^2 = 0 the choice is the candidate with the largest mu, or LE if all mu <= 0; (b) with s = 0 and b = 0, theta equals g;
(c) a code check that the prior for set d never reads rows of d.
Outputs: `artifacts/bench_v211/ebsel/<set>/`. Same tmux as Q.

### 6.7 Order and cost of round 1
1. `screen_refs_v211.py` (0.3 CPU-h). 2. Self-tests of A, Q, E. 3. In parallel: A stage 1 (about 3 to 5 CPU-h, 2 workers), Q stage 1 (minutes), E step 1 then stage 1 (about 1.5 CPU-h).
4. `screen_eval_v211.py --stage 1` for each. 5. Survivors only: stage 2, then `--stage 2`. 6. Write `docs/SCREEN_RESULT_v211.md` with both stage tables and every kill reason.
Total round 1: about 6 to 8 CPU-h for stage 1 and about 12 CPU-h more if A survives [estimates; Deepmed2 load was about 44 on 20 cores at planning time, so wall time may double].

---

## 7. Ledger rows to add before launch (`docs/EXPERIMENT_LEDGER.md`, new v211 block)

| E | What | Status |
|---|---|---|
| E01 | Reference rows and B1/B2 tables, folds 0-2 and 0-9, 10 old sets (`screen_refs_v211.py`); record sha256 | planned |
| E02 | Self-tests for ARB, QAGG, EBSEL | planned |
| E03 | ARB-LST stage 1, 10 old sets, folds 0-2 | planned |
| E04 | QAGG stage 1, 10 old sets, folds 0-2 | planned |
| E05 | EBSEL meta pairs (9 old cancer sets, folds 0-9) and stage 1 decisions, folds 0-2 | planned |
| E06 | Stage 1 decisions for E03 to E05 (`screen_eval_v211.py`) | planned |
| E07 | Stage 2 (folds 0-9) for survivors only | planned |

---

## 8. Clean test (decision for the user)

The old 10 sets were read during design, so no v211 number on them is a paper result. Any idea that passes G1 to G3 needs a clean test, chosen by the user:
an external cohort (CPTAC-3 UCEC; GSE39582 for mRNA-only experts, see `docs/EXTERNAL_AND_METHODS_v207.md`), or a new fresh set built from the task bank under a new freeze.
The F sets can only test a v211 idea if a FREEZE_v211 is committed before the F score is read. This plan does not know the F state and must not find out by opening any F file; ask the user.

---

## 9. Round 2 (only after round 1 is written up)
- If A passes G1 + G2: add ARB-LST as the 11th expert to the cache (same cross-fit) and rerun the passing combiner; this is the route to G3 "better than all others".
- Add a cross-fitted mRNA-only LR expert (cheap). It is the hindsight best on hnsc and coadread and is missing from the library. Treat as a library change, with P3-X and P4-X recomputed on the same library as references.
- If PaD passes its gates: try ARB with the PaD anchor (PaD plus trees).
- C (cheap), I-a and K, each with its section 4.6 kill rule, written into a v211 round-2 addendum before running.

---

## 10. Honest assessment
- On the old 9 sets the combiners are already within about 0.005 of the hindsight best on average (P4-X). A new combiner can win by at most a few thousandths there.
  Its real value is safety on new cohorts plus a reason (theory for Q, a cross-cohort prior for E). Reviewers will still call Q and E ensembles.
- The best chance of a new **single** model that is near-best everywhere is A. Likely outcome: it fixes prad and kipan, ties on hnsc, and still trails the deep models on brca by about 0.02 to 0.03.
  That would make it the best single row (mean regret near 0.010 against LST's 0.016) but not "better than all".
- "Better than every other method on every cohort" is unlikely from any idea here. A realistic win is "first on the 9-set mean, smallest worst case, never much below late fusion, with a reading of why".
- The screen is cheap (under one CPU-day for round 1) and each kill is informative for the benchmark paper.

---

## 11. Run notes (2026-11-04, added before ARB stage 1; no setting or rule changed)
- Machine load was 30 to 60 on 20 cores. One XGBoost fit (400 trees, depth 1, 4 classes, 318 x 4743) took 83 s on 1 thread, about 15 times the plan estimate. At 4 threads per worker the threads fight for cores.
- So ARB runs as 3 workers x 1 thread plus the self-test as the 4th process, not 2 workers x 4 threads. The number of processes stays at most 4. Results do not depend on the thread count.
- The ARB self-test runs at the same time as the first ARB folds (not before). If it fails, all ARB rows are discarded.
- QAGG stage 1 ran before the reference file was frozen. It reads no reference file and has no free setting, so the reference rows could not change it.
- QAGG and EBSEL stage 1 are KILL by the written rules (see SCREEN_RESULT_v211.md).
