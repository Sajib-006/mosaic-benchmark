# v210: an interpretable statistical method (plan, 2026-11-04)

Planner only. No model was fit. No f_* (F) file, fold, score or log was opened.
Numbers in section 1 were read on 2026-11-04 from stored old-set files only (read-only):
`artifacts/bench_v193/simple/<set>/folds.csv` (folds 0 to 9, mean macro-F1) and `artifacts/bench_v204/mrna_only_lr/summary.csv`.
The ten old sets are brca, brca_tcga, rosmap, lgg, kipan (dev) and ucec, stad, coadread, prad, hnsc (sealed, already read once).

New brief from the user: the method does not need to be ML or deep learning. It can be statistical, mathematical or a hybrid.
It must really work on biology, carry its own biological reading, and be strong enough for a high-impact methods paper.

---

## 1. What the old ten sets tell us (the target for any new method)

Mean macro-F1, folds 0 to 9. Regret = best of the seven rows minus the row (hindsight, so biased up a little).

| Set (label) | LE late_equal | LST late_stack | ENET enet_concat | L2C l2_concat | SVM | XGB | mRNA-only LR | LE regret |
|---|---|---|---|---|---|---|---|---|
| brca (PAM50, MOGONET release) | 0.749 | 0.767 | 0.742 | 0.759 | 0.748 | 0.675 | 0.767 | 0.018 |
| brca_tcga (PAM50) | 0.848 | 0.851 | 0.835 | 0.845 | 0.847 | 0.845 | 0.860 | 0.012 |
| rosmap (Alzheimer's) | 0.817 | 0.823 | 0.777 | 0.789 | 0.776 | 0.727 | 0.753 | 0.006 |
| lgg (grade) | 0.708 | 0.713 | 0.709 | 0.695 | 0.719 | 0.721 | 0.693 | 0.013 |
| kipan (histology) | 0.948 | 0.970 | 0.973 | 0.967 | 0.977 | 0.976 | 0.943 | 0.029 |
| ucec (genomic) | 0.808 | 0.797 | 0.804 | 0.795 | 0.798 | 0.769 | 0.783 | 0.000 |
| stad (genomic) | 0.878 | 0.872 | 0.869 | 0.877 | 0.859 | 0.848 | 0.864 | 0.000 |
| coadread (genomic) | 0.835 | 0.832 | 0.820 | 0.832 | 0.804 | 0.816 | 0.837 | 0.002 |
| prad (ERG/ETV1/ETV4/SPOP/other) | 0.829 | 0.879 | **0.933** | 0.769 | 0.725 | 0.927 | 0.874 | **0.104** |
| hnsc (expression subtype) | 0.846 | 0.902 | 0.846 | 0.870 | 0.843 | 0.842 | **0.909** | **0.063** |

Mean and max regret per row: LE 0.025 / 0.104; LST 0.011 / 0.054; ENET 0.021 / 0.063; mRNA-only 0.023 / 0.070. No row is near-best everywhere.

Two ways late fusion fails, read from the table and the biology of the labels:
1. **Signal in a few outlier genes (PRAD).** The PRAD classes are set by gene fusions (ERG, ETV1, ETV4) and SPOP mutation. A fusion makes one gene very highly
   expressed in that tumour and not in others. Sparse models (ENET 0.933) and threshold models (XGB 0.927) catch it. Dense L2 over all features (L2C 0.769) and equal
   averaging with weak methylation and miRNA heads (LE 0.829) wash it out.
2. **Label made from one omic (HNSC).** The HNSC label is an mRNA cluster, so the mRNA head carries almost everything (mRNA-only 0.909). Equal averaging adds noise
   from the other two heads (LE 0.846). Learned omic weights (LST 0.902) fix it. The signal is dense (a whole expression program), so pure sparsity fails (ENET 0.846).

So a method that is near-best everywhere must (a) learn how much each omic counts, per class, and (b) handle both dense programs and single-gene outliers.
Where other omics help (rosmap, ucec, stad, lgg: LE beats mRNA-only by 0.014 to 0.064), it must keep that help.
Biology suggests where that help comes from: MSI in UCEC, STAD and COADREAD is mostly MLH1 promoter methylation that silences MLH1; EBV gastric tumours carry
extreme CpG island methylation (CIMP). A model that ties each CpG to the gene it controls can show this directly.

Data facts that make a gene-level model cheap (checked on the server, read-only):
- mRNA columns are Entrez IDs (20,531). miRNA columns are mature names (743).
- The raw methylation files (`data/raw/bench_v192/meth/<cancer>_hm450.txt`) carry, for each probe, the gene symbol (NAME), the region (DESCRIPTION: TSS1500, TSS200,
  5'UTR, 1stExon, Body, 3'UTR) and the transcript. So the CpG-to-gene map is already in hand. Build it from an old cancer's file (coadread or prad), never from an F cancer file.
- brca and rosmap use the MOGONET release: 1,000 mRNA genes (symbol|Entrez), 1,000 gene-level methylation features (symbols), 503 miRNA. Gene blocks there come from name matching.
- Needed downloads (public, small): NCBI `Homo_sapiens.gene_info` (Entrez to symbol), MSigDB Hallmark gene sets (Entrez version), and for one sensitivity arm miRTarBase strong-evidence targets.
- Server Python has scikit-learn 1.7.2, scipy 1.15.3 and POT. It has no torch, numpyro or group-lasso package in system python3. R is installed.

---

## 2. Candidate methods

### Candidate A. Programs-and-Drivers model (PaD): a gene-anchored, penalized multinomial model

**Core.** Each gene g gets one block of features built from all omics that touch it:
x_ig = [ e_ig (expression), h+_ig = max(0, e_ig - q95_g), h-_ig = max(0, q05_g - e_ig) (outlier hinges, COPA-style), p_ig (promoter methylation of the gene's
coupled CpGs), b_ig (gene-body methylation) ].
Quantiles q05 and q95 and all scaling come from the training rows only. "Coupled CpGs" are the promoter CpGs (TSS1500, TSS200, 5'UTR, 1stExon) whose methylation
is negatively correlated with the gene's expression in the training rows (Spearman rho < -0.2, label-free). If none pass, p_ig is the mean of all promoter CpGs.
Each miRNA is its own small block [level, upper hinge].
Program scores s_iP: the mean z-scored expression of each Hallmark set (50), the mean promoter methylation of each set, and one global CIMP score
(mean methylation of promoter CpG-island probes over all genes).

Class scores: eta_ik = a_k + sum_P theta_kP s_iP + sum_g B_gk . x_ig, softmax over classes, balanced class weights (as all our logistic models).
Fit: minimise the weighted multinomial log-loss plus
lambda_P ||theta||^2 (dense ridge on programs) + lambda_G sum_g w_g ||B_g||_F (group lasso over genes, all classes and all omics of a gene together)
+ lambda_1 sum_j f_j |B_j| + lambda_2 ||B||^2 (lasso and ridge inside blocks), with f_j an omic penalty factor (expression 1; methylation and miRNA in {1, 2, 4}, as in IPF-LASSO).
The problem is convex. Solve by FISTA; the proximal step is elementwise soft-thresholding followed by group soft-thresholding (the standard sparse group lasso step).
Small lambda_G plus ridge gives a dense model (HNSC case); large lambda_G gives a few genes (PRAD case); inner CV picks which.

**What is interpretable and how it is checked.**
- Per class: which programs push it up or down (signed theta), which driver genes are selected, and inside each gene which omic carries the signal
  (for example MLH1: promoter methylation up, expression down, in the MSI class).
- Per class omic share: the share of the variance of eta_k that comes from expression, methylation, miRNA and program terms. This says when multi-omics helps and why.
- Validation (gold lists fixed in section 5.4 before any fit): recovery of PAM50 genes and estrogen and proliferation programs (BRCA), ERG, ETV1 and ETV4 for their fusion classes (PRAD),
  MLH1 silencing in MSI (UCEC, STAD, COADREAD), CIMP for EBV (STAD), hypoxia and CA9 for clear cell (KIPAN), EMT and xenobiotic programs for HNSC subtypes;
  cross-cohort agreement of the MSI signature; selection stability across folds; and a random control (random gene sets and random CpG-to-gene maps) to show the
  biology prior, not just sparsity, gives the reading. Interpretation is compared head to head with the coefficients of ENET, the strongest sparse baseline.

**Why it may beat tuned late fusion where LE is weak.** PRAD: the hinge and group lasso can pick ERG, ETV1, ETV4 as single-gene outliers, which is what ENET and XGB
exploit. HNSC: ridge on programs plus small lambda_G gives a dense mRNA model, and the omic penalty factors stop methylation and miRNA from adding noise, which is what
LST and mRNA-only exploit. Elsewhere the joint fit keeps methylation where it carries signal (MSI, EBV). One model can cover both failure modes because the
sparsity level and the omic weights are tuned per cohort.

**Pilot (old ten sets only, CPU).** Section 5. About 30 CPU-hours [estimate].

**Pass and kill (summary; full rules in 5.5).** Pass: never much worse than LE, clear gains on PRAD and HNSC, mean regret about equal to LST and max regret clearly below every single row,
at least 6 of 8 gold checks, and better gold recovery than ENET. Kill: if LE safety fails, or if gold checks fail, or if random gene sets give the same reading.

**Paper story.** A leak-free benchmark shows no tuned black box wins everywhere. A convex, gene-anchored model of programs and drivers comes close to the best method on every
cohort, and its coefficients read as known biology: fusion outliers in prostate, MLH1 silencing in MSI across three cancers, CIMP in EBV gastric tumours, estrogen and
proliferation programs in breast. The same model shows, per class, how much each omic adds, which explains the benchmark finding that multi-omics helps on some cohorts and not others.

**Risks.** Novelty is in the combination (gene-anchored blocks with label-free coupled CpGs, outlier hinges, programs plus drivers, per-class omic share), not in the solver.
Sparse group lasso, IPF-LASSO, COPA and MethylMix-style coupling all exist. The accuracy may tie ENET or LST rather than beat both.

### Candidate B. Bayesian PaD: hierarchical shrinkage with pathway and omic scales

**Core.** Same likelihood and gene blocks as A. Priors instead of penalties:
B_gk,j ~ Normal(0, tau^2 * lambda_g^2 * kappa_P(g)^2 * phi_o(j)^2), lambda_g half-Cauchy (horseshoe, gene level), kappa_P a pathway scale shared by member genes
(a gene in several pathways takes the largest), phi_o one scale per omic and cohort, tau global. Fit by variational inference (numpyro or a hand-written mean-field scheme)
on the 8,000-gene universe.

**Interpretable.** Posterior shrinkage factors per gene and per pathway (a pathway is "on" when kappa_P is large), credible intervals on per-class omic shares, and
probability statements such as "MLH1 promoter coefficient > 0 in MSI with posterior probability 0.99". Checked with the same gold lists as A plus a simulation check
that 90 percent credible intervals cover the truth about 90 percent of the time.

**Why it may help.** The horseshoe handles a few large signals (PRAD fusions) and many small ones (HNSC programs) in one prior, without picking a sparsity level by CV.
Pathway scales let strength flow between genes of the same program, which matters at n 270 to 400.

**Pilot.** prad, hnsc and ucec, folds 0 to 2, CPU. Needs numpyro (install with `PIP_CONFIG_FILE=/dev/null`) or an R route. Compare with A on the same folds.
**Kill.** VI takes over 1 hour per fold, or VI runs with different seeds disagree on the top 20 genes (Jaccard < 0.5), or mean macro-F1 is more than 0.01 below A.
**Story.** Same as A, with uncertainty on every biological statement. Best used as the second stage of A if A passes, not as a first bet.
**Risks.** Non-convex, slower, harder to reproduce; earlier factor and Bayesian runs in this project were noisy (MOFA run-to-run noise about 0.1 in v150).

### Candidate C. Regulatory latent factor model with cross-omic coupling priors

**Core.** A supervised factor model. Expression e_i = W_e z_i + noise; gene-level promoter methylation p_i = W_p z_i + noise with a coupling prior
W_p[g,:] ~ Normal(-gamma_g W_e[g,:], sigma^2) (a factor that raises methylation of a gene's promoter lowers its expression); miRNA r_i = W_r z_i + noise with a target prior
pulling W_e of target genes against W_r; loadings with pathway-annotated spike and slab (as in gene-set-annotated factor models).
Label: y_i ~ softmax(A z_i). Fit by EM. Test patients get z by the closed-form posterior mean given their omics (inductive), with a unit test that projecting the
training rows gives back their fitted factors (the v136 MOFA lesson).

**Interpretable.** Each factor is an annotated program that spans omics (for example a "MLH1 silencing" factor or an "EMT" factor), and class effects A show which factors define which class.
Checked by gold lists and by how often the coupling prior is supported in the data (fitted gamma_g > 0).

**Why it may help.** Shares strength across omics at small n and removes noise. HNSC-type labels made from expression clusters are factor-like.
**Why it may not.** PRAD fusion signals sit in single genes; factors smooth them away. Joint and factor methods lost 0.04 to 0.12 in the earlier cross-cohort runs (v136c, v150).
**Pilot.** prad, hnsc, ucec, folds 0 to 2. **Kill.** Mean below LE by more than 0.02, or PRAD below LE, or the projection unit test fails.
**Story.** "A coupled factor model finds cross-omic programs" is a familiar story; it is unlikely to be near-best on PRAD. Lower chance than A.

### Candidate D. Multi-omic shrunken centroids with class-wise conformal sets

**Core.** PAM-style nearest shrunken centroids at the gene level. For each gene g, class k and omic o, a standardised centroid gap d_gko. Combine per gene with signs fixed by
biology (promoter methylation counts with a minus sign, so silencing adds to low expression): D_gk = sum_o w_o s_o d_gko. Soft-threshold D by Delta (chosen by inner CV).
Diagonal discriminant scores give class probabilities. On top, Mondrian (class-wise) split conformal prediction on cross-fitted scores gives a prediction set per patient
with 90 percent coverage inside each class.

**Interpretable.** The surviving genes per class are the whole model, readable like PAM50 itself (PAM50 was built with this method). Patients with two-class sets are the uncertain ones;
check that they gather where biology expects (LumA versus LumB, Normal-like, PRAD "other").
**Why it may help.** Very few knobs, works at small n, gives calibrated per-patient uncertainty. It will not beat LE on accuracy where features are strongly correlated.
In v206 Stage A a shrunken centroid expert added no diversity.
**Pilot.** All ten old sets, folds 0 to 9, CPU minutes. **Kill.** Mean gain versus LE below -0.02.
**Story.** Too thin alone for a high-impact paper. The conformal part is worth keeping as an add-on to A (reported, not a gate).

### Ideas considered and dropped
- **Optimal transport.** Our omics are measured on the same patients, so there is nothing to align inside TCGA. OT fits the external transfer step (TCGA to CPTAC), not the classifier.
- **Pathway-structured neural nets (P-NET style).** The deep arm already lost to tuned late fusion, and hidden-node readings are unstable across seeds.
- **Pathway-score-only models (GSVA or ssGSEA plus a classifier).** They lose single-gene outliers (PRAD) and random gene sets often predict as well, so the "biology" may be empty.
  A keeps programs but adds gene-level drivers and runs the random-set control to test exactly this.
- **Graph or similarity fusion (SNF and kin).** Transductive by design and covered by the MOGONET family.

### Side-by-side

| | A PaD | B Bayesian PaD | C coupled factors | D shrunken centroids + conformal |
|---|---|---|---|---|
| Kind | convex penalized GLM | hierarchical Bayes (VI) | latent factor model (EM) | discriminant analysis + conformal |
| Handles PRAD outliers | yes (hinge + group sparsity) | yes (horseshoe) | weak | partly |
| Handles HNSC dense signal | yes (program ridge + small lambda_G + omic factors) | yes | yes | weak |
| Biological reading | programs, driver genes, which omic per gene, omic share per class | same, with posterior probabilities | cross-omic programs | per-class gene lists, uncertain patients |
| Pilot cost | about 30 CPU-h | about 10 CPU-h on 3 sets | about 10 CPU-h on 3 sets | minutes |
| Chance of near-best accuracy | medium | medium | low | low |
| Main risk | ties ENET or LST, modest novelty | VI instability, reproducibility | loses PRAD, past factor-model failures | accuracy |

## 3. Recommendation

**Run A (PaD) first.** It is the only candidate whose design follows directly from the two measured failure modes of late fusion, it is convex and cheap,
its biological reading can be tested against fixed gold lists, and every part has a known statistical base reviewers accept.
Keep B as the second stage if A passes (same features, adds uncertainty). Use D's conformal sets as a reported add-on to A. Do not run C unless A fails on HNSC-type cohorts only.

---

## 4. Rules for this phase

- Never open, list the contents of, or score any f_* set, fold, cache, log or result. The runner must refuse any set name that starts with `f_` (hard assert, no flag to override).
- Build the CpG-to-gene map from an old cancer's raw methylation file only.
- CPU only. Run in a named tmux session on Deepmed2 (`mosaic_pad`), at most 4 worker processes, never stop or pause other users' jobs.
- Same folds (folds 0 to 9 of the shared 5 x 5 scheme, seed 2026), same per-fold rule that everything learned is fit on training rows, same tuning budget as the
  baselines (20 random settings, inner stratified 3-fold CV by macro-F1, `random_state=2026`).
- The old ten sets have all been used for design and read. The pilot is a go or no-go gate, not a result for the paper. Any accuracy claim needs the clean test of section 6.
- Log every run in the experiment ledger before launch (E-numbers in the v210 block).

## 5. Pilot for PaD (old ten sets only)

### 5.1 Features (per outer fold, training rows only for every learned step)
1. Gene universe: genes whose expression variance is in the top 8,000, plus genes whose coupled-promoter methylation variance is in the top 4,000 (label-free).
2. Expression: the existing per-fold median fill; z-score with training mean and SD; hinges from training q05 and q95.
3. Methylation: map probes to genes with the NAME and DESCRIPTION columns; promoter = TSS1500, TSS200, 5'UTR, 1stExon; body = Body. Convert beta to M-values.
   Coupled CpGs by training-row Spearman rho with the gene's expression < -0.2. Promoter and body means per gene. Unmapped probes are dropped (report the share).
4. miRNA: z-scored level and upper hinge per miRNA.
5. Programs: 50 Hallmark expression scores, 50 Hallmark promoter-methylation scores, one global CIMP score.
6. Entrez to symbol by NCBI gene_info. Check before fitting: at least 90 percent of promoter probes with a gene name map to an Entrez ID present in the mRNA block. Stop if not.
7. brca and rosmap: use the MOGONET features as they are (gene-level methylation, so p_ig is that value and b_ig is absent). Report them separately as "reduced blocks".

### 5.2 Model and tuning
- Grid (20 random settings from these, `random_state=2026`): lambda_G and lambda_1 on a log grid scaled to lambda_max; lambda_2 in {0, 0.1, 1} x lambda_G;
  lambda_P in {0.01, 0.1, 1, 10}; methylation and miRNA penalty factors in {1, 2, 4}.
- FISTA, warm starts, stop at relative change 1e-5 or 2,000 steps. Balanced class weights.
- Tests before any real fit: (a) prox step equals a brute-force solution on a tiny problem; (b) gradient check; (c) with lambda_G = lambda_P = 0 and lasso only, the fit matches
  scikit-learn's saga multinomial L1 on a small set to 1e-3 in log-loss; (d) shuffled labels give near-chance macro-F1 on one fold.

### 5.3 Comparators (all stored, read-only, folds 0 to 9)
LE, LST, ENET, L2C, SVM, XGB, mRNA-only LR. Regret = best of these seven minus PaD. Also report P3-X from Stage 0 (`artifacts/bench_v208/stage0_choice.json`, old sets only) as context.

### 5.4 Gold checks (fixed now, before any fit)
"Top" ranks use the gene-block norm ||B_gk|| for class k, averaged over the 10 folds. "Sign holds" means in at least 8 of 10 folds.
1. brca_tcga (positive control, circular for mRNA because PAM50 is made from these genes): at least 10 PAM50 genes among the top 50 blocks over all classes; hypergeometric p < 1e-6.
2. brca_tcga: Hallmark ESTROGEN_RESPONSE_EARLY coefficient > 0 for LumA and < 0 for Basal; mean of E2F_TARGETS and G2M_CHECKPOINT coefficients higher for LumB than for LumA.
3. prad: ERG in the top 10 for class 1-ERG, ETV1 in the top 10 for 2-ETV1, ETV4 in the top 20 for 3-ETV4, each with an upper-hinge or expression coefficient > 0. Pass if 2 of 3 hold.
4. MSI in ucec, stad, coadread: MLH1 in the top 20 for the MSI class with promoter coefficient > 0 and expression coefficient (or lower hinge sign) pointing to low expression. Pass if 2 of 3 cohorts hold.
5. stad EBV: global CIMP coefficient > 0 for EBV and the largest of the four classes.
6. kipan: HYPOXIA coefficient for KIRC > 0 and the largest of the three classes; CA9 in the top 50 for KIRC.
7. hnsc: EPITHELIAL_MESENCHYMAL_TRANSITION coefficient largest for Mesenchymal; XENOBIOTIC_METABOLISM largest for Classical. Both must hold.
8. Cross-cohort MSI agreement: Spearman correlation of MSI-class gene coefficients between each pair of ucec, stad, coadread (on the union of each one's top 200 genes)
   is > 0 for all three pairs and above the 95th percentile of a label-permutation null (20 permutations, fold 0).
Not gold checks, reported only: lgg (proliferation programs for G3), rosmap (not cancer).

Pre-registered biological hypothesis (reported, not a gate): in stad, coadread and ucec the methylation share of eta is higher for MSI (and EBV in stad) than for CIN,
in at least 2 of 3 cohorts. And across the ten sets, the non-mRNA share correlates positively with (LE minus mRNA-only) from the table in section 1.

### 5.5 Gates (applied once, on folds 0 to 9 of all ten sets)
- **G1 safety:** PaD minus LE >= -0.015 on at least 9 of 10 sets and >= -0.030 on every set.
- **G2 where LE is weak:** PaD minus LE >= +0.05 on prad and >= +0.03 on hnsc.
- **G3 near-best:** mean regret <= 0.012 (LST 0.011, ENET 0.021, LE 0.025) and max regret <= 0.035 (best single row today: LST 0.054).
- **G4 biology:** at least 6 of the 8 gold checks pass, and PaD ranks the gold genes or programs better than ENET's own coefficients (mapped to genes by taking the largest
  absolute coefficient over a gene's features) in at least 5 of the gene-level checks (1, 3, 4, 6 and the gene parts of 7 if ENET has the program as genes).
- **G5 prior control:** with Hallmark replaced by size-matched random gene sets and the CpG-to-gene map shuffled within chromosome (3 draws), at least 3 of the
  checks that passed in G4 fail in at least 2 of 3 draws. If the random version reads the same biology, the claim that the prior gives the reading is dropped.
- **G6 stability:** median Jaccard of the top-50 genes across the 10 folds is at least that of ENET (mapped to genes) on at least 7 of 10 sets.

Outcomes:
- G1 to G6 pass: write FREEZE_v210 and go to the clean test (section 6).
- G1, G4, G5 pass, G2 or G3 fail: PaD is "interpretable and safe, not near-best". It becomes the biology section of the benchmark paper, not the headline method.
- G4 or G5 fails: kill the biology claim; PaD is dropped (a sparse model without a real biological reading adds nothing over ENET).
- G1 fails: kill.

### 5.6 Stages and cost
| Stage | What | Compute |
|---|---|---|
| S0 | Downloads (gene_info, Hallmark, miRTarBase), CpG-to-gene map from an old file, Entrez mapping check, unit tests 5.2 (a) to (d) | CPU, under 2 h |
| S1 | Pilot A: prad, hnsc, ucec, folds 0 to 2. Only purpose: catch bugs and gross failure. One revision round is allowed after S1 and must be written into this file (what changed and why) before S2. Kill early if PaD is below LE on prad. | about 3 CPU-h |
| S2 | Pilot B: all ten sets, folds 0 to 9, fixed spec. Apply G1 to G6 once. Write docs/PILOT_RESULT_v210.md. | about 30 CPU-h, about 8 to 10 h with 4 workers [estimate] |
| S3 | If pass: Mondrian conformal add-on on PaD cross-fitted scores (report class-wise coverage); B (Bayesian) on prad, hnsc, ucec folds 0 to 2. | CPU, under 10 h |

Files to write: `scripts/pad_features_v210.py`, `scripts/pad_model_v210.py` (FISTA, prox, tests), `scripts/run_pad_v210.py` (refuses `f_*`), `scripts/pad_gold_v210.py`,
outputs in `artifacts/bench_v210/pad/<set>/` (folds.csv, pred_fold*.csv, coef_fold*.npz, gold.json).

## 6. Clean test after the pilot (decision for the user)

The old ten sets cannot carry an accuracy claim for a method designed after reading them. Options, in order of strength:
1. **Add PaD to F before the F result is read.** Write and commit FREEZE_v210 (spec, grid, gates) first, then run PaD on the 11 F sets in the same locked way and score it in the same single scoring run.
   This needs the F scoring step to wait until PaD is frozen. The FREEZE_v208 rules do not change (PaD is an extra pre-registered row, not a change to the ensemble).
   This is the user's call. If the F result is read before PaD is frozen, F can no longer test PaD.
2. **External cohort.** CPTAC-3 UCEC (all three omics, DNA labels; gold check 4 can be repeated outside TCGA) and GSE39582 (mRNA-only blocks; MSI and CIN labels from IHC and CGH).
   Frozen transfer as in docs/EXTERNAL_AND_METHODS_v207.md.
3. Both, if time allows. Biology checks need no clean set, but they must stay fixed as written in 5.4.

## 7. Paper story if PaD passes the clean test

Title idea (direct, no question, no colon or comma): "Gene-anchored multi-omic models explain cancer subtypes through programs and driver genes".
Order: (1) the leak-free benchmark: no tuned black box is near-best everywhere, mRNA alone ties late fusion on average; (2) why late fusion fails, with the two failure modes;
(3) PaD: one convex model, programs plus drivers, built on CpG-to-gene and gene-set structure; (4) near-best on every cohort (old and clean); (5) its coefficients recover
known biology and agree across cancers (MSI); (6) per-class omic share explains when multi-omics helps.
Never claim: that PaD beats every method on every cohort; that the old-set numbers are a test; that recovery of PAM50 in BRCA is a finding (it is a positive control);
that the omic share is causal.

## 8. Honest assessment

- The best realistic outcome is "ties the best single method on average, smallest worst case, and reads as biology". That is a solid methods result with a clear use,
  not a large accuracy gain. Novelty sits in the design and the checks, not in a new algorithm.
- Biggest risks: PaD ties ENET on PRAD and LST on HNSC but does not do both with one tuning grid (G3 fails); random gene sets read the same biology (G5 fails);
  MLH1 does not pass the variance universe in some cohorts (watch the S1 log for MLH1 being in the gene universe; if it is dropped by the rule, that is a design bug to fix in the one allowed revision).
- The pilot costs about a day and a half of CPU and no GPU. A clear kill is cheap and still informative for the benchmark paper.

## 9. Implementation notes (S0, 2026-11-04). No change to grid or gates.

- Fact fix: in the Xena-based sets (prad, hnsc, ucec and the other old TCGA sets) the mRNA columns are gene symbols (old symbols too, a few bare Entrez numbers), not Entrez IDs. Section 1 said Entrez.
  The features map each mRNA column to Entrez with NCBI gene_info (official symbol, then a unique synonym; MOGONET columns carry the Entrez number after `|`). Check 5.1 item 6 then passes:
  share of promoter probes (with a gene name) whose gene is in the mRNA block = 0.979 (prad), 0.979 (hnsc), 0.906 (ucec). Source: `artifacts/bench_v210/pad/_tests/s0.json`.
- The CpG-to-gene map (`data/raw/pad_v210/cpg_gene_map.tsv.gz`) is built from `coadread_hm450.txt` (old set). A probe with several genes counts for each gene. The file gives no CpG-island flag.
  So the global CIMP score uses promoter probes that are mostly unmethylated in the training rows (median beta below 0.2, a label-free stand-in for island probes). Mean M-value of those probes per patient.
- miRTarBase download failed (404 on the release URL tried). It is only for one sensitivity arm and is not needed for S1 or S2. Hallmark release: MSigDB 2024.1.Hs (Entrez version).
- Lambda scale: lam1 = a1 x lam1_max and lamG = aG x lamG_max (max at the intercept-only model, per outer fold), with a1 and aG from {0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4}.
  Other grid values as in 5.2. Columns (hinges too) are standardised with training mean and SD. Lasso omic factors act on the lasso term only. Group weights are sqrt(group size).
- Unit tests (a) prox against brute force, (b) gradient check, (c) saga multinomial L1, plus an extra check that the active-set solver equals the full solver: all pass (`python scripts/pad_model_v210.py --selftest`).

## 10. S1 result (2026-11-04, folds 0 to 2, old sets only; E02 to E05)

Unit test (d) passes (ucec fold 0, shuffled labels: macro-F1 0.249, chance 0.248). Macro-F1 mean of folds 0 to 2, PaD vs LE (late_equal), LST, ENET:
prad 0.905 vs 0.875, 0.896, 0.937; hnsc 0.828 vs 0.830, 0.907, 0.841; ucec 0.810 vs 0.781, 0.788, 0.818.
Gold look (not a gate): MLH1 is in the ucec gene universe, ranks 1 in the MSI class with the expected signs; ERG, ETV1 and ETV4 rank 1 in their classes in prad.
Watch for S2: in hnsc and prad the best inner setting sits at the smallest value of the aG and a1 grid (0.002), and PaD is still below LST on hnsc. No change is made to the grid or gates now.

## 11. The one allowed revision (2026-11-04, before S2)

What: the a1 and aG grids get two smaller values. New grids for both: {0.0005, 0.001, 0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4}. Everything else in 5.2 is unchanged. Same grid for every set.
Why: in S1 the best inner setting sat at the smallest value (0.002) on hnsc and prad, so the old grid may cut off the best (dense) end. The change is made before any S2 run.
Other changes in how S2 is run (no change to the spec): 20 random settings are drawn again from the new grid (`random_state=2026`), so S1 numbers (kept in `artifacts/bench_v210/pad_S1/`) are not reused. Per-fold results are written to row_fold*.csv so up to 4 workers can share a set.
Extra rules fixed before S2 results are read (ties are not wins):
- G4 ENET comparison counts six comparisons: check 1, check 3, check 4 in each of ucec, stad and coadread, and check 6. PaD wins a comparison when its gold rank is strictly better than ENET's (check 1: more PAM50 genes in top 50; check 3: lower sum of the three gold ranks; checks 4 and 6: lower MLH1 or CA9 rank). Need at least 5 of 6. ENET is refit with the stored baseline search (same space, same seeds) and gene score = largest absolute coefficient over the gene's features (probes mapped to genes by the CpG map).
- G5 uses the tuned setting of each real fold (no re-tuning), 3 draws, 10 folds, on the gold sets. Random Hallmark sets are size-matched random genes from the mRNA block. The CpG map is shuffled within chromosome. A check "fails" in a draw when its pass condition is false with the random prior, using the same code as the real check.
- Check 8 permutation null: 20 label permutations on fold 0 with the tuned fold-0 setting, no re-tuning. Signed gene score = sum of the gene's coefficients for MSI. Top 200 by MSI block norm.
- G6: top-50 genes per fold = largest max-over-classes block norm (PaD) or gene score (ENET); median pairwise Jaccard over the 10 folds.
Compute reductions fixed before S2 results are read (for the interpretation checks only, not for accuracy):
- ENET refit for G4 and G6 uses a lighter search than the stored baseline: k fixed at 1000 per omic, 10 random (C, l1_ratio) settings (`scripts/pad_enet_v210.py`). Its accuracy is not used anywhere.
- G5 controls run on folds 0 to 4 (not 0 to 9) with the "sign holds" bar at 80 percent of those folds. Check 8 is not part of G5 (it has its own permutation null).
- tmux sessions: `mosaic_pad_s2` (S2 runs, max 4 workers through xargs) and `mosaic_pad_post` (ENET, controls and null, starts when S2 ends, max 4 workers). The S1 session was `mosaic_pad`.
