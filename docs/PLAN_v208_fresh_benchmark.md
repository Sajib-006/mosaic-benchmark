# v208: fresh hold-out benchmark F (plan, 2026-10-29)

Planner only. No model was trained and no score on any new cohort was computed.
Label counts below come from two read-only checks run on Deepmed2 on 2026-10-29 (they read only labels and which omics are measured, never a model output):
(a) `data/taskbank_v199/labels.csv` against `data/pretrain_v198/{mrna,mirna,meth}_X.npy`, giving the number of labelled patients with all three omics per task;
(b) the same, after the label rules of section 1. The check scripts are in the session scratchpad (`cov.py`, `sel.py`) and can be rerun.
Anything not checked is marked **[unverified]**.

Why F: the frozen P6 failed the sealed sets (docs/SEALED_RESULT_v206.md). Any change to the library is now post hoc on the 5 dev and 5 sealed sets.
The only clean test of a changed recipe is new data that no design choice has touched. F is that data.

---

## 0. Does "these 19 cancers were never used to design or select anything in the classifier work" hold?

Mostly yes, with four caveats that the paper must state.

What holds (checked in the memory log, docs/PLAN_v206_next.md, docs/FREEZE_v206.md, scripts):
- Every classifier design choice from v192 on (feature filters, tuning grids, the six experts, the TabPFN-Wide cap, cross-fitting, the combiners P2/P3/P4/P6, the bag rule, the keep rules)
  was made on the dev sets (brca, brca_tcga, rosmap, lgg, kipan) and then tested on the sealed sets (ucec, stad, coadread, prad, hnsc).
  No benchmark set, fold file or classifier score exists for any of the 19 bank cancers (`data/raw/bench_v192/sets` holds only the 10 old sets).
- `build_taskbank_v199.py` excludes BRCA, LGG, KICH, KIRC, KIRP, UCEC, STAD, COAD, READ, PRAD, HNSC, so the bank shares no patient with any dev or sealed set.

Caveats:
1. **Bank labels were used as training targets.** v199 supervised pretraining (S2/S3) trained heads on all 176 tasks, and the v203 in-context learner was meta-trained on them.
   v203 v1 also used held-out bank tasks as a validation set to pick the training step ("val best at step 6k"). Which tasks were in that validation set, and whether
   per-task scores were looked at, is **[unverified]** (check `scripts/run_icl_v203.py` and its log). These were scores of a pretrained net, not of any method in F,
   and pretraining was dropped. Risk to F: low, but it must be disclosed.
2. **The omics of these patients were used without labels** (masked autoencoder pretraining, and the choice of the 30,000 methylation probes in the store by variance
   over these very cancers). F does not use the 30,000-probe subset (section 2), so this does not enter F. Label-free use cannot leak a label.
3. **PAAD was used in the earlier SIEVE phase** (v51 to v127: TCGA-PAAD to CPTAC, RNA + protein + methylation, Moffitt expression subtype, `run_paad_strong_baselines_v51.py`,
   docs/RESULTS_v122_v126.md). That was a different method and a different label (Moffitt), but the cohort is not new to the project. LUAD, LUSC and GBM were also used
   then; they are excluded from F for other reasons (section 1). BLCA, CESC, LIHC, SARC and THCA appear in no earlier phase that I could find in the memory log or docs.
4. **General knowledge leaks in anyway.** We already know from dev and sealed that linear concat models and trees win some cohorts. That knowledge shaped the expanded library.
   F tests that library on new cohorts; it does not make the library choice itself unbiased.

Verdict: the claim holds for the classifier work in the sense that matters for F (no F cohort was ever scored by a classifier in this benchmark), as long as
caveats 1 and 3 are written into the paper and into docs/FREEZE_v208.md.

---

## 1. Task selection rule (written before any F result exists)

### 1.1 Label kinds in the bank and what to do with them

| Source column | How it was made | Circular for our inputs? | Use in F |
|---|---|---|---|
| Subtype_mRNA | clustering of mRNA expression | yes (mRNA) | exclude |
| Subtype_DNAmeth | clustering of DNA methylation | yes (methylation) | exclude |
| Subtype_miRNA | clustering of miRNA | yes (miRNA) | exclude |
| Subtype_Integrative | iCluster or similar on several omics including ours | yes (all three) | exclude |
| Subtype_Selected | the cancer's "chosen" subtype column (LIHC iCluster, THCA mRNA cluster) | yes | exclude |
| Subtype_other | cancer specific: ACC C1A/C1B (mRNA), LIHC Paradigm (pathway scores from mRNA and copy number), THCA histology variant (duplicate of histological_type), SKCM mutation hotspot, ESCA ESCC/CIN (histology-like) | mostly yes or duplicate | exclude |
| Subtype_protein | clustering of RPPA protein | not an input, but protein tracks mRNA closely | exclude (clustering label; small n) |
| Subtype_CNA | clustering of SNP-array copy number (DNA) | no (DNA, not an input) | **allow** |
| histological_type, histological_grade | pathology | no | **allow** |
| mut_<gene> | MC3 non-silent mutation call (DNA) | no | **allow, driver genes only** (1.2) |
| stage, pfi_2y | clinical stage, 2-year progression | no | exclude (not a subtype; weak signal; a different task) |

Why: HNSC-style expression labels let the mRNA model read the label rule, so they reward mRNA-heavy experts and say little about fusion. The sealed sets were mostly
DNA labels (UCEC, STAD, COADREAD, PRAD) plus one expression label (HNSC). F keeps to pathology and DNA labels, like the cleaner part of the sealed sets.
An optional "circular stratum" (expression-derived labels) is not part of F and is not run in this round.

### 1.2 Rules (applied in this order; all counts are on patients with all three omics)
1. Cancer has 450K methylation for its patients. (GBM and OV have 0 and 6 to 7 patients with all three omics in the store, because their methylation is mostly the 27K array. Excluded.)
2. Share of labelled patients with all three omics >= 0.90. (Fails: LUAD 0.80 to 0.87, LUSC 0.39 to 0.73, SKCM 0.68 to 0.95 by task.)
3. Label cleaning, decided from label names only: drop "GX" (grade cannot be judged); drop grab-bag classes named "Other" (PAAD "Pancreas-Adenocarcinoma-Other Subtype");
   merge exact synonyms (SARC "Pleomorphic 'MFH' / Undifferentiated pleomorphic sarcoma" and "Undifferentiated Pleomorphic Sarcoma (UPS)" are the same WHO entity, merged to "UPS").
4. Drop classes with fewer than 25 patients. Reason: 25 patients leave about 25 x 0.8 x 0.8 x 2/3, about 10, in the innermost tuning fit (outer 4/5, cross-fit 4/5, inner 3-fold),
   which is the least that per-class tuning can stand. Then keep the task only if >= 2 classes remain and n >= 150 (comparable to the smallest old set, hnsc 276, while keeping enough cancers).
5. Lineage contrasts are excluded as near-trivial (squamous vs adenocarcinoma: ESCA histological_type, expected to saturate like kipan; it adds no information about combiners).
6. Mutation labels: only genes that are known drivers in that cancer [driver status from general knowledge of the TCGA marker papers; check against Bailey et al. 2018 before the freeze, **unverified**].
   Long passenger genes are never used: TTN, MUC16, MUC4, CSMD3, RYR2, LRP1B, USH2A, SYNE1, FLG, DNAH5, DNAH7, PCLO, ZFHX4, GPR98, DMD.
7. At most 2 tasks per cancer: the best pathology label (histological_type, else histological_grade) and the best DNA label (Subtype_CNA, else mut_TP53, else the allowed driver
   with the largest minority class). If one kind is empty the cancer gives one task. No second label of the same kind.
8. If the builder (section 2) finds a task below a threshold after the real intersection, the task is removed with no replacement.

### 1.3 Final list (11 tasks, 6 cancers)
n and class counts are all-three-omics patients after rules 3 and 4 (check (b)). The csv n (all labelled patients) is given for reference.

| Set name | Task (tasks_v199.csv) | csv n | F n | k | Classes after rules | Label kind |
|---|---|---|---|---|---|---|
| f_thca_hist | THCA:histological_type | 498 | 489 | 3 | Classical 352, Follicular 102, Tall cell 35 | pathology |
| f_thca_cna | THCA:Subtype_CNA | 494 | 470 | 3 | Quiet 334, SomeSCNA 79, 22q 57 ("Many SCNA" 17 dropped) | DNA copy number |
| f_lihc_grade | LIHC:histological_grade | 372 | 346 | 3 | G2 170, G3 122, G1 54 (G4 dropped) | pathology |
| f_lihc_cna | LIHC:Subtype_CNA | 191 | 167 | 3 | 2: 74, 1: 51, 3: 42 (class 4 dropped) | DNA copy number |
| f_sarc_hist | SARC:histological_type | 239 | 230 | 4 | LMS 99, DDLPS 58, UPS 48 (merged), Myxofibrosarcoma 25 | pathology |
| f_sarc_tp53 | SARC:mut_TP53 | 236 | 231 | 2 | wt 147, mut 84 | DNA mutation |
| f_paad_grade | PAAD:histological_grade | 180 | 173 | 3 | G2 94, G3 48, G1 31 | pathology |
| f_paad_tp53 | PAAD:mut_TP53 | 176 | 169 | 2 | mut 102, wt 67 | DNA mutation |
| f_blca_tp53 | BLCA:mut_TP53 | 410 | 402 | 2 | wt 207, mut 195 | DNA mutation |
| f_cesc_grade | CESC:histological_grade | 298 | 244 | 2 | G2 130, G3 114 (GX, G1 dropped) | pathology |
| f_cesc_pik3ca | CESC:mut_PIK3CA | 289 | 278 | 2 | wt 196, mut 82 | DNA mutation |

Total 3,199 task-patients (about 2,100 distinct patients, since two tasks per cancer share patients). 5 pathology, 2 copy number, 4 mutation tasks.
Not chosen and why: BLCA grade (Low grade 21), CESC histological_type (adeno classes 21 and 17), PAAD histological_type (only class 2 is a grab-bag),
ESCA (lineage contrast; TP53 wt 24; other genes are passengers), PCPG (only clustering labels pass; CNA leaves n 106), ACC, MESO, TGCT, THYM, UCS, UVM (n < 150),
LUAD, LUSC, SKCM (omics coverage < 0.90), GBM, OV (no 450K). Also not chosen within a cancer by rule 7: LIHC mut_CTNNB1 (349), THCA mut_BRAF (481), BLCA mut_KMT2D (402).

Expected difficulty (no number is known, all guesses): THCA histology and LIHC/PAAD grade are hard pathology calls; TP53 and CNA have known expression footprints;
CESC PIK3CA may be near chance. Near-chance tasks are kept: they test safety, which is the point of the recipe.

---

## 2. Cohort build: `scripts/build_fresh_v208.py` (new)

Mirror `build_bench_v192.py` exactly, except that labels come from the bank.

Inputs (all on Deepmed2 under `data/`):
- labels: `data/taskbank_v199/labels.csv` (task, patient, label).
- mRNA: `raw/bench_v192/xena/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz` via `build_bench_v192.xena()` (primary tumour "01", first 12 characters, first duplicate kept), log2(x+1) if max > 100.
- miRNA: `raw/bench_v192/xena/pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena.gz`, same function and log rule.
- methylation: `data/pretrain_v198/meth_cache/<study>.npz` (all probes of the cBioPortal PanCan 450K file, primary tumours, one column per patient).
  Do NOT use `pretrain_v198/meth_X.npy`: it holds only 29,959 probes chosen by variance over these same cancers, while the benchmark uses all probes and a per-fold prefilter.

Steps:
1. **Reproduction check first (must pass, else stop):** for `prad` and `hnsc`, rebuild the three blocks from these inputs for the ids in the existing
   `sets/prad.npz` and `sets/hnsc.npz` with the same 0.9 filter, and assert the columns and values equal the stored arrays (NaN equal, tolerance 1e-6).
   Note: `build_bench_v192.meth()` goes through `groupby(key).mean()`, which sorts the probe names. So sort the probe columns the same way, or the check fails on order.
   If the cache differs from the raw `meth/<s>_hm450.txt` in any way, use `build_bench_v192.meth()` on the raw file instead.
2. For each of the 11 tasks: take the label rows; apply rule 3 (synonym merge, drop GX and the grab-bag class); intersect patients with the mRNA, methylation and miRNA indexes
   (set membership, as in v192); drop classes with < 25 patients; check n >= 150, k >= 2 and the 0.90 coverage share (computed before the intersection). Fail loudly and skip if not.
3. Per block keep columns measured in >= 90 percent of the cohort's patients (same rule as v192). Do not fill NaN here (`bench_data_v193.prefilter` does it per fold).
4. Write `data/raw/bench_v192/sets/<name>.npz` with keys ids, y, mrna_X, meth_X, mirna_X, mrna_cols, meth_cols, mirna_cols (same dtypes as v192), and
   `data/raw/bench_v192/sets/counts_fresh_v208.json` with label source, n, classes, dropped classes and feature counts. Print class counts only.
5. Write the fold files right away with `bench_data_v193.folds(name, y)` (5 x 5 stratified, seed 2026). They depend on labels only.
6. Copy `counts_fresh_v208.json` to `docs/fresh/` and to the local mirror.

What features will be present:
- mRNA: all 20,531 EB++ genes enter; genes with NaN for more than 10 percent of the cohort drop out. The old sets kept 17,507 (ucec) to 20,531 (prad, hnsc); expect the same range.
  The exact count per F set is printed by the builder. **[unverified until run]**
- Methylation: about 395,000 450K probes enter (the old sets kept 394,662 to 395,756). After the 0.9 filter, expect a similar number per set. The per-fold prefilter then keeps the 20,000 most variable probes, as for every old set.
- miRNA: 743 (all old sets kept 743).
- Compute: CPU only, about 20 to 40 minutes (loading the mRNA matrix and 6 methylation caches) [estimate]. Memory about 20 GB [estimate].

---

## 3. Expanded library

### 3.1 Experts (10)
Old six, unchanged: LE, SVM, TAB, TW (cap 5000 per omic), MM, CMGL.
New four, each with its whole pipeline re-run in every cross-fit part exactly as in `run_simple_baselines_v193.py` (20 random settings, inner stratified 3-fold CV by macro-F1,
ANOVA top-k inside the pipeline, `RandomizedSearchCV(random_state=2026, error_score=0)`):
- ENET = `enet_concat`, L2C = `l2_concat`, XGB = `xgboost` (GPU, `device='cuda'`, n_jobs 3 for the search as in v193), LST = `late_stack` (per-omic tuned L2 logistic, stacked LR on inner OOF probabilities; `per_omic_stack`).
- Inner CV seed inside part j: `StratifiedKFold(3, shuffle=True, random_state=SEED + fi + 10*j)`, the same seed pattern LE and SVM use in the v206 cache. For the full refit, use the v193 seed (SEED + fi) so te_full matches the stored baseline.

Drop nothing. Reasons: SVM costs 5 to 47 s per fit; TAB was the best single expert on sealed STAD (0.891 bag); MM and CMGL are the published methods the paper compares against;
XGB is the most costly new expert (about 140 to 250 s per tuning) but it is a PRAD winner (0.927), which is exactly the gap that sank P6. If time runs short, the order of
dropping is TAB first (TW covers the TabPFN family), then L2C (close to ENET), and the drop must be written into the freeze before F.

### 3.2 Changes to the code (new files; never edit the v206 files, they are frozen)
`scripts/expert_cache_v208.py` (copy of expert_cache_v206.py):
1. `EXPERTS = ['LE','SVM','TAB','TW','MM','CMGL','ENET','L2C','XGB','LST']`; `OUT = artifacts/bench_v208/cache`.
2. New functions `simple_pred(name, pf, y, fit, pred, K, seed)` using `spaces(widths, K, device)[name]` (enet_concat, l2_concat, xgboost) and `lst_pred` calling
   `per_omic_stack(X, y, fit, pred, widths, K, inner)['late_stack'][0]`. Compute LE and LST in one `per_omic_stack` call when both are requested (saves one per-omic tuning).
3. te_full for ENET, L2C, XGB, LST = the stored outer prediction from `artifacts/bench_v193/simple/<d>/pred_fold<fi>.csv` (method rows enet_concat, l2_concat, xgboost, late_stack),
   with the same row-order assert as `stored()`. Check once on fold 0 of one F set that recomputing them gives the same macro-F1 (xgboost on GPU may differ slightly; tolerance 0.005, report the gap).
4. `--merge-from artifacts/bench_v206/cache`: for the 10 old sets, load the old fold npz, run only the new experts with the SAME cross-fit split (seed SEED + fi + 7; assert `cv_part` is equal), and write a new npz with all keys.
5. Per-part checkpoints: after each part j, save `fold<fi>_part<j>.npz` (oof rows and bag sum for the experts done) and resume from them; delete them when the fold file is written.
   One THCA fold may take about 1.5 h, so a 6-hour ARC job must be able to stop inside a fold.
6. Blind printing: a flag `--blind` that prints only timings, never a test score (the v206 script prints test macro-F1 per expert). Use it on F until the freeze is committed.
   Also add `--blind` to `run_simple_baselines_v193.py` and `run_deep_baselines_v193.py` printing (copy them as `_v208` wrappers if editing is risky); their folds.csv files still hold scores and must not be opened before the freeze.

`scripts/combiners_v208.py` (copy of combiners_v206.py):
1. `EXP` = the 10 experts; `--experts` to run subsets (the 6-expert library must still run, for the "frozen v206 P6 on F" row).
2. Add P7 (section 4), S1 best-single-by-OOF, S3 equal over the top 3 by OOF, and P6-6 (the v206 frozen method on the six old experts).
3. P2 with 10 experts searches 1,023 subsets per fold: fine on CPU (seconds).
4. Reference candidates for regret: late_equal, late_stack, l2_concat, enet_concat, svm_rbf, xgboost, mmdynamics, cmgl from the stored outer runs, plus every expert full and bag (20 rows). MOGONET is not run (as on sealed).
5. Statistics block (section 5): corrected resampled t-test per set, Holm over sets, Wilcoxon signed-rank over set means, written to `artifacts/bench_v208/F_result.csv`.
6. A `--sets` list with no default for F (so F cannot be scored by accident).

### 3.3 Cost (estimates from the sealed logs; scale roughly with n)
Measured on the sealed sets (Deepmed2 and ARC, n 276 to 398, per outer fold): simple baselines 150 to 450 s (xgboost 67 to 203 s, enet 32 to 91 s, l2 13 to 37 s, late fusion 12 to 61 s);
MMDynamics outer 104 to 247 s; CMGL outer 11 to 24 s; v206 6-expert cache 615 to 737 s (hnsc) and 1,066 to 1,462 s (prad).
The four new experts add per cross-fit part about 60 (ENET) + 30 (L2C) + 180 (XGB) + 30 (LST) = 300 s, times 5 parts = about 1,500 s per fold [estimate].

| Item (per F set, 10 folds, n about 290) | Wall time | GPU busy | CPU (6 threads) |
|---|---|---|---|
| simple baselines | 1.0 h | 0.5 h (xgboost) | 1.0 h |
| MMDynamics outer | 0.7 h | 0.7 h | |
| CMGL outer | 0.1 h | 0.1 h | |
| cache, old 6 experts | 2.5 h | 1.5 h | 2.5 h |
| cache, new 4 experts | 4.2 h | 1.5 h | 4.2 h |
| **total per set** | **about 8.5 h** | **about 4.3 h** | **about 8 h** |

All 11 F sets: sum of n / 290 is about 11, so about 95 wall-hours in one stream, about 47 GPU-hours, about 570 CPU core-hours [estimate].
Largest: f_thca_hist and f_thca_cna (about 14 h each); smallest: f_lihc_cna, f_paad_grade, f_paad_tp53 (about 5 h each).
Stage 0 (new four experts added to the 10 old sets, merge mode): sum of n over old sets is about 4,800, so about 70 wall-hours in one stream [estimate; brca_tcga 764 and brca 875 dominate].

### 3.4 Where to run (6-hour resumable ARC pieces plus Deepmed2)
Run the `gpu-queue-pick` skill before each batch. Never stop or pause other users' jobs; queue and wait. Named tmux sessions on Deepmed2.
- Stage 0 (old sets, merge mode): ARC, 20 jobs = 10 sets x 2 fold ranges (0-4, 5-9); brca and brca_tcga as 4 jobs each (fold ranges of 2 to 3). Each job requeues until its folds exist.
- F: one chain per set, `scripts/fresh_chain_v208.sh <set>` (copy of sealed_chain_v206.sh: simple, MM, CMGL, cache with `--blind`, logs to `artifacts/bench_v208/logs_F/`).
  - Deepmed2, 2 GPUs (if free): GPU0 f_thca_hist then f_lihc_cna then f_paad_tp53; GPU1 f_thca_cna then f_paad_grade then f_cesc_pik3ca (about 30 h each queue).
  - ARC (`arc_fresh_v208.slurm`, copy of sealed_arc_v206.slurm, 6 h, 8 CPUs, 48 GB, `--requeue`): f_lihc_grade, f_sarc_hist, f_sarc_tp53, f_blca_tp53, f_cesc_grade, 2 to 3 pieces each.
  - Stage the new npz files and fold json files to `<cluster-root>` first; copy results back to Deepmed2 at the end, as for the sealed run.
- Expected wall time with this split: about 1.5 to 2 days for F after Stage 0 (about 1 day on ARC). Queue waits not included.

---

## 4. Combiner to freeze for F

### 4.1 What the evidence says
| Combiner | Dev (5 sets, 6 experts, bag) | Sealed (5 sets, 6 experts, bag) | Reading |
|---|---|---|---|
| P3 (anchor LE) | vs LE: brca +0.038, brca_tcga +0.018, kipan +0.006, lgg -0.001, rosmap +0.001; max regret 0.021 | coadread +0.005, hnsc +0.007, prad +0.066, stad +0.007, ucec +0.002; max regret 0.070 (prad) | never below -0.001 on all 10 sets: the only combiner that was safe everywhere. Loses gain when LE is far below the best (prad). |
| P6 (anchor best OOF expert) | mean +0.020, max regret 0.006 | coadread -0.010, stad -0.007; max regret 0.043 | anchor switching by noisy OOF macro-F1 broke safety on new sets. |
| P2 (subset pick) | mean +0.017, rosmap -0.009 | max regret 0.042; stad -0.006 | unstable, fails safety. |
| P4 (bagged ensemble selection) | rosmap -0.016 | hnsc -0.008, coadread +0.010 | fails safety on both. |

Two lessons: (1) the LE anchor is what kept P3 safe on all 10 sets; (2) P3 and P6 both lost on prad and hnsc because the winning model family was missing.
A fixed LE anchor also costs gain when LE is much worse than another expert, because the one-standard-error rule pulls weight back to LE.

### 4.2 Candidates and the pre-written choice rule
Exactly three candidates, all with the 10-expert library, bag test predictions, temperatures and simplex weights as in v206:
- **P3-X**: P3 with 10 experts (anchor LE).
- **P7-X (new, post hoc on dev and sealed, disclosed)**: anchor = the expert e* with the highest OOF macro-F1 only if it beats LE clearly on the OOF rows,
  else LE. "Clearly" = the 5th percentile of the paired bootstrap of OOF macro-F1(e*) minus OOF macro-F1(LE) over the OOF rows is above 0
  (1,000 resamples, seed SEED + fi). Then the same shrinkage toward the anchor (a in {0, .25, .5, .75, 1}, 5-fold CV over OOF rows, one-standard-error rule toward smaller a).
  Idea: keep P3's safety when the evidence for leaving LE is weak (coadread, stad) and take P6's gain when it is strong (prad, where LE is about 0.13 below enet).
- **P6-X**: P6 with 10 experts.

Choice rule (written now, before Stage 0 has any number):
1. Run Stage 0 (section 6) on the 10 old sets. Compute for each candidate: min over sets of (method minus LE), max regret.
2. Eligible: min gain >= -0.005 on all 10 sets.
3. Among eligible, pick the smallest max regret. If two are within 0.005 of each other, pick the simpler in the order P3-X, P7-X, P6-X.
4. If none is eligible, pick the one with the highest min gain.
5. The choice is written into docs/FREEZE_v208.md and committed before any F score is read. Stage 0 numbers are labelled post hoc in the paper.

My expectation (not a result): P7-X is chosen. It will look good on the old 10 sets because it was designed after seeing them, so Stage 0 says nothing about its quality. Only F does.

### 4.3 Reference rows reported on F (not eligible to be "the method")
P0 = LE; P1 equal over all 10 experts; P2-X; P3-X, P6-X, P7-X (whichever two were not chosen); P4-X; **S1** best single expert by OOF macro-F1 (its bag prediction);
**S3** equal average of the top 3 experts by OOF macro-F1 (bag); **P6-6** the v206 frozen method exactly as frozen (six experts). P6-6 on F is a second untouched test of the old freeze and is reported as such.
Also: every single method (simple, MM, CMGL, TW) and every expert full and bag.
Key comparison besides LE: chosen method vs S1. If S1 is as good, the honest message is "picking by honest OOF is enough", and the paper says so.

---

## 5. Keep rules for F (fixed now)

Definitions: 11 F sets, folds 0 to 9, bag test predictions. "Gain" = method minus LE (tuned late fusion, equal average, the v193 `late_equal`).
"Regret" = (best of the 20 single-method rows in 3.2 point 4, in hindsight, mean over the 10 folds) minus the method.

Why not reuse K1 to K3 as they were: with n 167 to 489 and 10 overlapping folds, one set's mean macro-F1 has a standard error of about 0.01 to 0.02 [estimate from the
sealed fold spread]. The best of 20 noisy rows is biased upward by about one such standard error, so a 0.010 regret bound fails even for a perfect selector on noisy sets.
The rules below are looser per set but add a proper across-set test, which F allows because the cohorts are new and independent of the design.

- **F-K1 safety:** gain >= -0.005 on at least 10 of 11 sets, and >= -0.015 on every set; and no set is significantly worse than LE
  (corrected resampled t-test, Nadeau and Bengio, test/train ratio 1/4, one-sided, Holm over 11 sets, alpha 0.05).
- **F-K2 regret:** regret <= 0.020 on at least 10 of 11 sets, <= 0.030 on every set, and median regret <= 0.010.
- **F-K3 gain:** mean gain over the 11 sets >= +0.010, and a one-sided Wilcoxon signed-rank test of the 11 set-level gains has p < 0.05.
  Sensitivity (reported, not a rule): the same test on the 6 cancer-level averages, since two sets from one cancer share patients (minimum possible p with 6 units is 0.016).
- Also reported, not rules: chosen method vs S1 and vs late_stack (same tests), per-class F1, the share of folds where a > 0, the anchor chosen per fold, weight spread.

Outcomes and the paper story:
- **Pass (K1, K2, K3):** "A cross-fitted, shrunk stacking ensemble over a library that spans linear, kernel, tree, tabular-foundation and published deep models is never
  materially worse than tuned late fusion and stays within 0.02 of the best method in hindsight on 11 new cohorts, with a positive mean gain." State that the library and anchor rule
  were set after the sealed failure, and that F was built and frozen before any F score existed.
- **Partial (K1 and K2 pass, K3 fails):** keep the safety and regret claim, drop the gain claim. The recipe is "a safe default when you do not know which model family wins".
- **Partial (K1 passes, K2 fails):** report the method as safe but not near-best; the main message becomes the benchmark result that the winning family changes by cohort.
- **Fail (K1 fails):** the recipe is a negative result on new data, the second one after the sealed run. The paper is the benchmark (21 cohorts), the measured inflation and the negatives.
  No further combiner tuning on F; F is then used up.
In every case the F cohort results for all single methods go into the benchmark tables (they are new breadth whatever the combiner does).

What 11 small cohorts can carry: claims about worst case and average across cohorts, not "beats method X on cohort Y". Per-set intervals will be about +-0.03 to +-0.05;
expect few per-set significant differences. An 11-set Wilcoxon can reach p about 0.001 only if nearly all gains are positive.

---

## 6. Schedule (order of jobs and what is frozen when)

| Step | What | Frozen before it | Compute |
|---|---|---|---|
| 1 | Commit this plan (git, no AI co-author lines, per the user's global rule). | the F task list, label rules, library, candidates, choice rule, keep rules | none |
| 2 | Write `build_fresh_v208.py`; run the prad/hnsc reproduction check; build the 11 npz files and fold files; commit counts_fresh_v208.json. Only labels and feature counts are printed. | step 1 | CPU under 1 h |
| 3 | Write `expert_cache_v208.py`, `combiners_v208.py`, `fresh_chain_v208.sh`, `arc_fresh_v208.slurm`. Smoke test on an OLD set only (rosmap fold 0): te_full_LE matches stored late_equal; new experts' te_full match stored rows; merge mode keeps cv_part; part checkpoint resume works (kill and restart once). | | 1 GPU-h |
| 4 | Stage 0: new experts on the 10 old sets (merge mode), then combiners_v208 on them; apply rule 4.2; write the Stage 0 table as post hoc. | steps 1 to 3 | about 70 h one stream; about 8 to 12 h on ARC in parallel |
| 5 | **Write and commit docs/FREEZE_v208.md** (outline below). | | none |
| 6 | Run the 11 F chains (simple, MM, CMGL, cache) with `--blind`. | FREEZE_v208 commit | about 95 h one stream; 1.5 to 2 days split |
| 7 | One scoring run: `combiners_v208.py --sets <11 F sets> --test bag`, then the statistics script. Read once. Write docs/F_RESULT_v208.md. | | CPU minutes |
| 8 | Update docs/STORY_v206.md (or a v208 story) and the memory log. | | |

Allowed between step 5 and step 7: fixing crashes only (a code fix that does not change any setting, logged with its commit). Not allowed: changing experts, grids, seeds, combiner, rules, tasks.

Optional speed-up (not recommended): start step 6 before step 5 in blind mode, since the cache does not depend on the combiner choice. It saves about a day,
but the score files then exist before the freeze and only discipline shows they were not read. Prefer the plain order.

### docs/FREEZE_v208.md outline
1. Header: date, commit of this plan, statement that no F fold prediction or score existed (list `artifacts/bench_v208/` contents and `ls` of the F folds folder showing only fold json files).
2. Data: the 11 sets with n, k, classes, feature counts (from counts_fresh_v208.json); label rules 1.2; the contamination caveats of section 0.
3. Library: 10 experts with grids (pointer to run_simple_baselines_v193.spaces and the v206 freeze), seeds, cap, cross-fit seed, bag rule.
4. Combiner: the one picked by rule 4.2, its settings (grid, 1-SE rule, bootstrap test for P7), the Stage 0 table (labelled post hoc), and the reference rows of 4.3.
5. Keep rules F-K1 to F-K3, statistics, and the outcome-to-story mapping of section 5.
6. Code commit hash for expert_cache_v208.py, combiners_v208.py, build_fresh_v208.py, chain and slurm scripts.
7. What is never claimed (carried over from FREEZE_v206, plus: F is not an external cohort; F labels are not the same kind as PAM50).

---

## 7. Risks and honest assessment

Contamination and design risks:
- Section 0 caveats (bank labels used for pretraining and ICL validation; PAAD used in the SIEVE phase). Low risk for classifier ranking, must be disclosed.
- The expanded library and P7 were designed after seeing the sealed failure. F is clean only if the freeze is committed before any F score is read. Keep the git log as proof.
- F is still TCGA: same sequencing centres, same EB++ batch correction, same 450K pipeline. It tests "new cancers and new labels", not "new platform". Reviewers will say so.
- Two tasks per cancer share most patients; the 11 sets are not 11 independent samples. The cancer-level sensitivity test addresses this.
- Label noise: grade is a subjective pathology call (CESC G2 vs G3 and LIHC grade are known to be noisy); TP53 status in PAAD is confounded by low tumour purity
  (wild-type calls are partly missed mutations in low-purity samples) [known TCGA PAAD issue, not checked here]. Expect low scores on these sets; they still test safety.
- THCA histology and THCA CNA are imbalanced (smallest class 35 and 57 of about 480); macro-F1 is driven by the rare class.
- Cost: the 10-expert recipe is about 2 times the 6-expert cost and many times a single model. The paper must report runtime on an exclusive node.

What reviewers will say:
1. "The library was chosen after the sealed failure." Answer: yes, and F is the pre-registered test of that choice.
2. "These are not subtypes." Partly fair for mutation labels; we chose DNA and pathology labels on purpose to avoid circular expression labels.
3. "Is your ensemble just AutoML?" The AutoGluon control from docs/EXTERNAL_AND_METHODS_v207.md becomes more important now; run it on all 21 cohorts.
4. "Where is the external cohort?" Still missing.
5. "Does multi-omics help at all?" The mRNA-only control is still missing.

Breadth after F (5 dev + 5 sealed + 11 F = 21 cohorts, 16 cancers, 3 omics): enough cohorts for a large benchmark. Still missing for a high-impact benchmark paper:
- an outside cohort (CPTAC-3 UCEC frozen-transfer design, docs/EXTERNAL_AND_METHODS_v207.md; GSE39582 mRNA-only arm);
- more published methods (mRNA-only control, DIABLO, AutoGluon, MOFA+ with the projection unit test, Flexynesis), run on all cohorts in the same locked way;
- runtime on one exclusive node for every method and for the ensemble;
- 25 folds on the dev sets (now 10 for most comparisons);
- the inflation measurement for more than MMDynamics.
My view: F turns the paper from "a recipe that failed its sealed test" into either "a recipe that passed a clean second test" or "a benchmark with 21 cohorts and two
honest negative tests". Both are publishable as a benchmark. A method claim at a high-impact level still needs F to pass and the external cohort to agree.
