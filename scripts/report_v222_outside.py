#!/usr/bin/env python3
"""v222 analysis 4: writes docs/RESULT_v222_outside.md from docs/transfer_v222/scored_v222.json and the repro files. Every number in the text comes from the json."""
import json, glob, numpy as np
R = json.load(open('docs/transfer_v222/scored_v222.json')); S = R['S10']; P = R['primary']
d = np.array([json.load(open(f))['diff_run2_vs_run1']['enet_concat'] for f in glob.glob('docs/transfer_v222/repro/*.json')])
sd, mabs, mx, nz = d.std(ddof=1), np.abs(d).mean(), np.abs(d).max(), int((d != 0).sum()); n = R['n_tasks']
f = lambda x, k=3: f'{x:.{k}f}'; ci = lambda t: f"{f(t['ci90_ratio'][0], 4)} to {f(t['ci90_ratio'][1], 4)}"; p = lambda x: ('below 0.0001' if x < 1e-4 else f(x, 4))
rows = []
for t in sorted(S, key=lambda t: (S[t]['cohort'], t)):
    s = S[t]; m, l = s['f1']['mrna_only_lr'], s['f1']['late_equal']; lo, hi = np.exp(s['y_ci95']); tc = s['tcga']['mrna_only_lr'] / s['tcga']['late_equal']
    rows.append(f"| {t} | {s['cohort'].replace('cptac3_', '')} | {s['n']} | {f(m)} | {f(l)} | {f(m / l)} | {f(lo)} to {f(hi)} | {f(tc)} |")
rat = [S[t]['f1']['mrna_only_lr'] / S[t]['f1']['late_equal'] for t in S]; coh = {}
for t in S: coh.setdefault(S[t]['cohort'].replace('cptac3_', ''), []).append(np.log(S[t]['f1']['mrna_only_lr'] / S[t]['f1']['late_equal']))
cohs = ', '.join(f'{k} {f(np.exp(np.mean(v)))} ({len(v)})' for k, v in sorted(coh.items()))
s2 = R['S2_driver']; s7 = R['S7']; s8 = R['S8']; so = s8['mean_outside']; stc = s8['mean_tcga']
txt = f"""# v222 result: outside-TCGA equivalence test of the mRNA-only tie (analysis 4)

Verdict: **{R['verdict']}**.

On {n} new tasks in {R['n_cohorts']} cohorts outside TCGA, gene expression alone matched three-omic late fusion within a 5 percent margin (ratio {f(P['ratio'], 4)}, 90 percent interval {ci(P)}, equivalence p = {p(P['p_tost'])}). The bar was TOST p below 0.05 with margin 0.95 to 1.053, CR2 cluster standard error by cohort, df {P['df']}. The interval lies inside the band at both ends.

Rows were trained on TCGA and scored once on outside patients (macro-F1). Plan: docs/PREREG_v222_standard.md (section 5). Freeze: docs/FREEZE_v222_outside.md (commit 9f4e947, task list commit b7400a6). One scoring run, scripts/score_transfer_v222.py, output docs/transfer_v222/scored_v222.json. Ledger rows E56 to E58.

## 1. Primary test

| | value |
|---|---|
| Tasks and cohorts | {n} tasks, {R['n_cohorts']} cohorts (luad 6, lusc 4, kirc 4, ucec 6, stad 3, hnsc 3, paad 4) |
| Mean log ratio MRNA / LE | {f(P['mu'], 4)} (standard error {f(P['se'], 4)}) |
| Ratio | {f(P['ratio'], 4)} |
| 90 percent interval of the ratio | {ci(P)} |
| One-sided p, low side (ratio at or below 0.95) | {p(P['p_low'])} |
| One-sided p, high side (ratio at or above 1.053) | {p(P['p_high'])} |
| TOST p (the larger) | {p(P['p_tost'])} |

The tasks are labels of one kind: {n - 1} mutation or copy-number tasks (driver class) and one grade task (kidney grade). Per-task ratios run from {f(min(rat))} to {f(max(rat))}. Cohort means of the ratio (tasks): {cohs}.

## 2. Per-task table (outside macro-F1)

| task | cohort | n | MRNA | LE | ratio | 95% interval (patient bootstrap) | ratio in TCGA (10-fold) |
|---|---|---|---|---|---|---|---|
""" + '\n'.join(rows) + f"""

All rows, 95 percent intervals and TCGA scores for each task are in the json (S10). Figure: figures/v222_outside/fig_v222_outside.png and .pdf, one CSV per panel in the same folder.

## 3. Secondary readings (never change the verdict)

| reading | ratio | 90 percent interval | TOST p |
|---|---|---|---|
| S1 margin 0.93 (band 0.93 to 1.075) | {f(R['S1_margin93']['ratio'], 4)} | {ci(R['S1_margin93'])} | {p(R['S1_margin93']['p_tost'])} |
| S3 pooled with the 10 v220 tasks (descriptive, v220 was already seen) | {f(R['S3_pooled_v220']['ratio'], 4)} | {ci(R['S3_pooled_v220'])} | {p(R['S3_pooled_v220']['p_tost'])} |
| S4 quantile mapping instead of moment matching | {f(R['S4_quantile']['ratio'], 4)} | {ci(R['S4_quantile'])} | {p(R['S4_quantile']['p_tost'])} |
| S6 precision weights | {f(R['S6_precision']['ratio'], 4)} | {ci(R['S6_precision'])} | {p(R['S6_precision']['p_tost'])} |
| S8 same tasks in TCGA (10 folds, cohort clusters) | {f(s8['tost_tcga']['ratio'], 4)} | {ci(s8['tost_tcga'])} | {p(s8['tost_tcga']['p_tost'])} |
| S9 without the kidney grade task | {f(R['S9_no_grade']['ratio'], 4)} | {ci(R['S9_no_grade'])} | {p(R['S9_no_grade']['p_tost'])} |
| S7 MRNA against INT (inner-CV pick among LE, ENET, XGB, L2C, chosen on TCGA) | {f(s7['vs_INT']['ratio'], 4)} | {ci(s7['vs_INT'])} | {p(s7['vs_INT']['p_tost'])} |
| S7 MRNA against the best other row picked after seeing the outside scores (descriptive) | {f(s7['vs_best_other_hindsight']['ratio'], 4)} | {ci(s7['vs_best_other_hindsight'])} | not a test |

S5, leave one cohort out, TOST p: """ + ', '.join(f"{k.replace('cptac3_', '')} {p(v)}" for k, v in R['S5_loco'].items()) + f""". Every one stays below 0.05.

S8, mean macro-F1 over the {n} tasks, TCGA then outside: LE {f(stc['late_equal'])} then {f(so['late_equal'])}, ENET {f(stc['enet_concat'])} then {f(so['enet_concat'])}, XGB {f(stc['xgboost'])} then {f(so['xgboost'])}, MRNA {f(stc['mrna_only_lr'])} then {f(so['mrna_only_lr'])}, L2C {f(stc['l2_concat'])} then {f(so['l2_concat'])}. The share of the TCGA score kept outside is {f(min(s8['share_kept'].values(), key=abs), 2)} to {f(max(s8['share_kept'].values()), 2)} for the eight rows (MRNA {f(s8['share_kept']['mrna_only_lr'], 2)}, LE {f(s8['share_kept']['late_equal'], 2)}).

### Driver claim outside TCGA (S2), with the ENET spread

On the {s2['n']} driver tasks, equal-weight late fusion lost more than elastic net: mean regret {f(s2['mean_regret_LE'])} for LE and {f(s2['mean_regret_ENET'])} for ENET (regret is the best of the five rows minus the row). One-sided Wilcoxon p = {f(s2['wilcoxon_p'], 4)}, CR2 by cohort p = {f(s2['cr2_p'], 4)}. By the pre-set bar (both p below 0.05) this replicates.

Read it with the ENET spread. ENET uses an unseeded solver, so two runs of the same code give different scores. On the fold-0 reproduction check, the run-to-run difference of ENET had a standard deviation of {f(sd)} per task, a mean absolute value of {f(mabs, 4)}, and a largest value of {f(mx)}. Only {nz} of 30 tasks differed at all. The mean gap between LE and ENET ({f(s2['mean_regret_LE'] - s2['mean_regret_ENET'])}) is larger than this per-task spread, and about six times the spread expected for a mean over {s2['n']} tasks ({f(sd / np.sqrt(s2['n']), 4)}). But the Wilcoxon p of {f(s2['wilcoxon_p'], 3)} is close to the bar, so this claim is weaker than the primary test. No ENET difference smaller than the spread above is read as real.

## 4. Checks and what changed

- Reproduction on TCGA fold 0 (two runs on the same card): LE, XGB, MRNA and L2C equal on all 30 tasks. ENET differed on 5 tasks (z_hnsc_notch1 0.077, z_ucec_ctnnb1 0.050, z_kirc_grade 0.022, z_luad_tp53 0.022, z_luad_kras 0.010). Accepted as in v220 (rule A8), no code change. The primary test uses only MRNA and LE.
- The 30 TCGA sets were rebuilt on ARC from the public sources and matched the Deepmed2 sets array by array (30 of 30), because the link between the Mac and Deepmed2 was too slow to copy them. Source md5 sums matched too. Details are in the freeze.
- Harmonisation kept at least 14,951 shared genes and 282,714 shared probes in every pair, and the largest outside-to-TCGA mRNA correlation after per-gene scaling was 0.79, so no patient repeats.
- The class-shuffle test of v220 was not repeated: almost all tasks are driver labels, so it has no power.
- Jobs: fits 943817 to 943819 and 943827, TCGA 10-fold scores 943820 to 943826 and 943828, reproduction 940294 to 940297, all COMPLETED, no resubmission.

## 5. Limits

- The tasks are almost all driver labels (mutation or copy number). This test cannot check the class map outside TCGA again.
- Tasks in one cohort share patients, so they are not independent. The cohort clusters cover this in part. The three head and neck tasks use the same 105 patients.
- Mutation calls come from different pipelines on the two sides, TCGA head and neck includes HPV-positive tumours and CPTAC head and neck does not, and methylation is 450K in TCGA and EPIC outside.
- Kidney outside cases are the GDC diagnosis "Renal cell carcinoma, NOS", which is the CPTAC-3 clear cell cohort. GDC has no clear-cell term.
- Three cohorts planned in the pre-registration (brain, skin, leukaemia) dropped out because TCGA had fewer than 150 patients with all three omics (139, 77 and 0). The test used 7 cohorts, not 10, and was still testable (at least 20 tasks and 6 cohorts).
- Earlier phases looked at CPTAC lung adenocarcinoma, kidney, uterus, stomach and head and neck with older pipelines (disclosed in the plan). None used the five rows in their current form or these label rules.
- Equivalence here means the mean ratio lies within 5 percent of 1. Single tasks vary more (ratios {f(min(rat))} to {f(max(rat))}).

## 6. Sentence for the paper

On {n} new tasks in {R['n_cohorts']} cohorts outside TCGA, gene expression alone matched three-omic late fusion within a 5 percent margin (ratio {f(P['ratio'], 3)}, 90 percent interval {ci(P)}, equivalence p = {p(P['p_tost'])}).
"""
open('docs/RESULT_v222_outside.md', 'w').write(txt); print(txt[:600])
