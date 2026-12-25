#!/usr/bin/env python3
"""v220: writes docs/RESULT_v220_transfer.md from scored_v220.json. Verdict first. Usage: python3 report_v220.py SCORED_JSON OUT_MD [FIG_PATH]"""
import sys, json
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent)); import tasks_v220 as TK
R = json.loads(Path(sys.argv[1]).read_text()); out = Path(sys.argv[2]); fig = sys.argv[3] if len(sys.argv) > 3 else 'figures/v220/fig_v220.png'
T3, T1, per = R['T3'], R['T1'], R['tasks']; P = R['primary']; nm = TK.ROWNAME; f = lambda x: f'{x:.3f}'
cls = {t: TK.T[t]['cls'] for t in T3}; v = R['verdict']; L = []
if v == 'HOLDS OUTSIDE TCGA':
    sent = f"Trained on TCGA and scored once on 4 outside cohorts, the row named by the label class had lower regret than under shuffled classes (p = {P['p']:.4f}, {len(T3)} tasks)."
elif v == 'NOT SHOWN OUTSIDE TCGA':
    sent = f"Outside TCGA the class-named row was not better than shuffled classes (p = {P['p']:.4f}, {len(T3)} tasks; power about 0.2 to 0.6)."
else: sent = 'The primary test is not testable under the pre-registered rule. Only the per-task table and the transfer losses are reported.'
L += [f'# v220 result: outside-cohort transfer', '', f'Verdict: **{v}**.', '', sent, '']
if P:
    L += [f"Mean regret of the named row {P['T']:.4f}; mean over {P['n_shuffles']:,} distinct class shuffles {P['mean_shuffled']:.4f}; one-sided exact p = {P['p']:.4f} (bar: p below 0.05). "
          f"This is a transfer check on {len(T3)} tasks in 4 cohorts, never called a confirmation. The TCGA claim (v217, p 0.00036) stands as a TCGA result "
          + ('and this test adds outside support.' if v == 'HOLDS OUTSIDE TCGA' else 'and the abstract does not say the rule transfers.'), '']
L += ['Rows were trained on TCGA and scored once on outside patients (macro-F1). Prereg: docs/PREREG_v220_transfer.md; freeze: docs/FREEZE_v220.md.', '', '## 1. Per-task table (T3, outside macro-F1)', '',
      '| task | class | cohort | n | named row | LE | ENET | XGB | MRNA | L2C | best row | regret of named row | named row in TCGA |', '|---|---|---|---|---|---|---|---|---|---|---|---|---|']
for t in sorted(T3, key=lambda t: (cls[t], t)):
    s = per[t]['f1']; m = TK.MAP[cls[t]]; best = max(TK.ROWS, key=lambda r: s[r])
    L.append(f"| {t} | {cls[t]} | {TK.T[t]['cohort']} | {per[t]['n']} | {nm[m]} | " + ' | '.join(f(s[r]) for r in TK.ROWS) + f" | {nm[best]} | {s[best] - s[m]:.3f} | {f(per[t]['tcga'][m])} |")
L += ['', 'Bootstrap 95 percent intervals (10,000 resamples of outside patients, seed 2026) for every row and for the named row against the best other row are in `artifacts/transfer_v220_scored/scored_v220.json` (S10).', '',
      '## 2. Transfer loss per row (S1)', '', 'Mean macro-F1 over the T3 tasks in TCGA (folds 0 to 9) and outside, and the share of the TCGA score that is kept outside.', '',
      '| row | TCGA | outside | share kept | Wilcoxon p (TCGA vs outside) |', '|---|---|---|---|---|']
for r in TK.ROWS:
    a = np.mean([per[t]['tcga'][r] for t in T3]); b = np.mean([per[t]['f1'][r] for t in T3])
    L.append(f"| {nm[r]} | {f(a)} | {f(b)} | {b / a:.2f} | {R['S1']['wilcoxon_p'][r]:.4f} |")
L += ['', f"Friedman test across the five rows on the loss: p = {R['S1']['friedman_p']:.4f} (does one row lose more than the others).", '']
import glob
rj = [json.loads(Path(f).read_text()) for f in sorted(glob.glob(str(Path(__file__).parent.parent / 'docs/transfer_v220/repro/*.json')))]
rj = [j for j in rj if isinstance(j.get('shared'), dict)]
if rj:
    L += [f'Feature-intersection cost inside TCGA (fold 0 of {len(rj)} T3 sets, full features vs only the features shared with the cohort), mean macro-F1:', '', '| row | full | shared only | share kept |', '|---|---|---|---|']
    for r in TK.ROWS:
        a = np.mean([j['full']['f1'][r] for j in rj]); b = np.mean([j['shared']['f1'][r] for j in rj]); L.append(f'| {nm[r]} | {a:.3f} | {b:.3f} | {b / a:.2f} |')
    L.append('')
S2 = R['S2']
L += ['## 3. mRNA-only tie (S2)', '', f"Gap between MRNA and late fusion (LE) on the T3 tasks: mean absolute gap outside {abs(S2['mean_D_outside']):.3f} ({'MRNA higher' if S2['mean_D_outside'] > 0 else 'LE higher'}), in TCGA {abs(S2['mean_D_tcga']):.3f} ({'MRNA higher' if S2['mean_D_tcga'] > 0 else 'LE higher'}). "
      f"95 percent bootstrap interval over tasks for the outside gap: {S2['ci'][0]:.3f} to {S2['ci'][1]:.3f}. Rule: the tie holds if the mean gap is within 0.02 and the interval contains 0. **Tie {'holds' if S2['holds'] else 'does not hold'} outside TCGA.**", '',
      '| class | gap MRNA vs LE outside | gap in TCGA |', '|---|---|---|']
for c, d in S2['by_class'].items(): L.append(f"| {c} | {d['outside']:.3f} | {d['tcga']:.3f} |")
L += ['', f"MRNA against the best of the other four rows, outside: mean gap {abs(S2['mean_mrna_minus_best_other_outside']):.3f} ({'MRNA above' if S2['mean_mrna_minus_best_other_outside'] > 0 else 'best other row above'}).", '',
      '## 4. mRNA-only tier (T1, descriptive)', '', '| task | cohort | platform | TCGA | outside | share kept |', '|---|---|---|---|---|---|']
for t, d in R['S3'].items(): L.append(f"| {t} | {d['cohort']} | {d['platform']} | {f(d['tcga'])} | {f(d['outside'])} | {d['outside'] / d['tcga']:.2f} |")
rs = [d['outside'] / d['tcga'] for d in R['S3'].values() if d['platform'] == 'rnaseq']; ar = [d['outside'] / d['tcga'] for d in R['S3'].values() if d['platform'] == 'array']
L += ['', f"Mean share kept: RNA-seq cohorts {np.mean(rs):.2f} (n = {len(rs)}), array cohorts {np.mean(ar):.2f} (n = {len(ar)})." if rs and ar else '', '', '## 5. Other secondary checks (never change the verdict)', '']
S4 = R['S4']; L += ['S4, mean outside regret: ' + ', '.join(f"{k} {v:.4f}" for k, v in S4.items()) + '. The inner-CV pick and always using MRNA were as good as the map, so the map is not claimed to beat cross-validation.']
if 'p' in R.get('S5', {}): L += [f"S5, UCEC subtype task replaced by MSI vs rest on {R['S5']['n']} UCEC cases: mean regret {R['S5']['T']:.4f}, shuffled mean {R['S5']['mean_shuffled']:.4f}, p = {R['S5']['p']:.4f}."]
S6 = R.get('S6', {})
if S6.get('quantile'): L += [f"S6, quantile mapping instead of moment matching: mean regret {S6['quantile']['T']:.4f}, shuffled mean {S6['quantile']['mean_shuffled']:.4f}, p = {S6['quantile']['p']:.4f}."]
if S6.get('without_design_tasks'): L += [f"S6, without the two design-set tasks (descriptive): mean regret {S6['without_design_tasks']['T']:.4f}, shuffled mean {S6['without_design_tasks']['mean_shuffled']:.4f}, exact p = {S6['without_design_tasks']['p']:.4f}."]
S7 = R['S7']; L += [f"S7, rank agreement of the five rows between TCGA and outside: mean Spearman rho {S7['mean']:.2f}; {S7['positive']} tasks positive, {S7['negative']} negative; sign test p = {S7['sign_test_p']:.3f}."]
if 'S8' in R: L += [f"S8, named row best or within 0.02 of best: outside {R['S8']['outside']:.2f}, TCGA (same tasks) {R['S8']['tcga']:.2f}, mean under shuffled classes {R['S8']['shuffled_mean']:.2f}."]
L += ['S9, leave-one-cohort-out p: ' + ', '.join(f"{k} {('%.4f' % v) if not isinstance(v, str) else v}" for k, v in R['S9'].items()) + '.', '', f'Figure: `{fig}` (CSV behind each panel in figures/v220/).', '',
      '## 6. Limits that apply to every number above', '', '- Only 10 tasks in 4 cohorts can test the claim, and four of them share the same head and neck patients. Power was 0.2 to 0.6.',
      '- Both epigenetic tasks are MSI related and come from design sets that helped build the class map.', '- Copy number labels come from a different caller than the TCGA labels. Grade is read by different pathologists.',
      '- In TCGA, 92 of 255 grade 3 UCEC cases are serous, clear cell or mixed; the CPTAC cases are all endometrioid.', '- Methylation is 450K legacy beta in TCGA and SeSAMe EPIC beta outside; part of any methylation loss may be processing.',
      '- Run-to-run and device scale: in the reproduction check the ENET row moved by about 0.007 on a 3-class set between devices, and XGB by 0.01 to 0.08 between CPU and cuda (PREREG A8). Small ENET or XGB differences are read with this in mind.',
      '- Several outside cohorts were used in earlier phases with older models (PREREG section 2.5).', '']
out.write_text('\n'.join(L)); print('wrote', out)
