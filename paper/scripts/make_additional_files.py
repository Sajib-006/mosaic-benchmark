#!/usr/bin/env python3
"""Builds Additional file 1 (ledger CSV), Additional file 4 (score tables, xlsx) and the upload copies of the
main figures at 170 mm width. Every value is read from a stored file. Run from anywhere:
    python3 paper/scripts/make_additional_files.py
Additional files 2 and 3 are LaTeX: compile Additional_file_2.tex and Additional_file_3.tex in paper/additional_files/."""
from pathlib import Path
import csv, json, re
import pandas as pd, fitz
P = Path(__file__).resolve().parents[1]; R = P.parent; OUT = P / 'additional_files'
Z = R / 'docs'

# Additional file 1: trimmed ledger, markdown table to CSV
rows = [[c.strip() for c in l.strip().strip('|').split('|')] for l in (Z / 'EXPERIMENT_LEDGER.md').read_text().splitlines() if l.startswith('|')]
rows = [r for r in rows if not set(''.join(r)) <= set('-')]
# the two pilots that their own rules stopped, added after the v223 row (hashes from docs/*.hash, result commits from the git log of the release)
glog = (Z / 'GIT_LOG.txt').read_text().splitlines()
def pilot(ver, test, rules, ids, extra=''):
    h = (R / f'docs/FREEZE_{ver}_pilot.hash').read_text().split()[0]; c = next(l.split()[0] for l in glog if f'{ver} pilot result' in l)
    return [ver, test, f'Stopped by its rules ({rules}){extra}', ids, f'RESULT_{ver}_pilot.md', f'freeze sha256 {h}; result commit {c}']
rows = [x for x in rows if x[0] not in ('v225', 'v227') and not x[1].startswith('Three early biology')]   # added below, also when the ledger already has them
i = next(k for k, x in enumerate(rows) if x[0] == 'v213') + 1
rows.insert(i, ['v213', 'Three early biology checks (glioma, CPTAC-3 endometrial, MSKCC prostate)', 'Glioma and endometrial checks passed. Prostate check failed: AUROC 0.90 (bar 0.95), ERG-high group 39.3% (bar 40 to 60%)', 'none', 'BIO_FINDINGS_v212.md', 'none'])
i = next(k for k, x in enumerate(rows) if x[0] == 'v223') + 1
rows[i:i] = [pilot('v225', 'Pilot of a protein layer test in CPTAC cohorts, 48 tasks', 'K1, K2, K4', 'E73, E74, E75, E76', ', main test not run, no claim'),
             pilot('v227', 'Pilot of the planted-signal test, 8 labels', 'K1, K2', 'E88, E89, E90, E91, E92', ', design changed before the main test (v228), no claim')]
with open(OUT / 'Additional_file_1.csv', 'w', newline='') as f: csv.writer(f).writerows(rows)

# Additional file 4: task and score tables
def plain(s):
    s = re.sub(r'\\citep\{[^}]*\}', '', s)
    s = re.sub(r'\\(emph|textbf|texttt)\{([^{}]*)\}', r'\2', s)
    for a, b in [('\\_', '_'), ('\\%', '%'), ('\\times', ' x '), ('\\gamma', 'gamma'), ('\\in ', 'in '), ('\\{', '{'), ('\\}', '}'), ('$', ''), ('~', ' ')]: s = s.replace(a, b)
    return re.sub(r'\s+', ' ', s.replace('^{', '^').replace('{', '').replace('}', '')).strip()
def tex_table(path, label):
    s = path.read_text(); i = s.index('\\label{%s}' % label); body = s[s.index('\\midrule', i) + 8:s.index('\\bottomrule', i)]
    out, group = [], ''
    for line in body.splitlines():
        m = re.match(r'\\multicolumn\{\d+\}\{l\}\{\\emph\{(.*)\}\}', line.strip())
        if m: group = plain(m.group(1)); continue
        if '&' in line: out.append([group] + [plain(c) for c in line.strip().removesuffix('\\\\').split('&')])
    return out
tasks = pd.DataFrame(tex_table(P / 'sections/results_design.tex', 'tab:tasks'), columns=['group', 'task', 'label', 'n', 'classes (patients)'])
clf = pd.DataFrame([r[1:] for r in tex_table(P / 'sections/methods.tex', 'tab:methods')], columns=['classifier', 'kind', 'input', 'tuning'])
m = (P / 'sections/methods.tex').read_text()
grids = pd.DataFrame([[plain(a).rstrip('.'), plain(b).lstrip(': ')] for a, b in re.findall(r'^\\item \\textbf\{([^}]*(?:\{[^}]*\})?[^}]*)\}(.*)$', m, re.M)], columns=['classifier', 'grid']).head(len(clf))

v222 = json.load(open(Z / 'transfer_v222/scored_v222.json'))
out_rows = []
for task, d in v222['S10'].items():
    for row, f1 in d['f1'].items():
        lo, hi = d['ci95'].get(row, [None, None])
        out_rows.append([task, d['cohort'], d['class'], d['n'], row, f1, lo, hi, d['tcga'].get(row)])
outside = pd.DataFrame(out_rows, columns=['task', 'cohort', 'class', 'n_outside', 'row', 'macro_f1_outside', 'ci95_low', 'ci95_high', 'macro_f1_tcga'])

A = R / 'artifacts/stats_v218'; N = P / 'numbers'

# labels, patient counts and class sizes of the tasks that have no other sheet
def cls(d): return ', '.join(f'{k.strip()} {v}' for k, v in d.items())
other = []
TL = json.load(open(Z / 'mech_v217/task_list_v217_a1.json'))['kept']
for t in TL: other.append(['new panel (TCGA)', t['task'], t['cancer'], t['source'], t['n_final'], cls(t['classes_final'])])
C22 = json.load(open(R / 'docs/transfer_v222/labels/counts_v222.json'))
for k in v222['S10']:
    c = C22[k]; other.append(['outside equivalence test', k, c['cohort'], f"{c['gene']} ({c['kind']})", c['n'], cls(c['final'])])
V20 = json.load(open(R / 'artifacts/transfer_v220_scored/scored_v220.json')); C20 = json.load(open(R / 'docs/transfer_v220/counts_v220.json'))
LAB = {'x_ucec_sub': 'genomic subtype', 'x_stad_msi': 'microsatellite instability', 'x_hnsc_cdkn2a': 'CDKN2A deletion', 'x_hnsc_sox2': 'SOX2 amplification', 'x_hnsc_ccnd1': 'CCND1 amplification',
       'x_paad_cdkn2a': 'CDKN2A deletion', 'x_ucec_grade': 'grade', 'x_stad_grade': 'grade', 'x_hnsc_grade': 'grade', 'x_paad_grade': 'grade', 'y_coad_cit': 'genomic subtype (GSE39582)',
       'y_coad_cptac2': 'microsatellite instability (CPTAC-2)', 'y_stad_acrg': 'molecular subtype (ACRG)', 'y_stad_lauren_acrg': 'Lauren type (ACRG)', 'y_stad_grade_acrg': 'grade (ACRG)',
       'y_brca_lob_metabric': 'ductal against lobular (METABRIC)', 'y_lgg_cgga_grade': 'grade (CGGA)', 'y_lgg_idh_cgga': 'IDH mutation (CGGA)', 'y_lgg_codel_cgga': '1p/19q codeletion (CGGA)'}
for group, ids in [('earlier transfer check', V20['T3']), ('mRNA-only tier', V20['T1'])]:
    for k in ids: other.append([group, k, V20['S3'][k]['cohort'] if group == 'mRNA-only tier' else 'cptac3_' + k.split('_')[1], LAB[k], C20[k]['n'], cls(C20[k]['final'])])
tasks_other = pd.DataFrame(other, columns=['group', 'task', 'cohort or cancer', 'label', 'patients', 'class sizes'])
sheets = [
    ('tasks', 'TCGA benchmark tasks', tasks),
    ('tasks_other', 'Labels, patient counts and class sizes of the new panel, outside, earlier transfer and mRNA-only tier tasks', tasks_other),
    ('classifiers', 'Classifiers', clf),
    ('grids', 'Settings searched by each classifier', grids),
    ('scores_per_task', 'Scores per task and row from stored predictions (design, held-out and first panel tasks)', pd.read_csv(A / 'a3_row_metrics.csv')),
    ('best_of_11', 'Best of the 11 classifiers per task', pd.read_csv(N / 'winners_11classifiers.csv')),
    ('panel_scores', 'Expanded panel: scores of the five rows', pd.read_csv(R / 'docs/RESULT_v217_mechanism_panel_per_task.csv')),
    ('corrected_tests', 'Best row against late fusion: corrected t-test and null test', pd.read_csv(A / 'a2_tests.csv')),
    ('mrna_vs_fusion_tcga', 'mRNA-only against late fusion per TCGA task', pd.read_csv(N / 'mrna_vs_le.csv')),
    ('mean_regret', 'Mean regret and standard error by task group and row', pd.read_csv(N / 'regret_by_group_row.csv')),
    ('outside_scores', 'Outside equivalence test: scores per task and row with 95% patient-bootstrap intervals', outside),
    ('outside_ratio', 'Outside equivalence test: mRNA-only over late fusion per task with 95% intervals', pd.read_csv(R / 'figures/v222_outside/panel_a.csv')),
]
with pd.ExcelWriter(OUT / 'Additional_file_4.xlsx', engine='openpyxl') as w:
    pd.DataFrame([[n, t] for n, t, _ in sheets], columns=['sheet', 'content']).to_excel(w, sheet_name='index', index=False)
    for n, _, df in sheets: df.to_excel(w, sheet_name=n, index=False)
    for ws in w.book.worksheets:
        ws.freeze_panes = 'A2'
        for col in ws.columns:
            ws.column_dimensions[col[0].column_letter].width = min(60, max(10, max(len(str(c.value or '')) for c in col) + 2))
print({n: len(df) for n, _, df in sheets}, 'ledger rows', len(rows) - 1)

# Upload copies of the main figures, 170 mm wide, numbered as in the article
W = 170 / 25.4 * 72
for i, name in enumerate(['fig1', 'fig2', 'fig3', 'fig_frontier', 'fig4', 'fig5', 'fig6'], 1):
    src = fitz.open(P / 'figures' / f'{name}.pdf'); r = src[0].rect; s = W / r.width
    doc = fitz.open(); pg = doc.new_page(width=W, height=r.height * s); pg.show_pdf_page(pg.rect, src, 0)
    doc.save(P / 'figures/upload' / f'Fig{i}.pdf', garbage=4, deflate=True)
    sizes = [sp['size'] for b in src[0].get_text('dict')['blocks'] for l in b.get('lines', []) for sp in l['spans'] if sp['text'].strip()]
    print(f'Fig{i} from {name}: width {r.width * 25.4 / 72:.1f} mm -> 170, height {r.height * s * 25.4 / 72:.1f} mm, smallest text {min(sizes) * s if sizes else 0:.2f} pt')
