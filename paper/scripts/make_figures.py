#!/usr/bin/env python3
"""Builds the six main figures of the paper from the CSV and JSON files named in docs/STORY_LOCK_v224.md section 4.
Run from anywhere: python3 paper/scripts/make_figures.py. Output: paper/figures/fig1.pdf ... fig6.pdf (and .png). Arial, 7 pt text."""
from pathlib import Path
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Rectangle
R = Path(__file__).resolve().parents[2]; F = R / 'figures'; OUT = R / 'paper/figures'; OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'axes.titlesize': 7.5, 'axes.labelsize': 7, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5,
                     'legend.fontsize': 6.5, 'axes.linewidth': 0.6, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False,
                     'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'lines.linewidth': 1.0})
BLUE, ORANGE, GREEN, PURPLE, GREY, GOLD, RED = '#0072B2', '#D55E00', '#009E73', '#CC79A7', '#8c8c8c', '#E69F00', '#B2182B'
CLS = {'driver': ORANGE, 'epigenetic': PURPLE, 'expression': GREEN, 'other': GREY}
W = 6.55   # inches, so that the saved figure is not wider than 170 mm
FN = json.load(open(R / 'paper/numbers/figure_numbers.json'))   # numbers written by bench_numbers.py
_LET = {}
def letter(ax, s, dx=None, dy=None): _LET.setdefault(ax.figure, []).append((ax, s))
def place_letters(fig):
    items = _LET.pop(fig, [])
    if not items: return
    fig.canvas.draw(); r = fig.canvas.get_renderer(); W_, H_ = fig.get_size_inches() * fig.dpi; pad = 2 / 25.4 * fig.dpi
    box = []
    for ax, s in items:
        tb = ax.get_tightbbox(r); t = ax.title.get_window_extent(r); p = ax.get_window_extent(r)
        x0 = min(tb.x0, t.x0) if ax.get_title() else tb.x0
        y = (t.y0 + t.y1) / 2 if ax.get_title() else p.y1
        box.append((s, x0, y, p.x0))
    for s, x0, y, px in box:
        col = min(b[1] for b in box if abs(b[3] - px) < 0.04 * W_)
        fig.text((col - pad) / W_, y / H_, s, fontsize=9, fontweight='bold', va='center', ha='right')
def title(ax, s): ax.set_title(s, loc='center', pad=3)
def save(fig, name): place_letters(fig); fig.savefig(OUT / f'{name}.pdf', bbox_inches='tight'); fig.savefig(OUT / f'{name}.png', dpi=200, bbox_inches='tight'); plt.close(fig)
def band(ax, horiz=True):
    (ax.axhspan if horiz else ax.axvspan)(0.95, 1 / 0.95, color='#e8e8e8', zorder=0, lw=0); (ax.axhline if horiz else ax.axvline)(1, color='#555', lw=0.6, ls='--', zorder=1)

# ------------------------------------------------------------------ Fig 1 study design
def fig1():
    fig = plt.figure(figsize=(W, 6.3)); gs = fig.add_gridspec(3, 1, height_ratios=[1.55, 0.9, 1.05], hspace=0.28)
    def box(ax, x, y, w, h, txt, fc='#f3f3f3', ec='#555', fs=6.5, bold=False):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle='round,pad=0.005,rounding_size=0.01', fc=fc, ec=ec, lw=0.6))
        ax.text(x + w / 2, y + h / 2, txt, ha='center', va='center', fontsize=fs, fontweight='bold' if bold else 'normal', linespacing=1.25)
    ax = fig.add_subplot(gs[0]); ax.axis('off'); ax.set_xlim(0, 1); ax.set_ylim(0, 1); letter(ax, 'a', 0, 1.0); title(ax, 'Tasks and cohorts')
    ax.text(0.17, 0.93, 'TCGA and ROSMAP tasks (training and test)', ha='center', fontweight='bold'); ax.text(0.72, 0.93, 'Cohorts outside TCGA (scored once)', ha='center', fontweight='bold')
    box(ax, 0.01, 0.62, 0.32, 0.24, '42 benchmark tasks\n16 design, 11 held-out, 15 panel', '#dbe9f5', BLUE)
    box(ax, 0.01, 0.33, 0.32, 0.22, '23 new panel tasks\nclass map fixed before they were built', '#dbe9f5', BLUE)
    box(ax, 0.01, 0.04, 0.32, 0.22, '30 task sets rebuilt in TCGA\nsame labels as the 30 outside tasks', '#dbe9f5', BLUE)
    box(ax, 0.43, 0.62, 0.54, 0.24, '30 tasks, 7 CPTAC-3 cohorts (primary test)\n' + ', '.join(f'{k.replace("cptac3_", "").upper()} {v}' for k, v in sorted(FN['cohort_counts'].items())), '#fbe5d6', ORANGE)
    box(ax, 0.43, 0.33, 0.54, 0.22, '10 earlier tasks, 4 CPTAC-3 cohorts\nHNSC, PAAD, STAD, UCEC (class rule transfer check)', '#fbe5d6', ORANGE)
    box(ax, 0.43, 0.04, 0.54, 0.22, '9 mRNA-only tasks, 5 cohorts\nGSE39582, ACRG, METABRIC, CGGA, CPTAC-2', '#fbe5d6', ORANGE)
    for y in (0.74, 0.44, 0.15): ax.add_patch(FancyArrowPatch((0.34, y), (0.42, y), arrowstyle='-|>', mutation_scale=7, lw=0.7, color='#555'))
    ax = fig.add_subplot(gs[1]); ax.axis('off'); ax.set_xlim(0, 1); ax.set_ylim(0, 1); letter(ax, 'b', 0, 1.0); title(ax, 'Study protocol')
    st = [('Held-out\ntasks', 'v208\ncommit 7f7cd88'), ('Mechanism\npanel', 'v217\ncommit 457d569'), ('Outside\ncheck', 'v220\nplan 78ece9c'), ('Training size,\nmissing omics,\nDIABLO', 'v222\ncommit 5337e36'), ('Outside\nequivalence test', 'v222\ncommit 9f4e947'), ('Readability\ntest', 'v228\ncommit d8fe09f')]
    for i, (a, b) in enumerate(st):
        x = 0.01 + i * 0.167; box(ax, x, 0.42, 0.138, 0.4, a, '#eef5ea', GREEN); ax.text(x + 0.069, 0.22, 'freeze ' + b, ha='center', va='center', fontsize=6, color='#333')
        if i < 5: ax.add_patch(FancyArrowPatch((x + 0.143, 0.62), (x + 0.165, 0.62), arrowstyle='-|>', mutation_scale=7, lw=0.7, color='#555'))
    ax.text(0.5, 0.02, 'In every stage the plan, the task list and the pass bars were committed first. Each test was scored in one run.', ha='center', fontsize=6.5, color='#333')
    ax = fig.add_subplot(gs[2]); ax.axis('off'); ax.set_xlim(0, 1); ax.set_ylim(0, 1); letter(ax, 'c', 0, 1.0); title(ax, 'Classifiers')
    simple = ['Late fusion\n(LE)', 'Stacked\nlate fusion', 'L2 logistic\n(L2C)', 'Elastic net\n(ENET)', 'XGBoost\n(XGB)', 'RBF SVM', 'mRNA-only\n(MRNA)']
    deep = ['MMDynamics', 'MOGONET', 'CMGL', 'TabPFN-Wide']
    for i, s in enumerate(simple): box(ax, 0.008 + (i % 4) * 0.156, 0.58 - (i // 4) * 0.34, 0.138, 0.26, s, '#f3f3f3', '#555', 6.2)
    ax.text(0.01, 0.97, 'Seven tuned simple models', fontweight='bold', va='top')
    ax.text(0.645, 0.97, 'Four deep models and DIABLO', fontweight='bold', va='top')
    for i, s in enumerate(deep + ['DIABLO']): box(ax, 0.645 + (i % 3) * 0.119, 0.58 - (i // 3) * 0.34, 0.105, 0.26, s, '#f9ecf3', PURPLE, 6.2)
    ax.text(0.01, 0.0, 'Rows used in the later stages: LE, ENET, XGB, MRNA and L2C. All rows share the same folds and a budget of 20 settings.', fontsize=6.5, color='#333')
    save(fig, 'fig1')

# ------------------------------------------------------------------ Fig 2 equivalence
def task_class(t):
    if t.startswith('d_'): return 'driver'
    return None
def fig2():
    m = pd.read_csv(R / 'paper/numbers/mrna_vs_le.csv'); pan = pd.read_csv(R / 'docs/RESULT_v217_mechanism_panel_per_task.csv')
    mt = {'m_hnsc_ccnd1': 'driver', 'm_blca_cdkn2a': 'driver', 'm_prad_pten': 'driver', 'm_lihc_myc': 'driver', 'm_lgg_tert': 'driver', 'm_lgg_idh': 'epigenetic', 'm_pcpg_meth': 'epigenetic',
          'm_thca_meth': 'epigenetic', 'm_lihc_meth': 'epigenetic', 'm_hnsc_meth': 'epigenetic', 'm_blca_pap': 'expression', 'm_prad_gleason': 'expression', 'm_kirp_type': 'expression',
          'm_hnsc_grade': 'expression', 'm_thca_mrna': 'expression'}
    m['cls'] = [mt.get(t, 'driver' if t.startswith('d_') else 'other') for t in m.task]; m = m.sort_values('ratio').reset_index(drop=True)
    S = json.load(open(R / 'docs/transfer_v222/scored_v222.json')); dv = pd.read_csv(R / 'paper/numbers/derived_v224.csv').set_index('name').value
    fig = plt.figure(figsize=(W, 6.0)); gs = fig.add_gridspec(2, 6, hspace=0.75, wspace=2.0, height_ratios=[1, 1.05])
    ax = fig.add_subplot(gs[1, 0:2]); letter(ax, 'c'); title(ax, 'Inside TCGA')
    band(ax, True)
    for c in ['driver', 'epigenetic', 'expression', 'other']:
        s = m[m.cls == c]; ax.scatter(s.index, s.ratio, s=9, color=CLS[c], label={'other': 'no class set'}.get(c, c), zorder=3, lw=0)
    ax.set_xlabel('Task (sorted)'); ax.set_ylabel('mRNA-only / late fusion'); ax.legend(frameon=False, loc='upper left', ncol=1, handletextpad=0.2, fontsize=6)
    ax.set_xticks([]); ax.set_ylim(0.82, 1.27)
    ax = fig.add_subplot(gs[0, 0:2]); letter(ax, 'a'); title(ax, 'Outside TCGA')
    a = pd.read_csv(F / 'v222_outside/panel_a.csv').sort_values(['cohort', 'ratio_mrna_over_le']).reset_index(drop=True)
    band(ax, False); cm = {c: i for i, c in enumerate(sorted(a.cohort.unique()))}; cols = [BLUE, GOLD, GREEN, PURPLE, ORANGE, '#56B4E9', GREY]
    for i, r in a.iterrows():
        c = cols[cm[r.cohort]]; ax.plot([r.ci95_low, r.ci95_high], [i, i], color=c, lw=0.7); ax.scatter(r.ratio_mrna_over_le, i, s=8, color=c, zorder=3, lw=0)
    for c, i in cm.items(): ax.scatter([], [], color=cols[i], s=8, label=c.replace('cptac3_', '').upper())
    ax.legend(frameon=False, ncol=3, loc='upper center', bbox_to_anchor=(0.45, -0.2), fontsize=6.2, handletextpad=0.1, columnspacing=0.6); ax.set_yticks([]); ax.set_xlabel('mRNA-only / late fusion (95% interval)'); ax.set_xlim(0.78, 1.45); ax.set_ylim(-1, 30)
    ax = fig.add_subplot(gs[0, 3:6]); letter(ax, 'b'); title(ax, 'Equivalence test')
    pb = pd.read_csv(F / 'v222_outside/panel_b.csv')
    rows = [('Primary, 30 tasks', S['primary']['ratio'], *S['primary']['ci90_ratio'], 'k')]
    for _, r in pb.iterrows():
        if r.analysis.startswith('Primary'): continue
        rows.append(((r.analysis.split(' (')[0] if 'S' in r.analysis[-5:] else r.analysis).replace('With v220 tasks', 'With the 10 earlier tasks'), r.ratio, r.ci90_low, r.ci90_high, BLUE))
    rows.append((f"Macro-F1 at least 0.65 (post hoc)", dv['outside_tie_f1_0.65_ratio'], dv['outside_tie_f1_0.65_lo'], dv['outside_tie_f1_0.65_hi'], BLUE))
    v = S['S7']['vs_INT']; rows.append(('Against the cross-validation pick', v['ratio'], *v['ci90_ratio'], BLUE))
    h = S['S7']['vs_best_other_hindsight']; rows.append(('Best of four rows (hindsight)', h['ratio'], *h['ci90_ratio'], GREY))
    band(ax, False)
    for i, (n, r, lo, hi, c) in enumerate(rows[::-1]):
        ax.plot([lo, hi], [i, i], color=c, lw=1.2); ax.scatter(r, i, s=14, color=c, zorder=3, lw=0)
    ax.set_yticks(range(len(rows))); ax.set_yticklabels([r[0] for r in rows[::-1]], fontsize=6.3); ax.set_xlabel('Ratio (90% interval)'); ax.set_xlim(0.93, 1.07)
    ax = fig.add_subplot(gs[1, 2:4]); letter(ax, 'd'); title(ax, 'TCGA against outside')
    c = pd.read_csv(F / 'v222_outside/panel_c.csv'); ax.plot([0.9, 1.2], [0.9, 1.2], color='#555', lw=0.6, ls='--'); ax.scatter(c.ratio_tcga, c.ratio_outside, s=9, color=BLUE, lw=0)
    ax.set_xlabel('Ratio in TCGA (10 folds)'); ax.set_ylabel('Ratio outside'); ax.set_xlim(0.93, 1.1); ax.set_ylim(0.91, 1.19)
    ax = fig.add_subplot(gs[1, 4:6]); letter(ax, 'e'); title(ax, 'Score kept outside TCGA')
    d = pd.read_csv(F / 'v222_outside/panel_d.csv').sort_values('mean_share_kept'); ax.errorbar(d.mean_share_kept, range(len(d)), xerr=d.se, fmt='o', ms=3, color=BLUE, lw=0.7, capsize=1.5)
    ax.set_yticks(range(len(d))); ax.set_yticklabels(d.row.replace({'STACK': 'Stacked LE', 'BEST': 'Best simple'}), fontsize=6); ax.axvline(1, color='#555', lw=0.6, ls='--'); ax.set_xlabel('Share of TCGA score kept'); ax.set_xlim(0.9, 1.06)
    save(fig, 'fig2')

# ------------------------------------------------------------------ Fig 3 sizes and missing omics
def fig3():
    fig = plt.figure(figsize=(W, 5.6)); gs = fig.add_gridspec(2, 2, hspace=0.5, wspace=0.42)
    t = pd.read_csv(F / 'v222/curves_panelA_tost_by_size.csv'); ax = fig.add_subplot(gs[0, 0]); letter(ax, 'a'); title(ax, 'Tie by training size')
    band(ax, True); ax.errorbar(t['size'] * 100, t.ratio, yerr=[t.ratio - t.lo90, t.hi90 - t.ratio], fmt='o-', color=BLUE, ms=3.5, capsize=2, lw=0.9)
    for _, r in t.iterrows(): ax.text(r['size'] * 100, 1.075, 'tie' if r.p < 0.05 else 'open', ha='center', fontsize=6, color=GREEN if r.p < 0.05 else RED)
    ax.set_xscale('log'); ax.set_xticks([10, 25, 50, 75, 100]); ax.set_xticklabels(['10', '25', '50', '75', '100']); ax.set_xlabel('Training data kept (%)'); ax.set_ylabel('Ratio (90% interval)'); ax.set_ylim(0.96, 1.09); ax.text(0.02, 0.04, 'tie: shown, open: not settled', transform=ax.transAxes, fontsize=6)
    b = pd.read_csv(F / 'v222/curves_panelB_rows_vs_best_simple.csv'); dp = pd.read_csv(F / 'v222/curves_panelC_deep_vs_best_simple.csv')
    ax = fig.add_subplot(gs[0, 1]); letter(ax, 'b'); title(ax, 'Against the CV-picked simple model')
    lab = {'late_equal': 'LE', 'mrna_only_lr': 'MRNA', 'enet_concat': 'ENET', 'xgboost': 'XGB', 'l2_concat': 'L2C'}; cl = {'late_equal': BLUE, 'mrna_only_lr': ORANGE, 'enet_concat': GREEN, 'xgboost': GOLD, 'l2_concat': GREY}
    for k, n in lab.items():
        s = b[b.method == k].groupby('size').ratio_to_best_simple.mean(); ax.plot(s.index * 100, s.values, '-o', ms=2.5, color=cl[k], label=n)
    ds = {'mmdynamics': 'MMDynamics', 'tabpfnwide': 'TabPFN-Wide', 'cmgl': 'CMGL'}
    for k, n in ds.items():
        s = dp[dp.method == k].groupby('size').ratio.mean(); ax.plot(s.index * 100, s.values, '--s', ms=2.5, color=PURPLE, alpha={'mmdynamics': 1, 'tabpfnwide': 0.65, 'cmgl': 0.4}[k], label=n)
    ax.set_xscale('log'); ax.set_xticks([10, 25, 50, 75, 100]); ax.set_xticklabels(['10', '25', '50', '75', '100']); ax.set_xlabel('Training data kept (%)'); ax.set_ylabel('Ratio to CV-picked model'); ax.legend(frameon=False, ncol=2, fontsize=6.2, loc='lower right', handletextpad=0.3, columnspacing=0.6)
    ax = fig.add_subplot(gs[1, 0]); letter(ax, 'c'); title(ax, 'One omic missing')
    mm = pd.read_csv(F / 'v222/missing_panelA_share_kept_mean.csv'); order = [('late_equal', 'drop', 'LE, head left out'), ('late_equal', 'mask', 'LE, median fill'), ('enet_concat', 'mask', 'ENET, median fill'), ('enet_concat', 'refit', 'ENET, refit'),
                                                                             ('l2_concat', 'mask', 'L2C, median fill'), ('l2_concat', 'refit', 'L2C, refit'), ('xgboost', 'mask', 'XGB, median fill'), ('xgboost', 'refit', 'XGB, refit')]
    conds = ['drop_meth', 'drop_mirna', 'drop_mrna']; M = np.array([[mm[(mm.row == r) & (mm['mode'] == md) & (mm.cond == c)]['mean'].iloc[0] for c in conds] for r, md, _ in order])
    im = ax.imshow(M, cmap='RdYlBu', vmin=0.6, vmax=1.05, aspect='auto')
    for i in range(M.shape[0]):
        for j in range(M.shape[1]): ax.text(j, i, f'{M[i, j]:.2f}', ha='center', va='center', fontsize=6)
    ax.set_xticks(range(3)); ax.set_xticklabels(['No methylation', 'No miRNA', 'No mRNA']); ax.set_yticks(range(len(order))); ax.set_yticklabels([o[2] for o in order]); ax.spines[:].set_visible(False)
    ap = pd.read_csv(F / 'v222/allpat_panelA_ratio_per_task.csv'); ax = fig.add_subplot(gs[1, 1]); letter(ax, 'd'); title(ax, 'All patients in training')
    names = {'late_equal': 'LE', 'mrna_only_lr': 'MRNA', 'enet_concat': 'ENET', 'l2_concat': 'L2C', 'xgboost': 'XGB'}; ax.axvline(1, color='#555', lw=0.6, ls='--')
    for i, (k, n) in enumerate(names.items()):
        s = ap[ap.row == k].ratio; ax.scatter(s, np.full(len(s), i) + np.linspace(-0.18, 0.18, len(s)), s=7, color=BLUE, alpha=0.7, lw=0); ax.plot([s.mean()] * 2, [i - 0.3, i + 0.3], color='k', lw=1.4)
    ax.set_yticks(range(5)); ax.set_yticklabels(list(names.values())); ax.set_xlabel('F1 ratio, all patients / complete cases (bar: mean)'); ax.invert_yaxis()
    save(fig, 'fig3')

NAMES = {'r_hnsc_cdkn2a': 'HNSC CDKN2A loss', 'r_hnsc_sox2': 'HNSC SOX2 gain', 'r_blca_ccnd1': 'BLCA CCND1 gain', 'r_prad_myc': 'PRAD MYC gain', 'r_cesc_sox2': 'CESC SOX2 gain',
         'r_sarc_cdkn2a': 'SARC CDKN2A loss', 'r_lgg_cdkn2a': 'LGG CDKN2A loss', 'r_esca_cdkn2a': 'ESCA CDKN2A loss', 'r_sarc_rb1': 'SARC RB1 loss', 'r_esca_myc': 'ESCA MYC gain',
         'r_sarc_meth': 'SARC meth. cluster', 'r_luad_meth': 'LUAD meth. cluster', 'r_ucec_meth': 'UCEC meth. cluster', 'r_lihc_mrna': 'LIHC mRNA cluster', 'r_cesc_hist': 'CESC histology',
         'r_paad_hist': 'PAAD histology', 'r_stad_lauren': 'STAD Lauren type', 'r_brca_lobular': 'BRCA lobular type', 'r_blca_hyper': 'BLCA hypermeth.', 'r_blca_hypo': 'BLCA hypometh.',
         'r_ucec_mrna': 'UCEC mRNA cluster', 'r_ucec_grade': 'UCEC grade', 'r_stad_grade': 'STAD grade', 'm_hnsc_meth': 'HNSC meth. cluster', 'm_lgg_idh': 'LGG IDH mutation',
         'm_lihc_meth': 'LIHC meth. cluster', 'm_pcpg_meth': 'PCPG meth. cluster', 'm_thca_meth': 'THCA meth. cluster', 'coadread': 'CRC subtype', 'stad': 'STAD subtype', 'ucec': 'UCEC subtype'}

# ------------------------------------------------------------------ Fig 4 methylation exception
def fig4():
    fig = plt.figure(figsize=(W, 7.4)); gs = fig.add_gridspec(3, 6, hspace=1.15, wspace=1.3, height_ratios=[1, 1.15, 1])
    bc = pd.read_csv(F / 'v222/missing_panelB_share_kept_by_class.csv'); s = bc[(bc.row == 'late_equal') & (bc['mode'] == 'drop') & (bc.cond == 'drop_meth')].set_index('cls').share_kept
    ax = fig.add_subplot(gs[0, 0:2]); letter(ax, 'a'); title(ax, 'No methylation')
    o = ['driver', 'expression', 'epigenetic', 'other']; ax.bar(range(4), [s[k] for k in o], color=[CLS[k] for k in o], width=0.65); ax.axhline(1, color='#555', lw=0.6, ls='--'); ax.set_ylim(0.7, 1.05)
    ax.set_xticks(range(4)); ax.set_xticklabels(['driver', 'expression', 'epigenetic', 'no class'], rotation=30, ha='right'); ax.set_ylabel('Share of score kept (LE)')
    p = pd.read_csv(F / 'v222/missing_panelA_share_kept_per_task.csv'); x = p[(p.row == 'late_equal') & (p['mode'] == 'drop') & (p.cond == 'drop_meth') & (p.cls == 'epigenetic')].sort_values('share_kept')
    ax = fig.add_subplot(gs[0, 2:6]); letter(ax, 'b'); title(ax, 'Epigenetic tasks')
    ax.bar(range(len(x)), x.share_kept, color=[PURPLE if c else '#c9c9c9' for c in x.circular], width=0.7); ax.axhline(1, color='#555', lw=0.6, ls='--'); ax.set_ylim(0.6, 1.2); ax.set_yticks([0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_xticks(range(len(x))); ax.set_xticklabels([NAMES[t] for t in x.task], rotation=50, ha='right', fontsize=6); ax.set_ylabel('Share kept (LE)')
    ax.scatter([], [], marker='s', color=PURPLE, label='label defined on methylation (9)'); ax.scatter([], [], marker='s', color='#c9c9c9', label='defined another way (4)'); ax.legend(frameon=False, loc='upper left', ncol=2, fontsize=6.3)
    v = pd.read_csv(F / 'v217/panel_a_per_task_regret.csv'); pan = pd.read_csv(R / 'docs/RESULT_v217_mechanism_panel_per_task.csv').set_index('task')
    ax = fig.add_subplot(gs[1, 0:6]); letter(ax, 'c'); title(ax, 'Regret of the row named by the label class')
    v = v.sort_values(['class', 'regret_mapped']).reset_index(drop=True); inn = pan.loc[v.task]; best = inn[['LE', 'ENET', 'XGB', 'MRNA', 'L2C']].max(axis=1)
    ax.bar(v.index, v.regret_mapped, color=[CLS[c] for c in v['class']], width=0.7, edgecolor=['k' if c else 'none' for c in v.circular], lw=0.7)
    ax.axhline(float(FN['inner_cv_pick']), color='k', lw=0.8, ls=':')
    ax.set_xticks(v.index); ax.set_xticklabels([NAMES[t] for t in v.task], rotation=50, ha='right', fontsize=6); ax.set_ylim(0, 0.062); ax.set_ylabel('Regret (macro-F1)')
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    ax.legend(handles=[Patch(color=CLS[c], label=c) for c in ['driver', 'epigenetic', 'expression']] + [Patch(fc='w', ec='k', label='circular label'), Line2D([], [], color='k', lw=0.8, ls=':', label=f"inner-CV pick, mean {FN['inner_cv_pick']}")], frameon=False, ncol=3, loc='upper left', fontsize=6.3)
    ax = fig.add_subplot(gs[2, 0:2]); letter(ax, 'd'); title(ax, 'Class-shuffle null')
    nl = pd.read_csv(F / 'v217/panel_c_null_20000.csv').iloc[:, 0]; ob = pd.read_csv(F / 'v217/panel_c_observed.csv').iloc[0]
    ax.hist(nl, bins=40, color='#c9c9c9'); top = ax.get_ylim()[1]; ax.set_ylim(0, top * 1.75); ax.axvline(ob.observed, ymax=0.56, color=RED, lw=1)
    ax.text(0.03, 0.98, f'observed (red): p = {ob.p:.2g}', transform=ax.transAxes, va='top', fontsize=6.2, color=RED)
    ax.text(0.03, 0.82, f"outside TCGA: p = {FN['outside_p']}", transform=ax.transAxes, va='top', fontsize=6.2)
    ax.set_xlabel('Mean regret, shuffled classes'); ax.set_ylabel('Shuffles')
    S = json.load(open(R / 'docs/transfer_v222/scored_v222.json')); reg = {'LE': [], 'ENET': []}
    for t, d in S['S10'].items():
        if d['class'] != 'driver': continue
        f = d['f1']; b = max(f[k] for k in ['late_equal', 'enet_concat', 'xgboost', 'mrna_only_lr', 'l2_concat']); reg['LE'].append(b - f['late_equal']); reg['ENET'].append(b - f['enet_concat'])
    dr = pan[pan['class'] == 'driver']; bb = dr[['LE', 'ENET', 'XGB', 'MRNA', 'L2C']].max(axis=1); tc = {'LE': (bb - dr.LE).values, 'ENET': (bb - dr.ENET).values}
    ax = fig.add_subplot(gs[2, 2:6]); letter(ax, 'e'); title(ax, 'Driver labels')
    for i, (lab, d) in enumerate([('TCGA, 10 tasks', tc), ('Outside, 29 tasks', reg)]):
        for j, k in enumerate(['LE', 'ENET']):
            y = np.asarray(d[k]); xp = i * 3 + j; ax.scatter(np.full(len(y), xp) + np.random.default_rng(1).uniform(-0.18, 0.18, len(y)), y, s=6, color=ORANGE if k == 'LE' else BLUE, alpha=0.55, lw=0)
            ax.errorbar(xp, y.mean(), yerr=y.std(ddof=1) / np.sqrt(len(y)), fmt='_', color='k', ms=10, capsize=2, lw=1)
            ax.text(xp, ax.get_ylim()[1] if False else 0.215, f'{y.mean():.3f}', ha='center', fontsize=6)
    ax.set_xticks([0, 1, 3, 4]); ax.set_xticklabels(['LE', 'ENET', 'LE', 'ENET']); ax.text(0.5, -0.32, 'TCGA, 10 tasks', ha='center', transform=ax.get_xaxis_transform(), fontsize=6.5); ax.text(3.5, -0.32, 'Outside, 29 tasks', ha='center', transform=ax.get_xaxis_transform(), fontsize=6.5)
    ax.set_ylabel('Regret (macro-F1)'); ax.set_ylim(-0.01, 0.23)
    save(fig, 'fig4')

# ------------------------------------------------------------------ Fig 5 MLH1
def fig5():
    ml = pd.read_csv(R / 'poster/figs_v2/data/mlh1.csv'); ch = pd.read_csv(F / 'bio_v216/fig_b1_chain_panel_abc.csv'); gd = pd.read_csv(F / 'bio_v216/fig_b1_chain_panel_d.csv'); pu = pd.read_csv(F / 'bio_v216/fig_b3_panel_a.csv')
    fig = plt.figure(figsize=(W, 5.3)); gs = fig.add_gridspec(2, 6, hspace=0.55, wspace=1.2)
    ax = fig.add_subplot(gs[0, 0:2]); letter(ax, 'a'); title(ax, 'MLH1 in TCGA')
    ml['msi'] = ml['class'].str.upper().eq('MSI'); co = ml.cohort.unique()
    mk = {c: m for c, m in zip(co, ['o', '^', 's', 'D'])}
    for c in co:
        for flag, colr in [(False, '#b5b5b5'), (True, ORANGE)]:
            s = ml[(ml.cohort == c) & (ml.msi == flag)]; ax.scatter(s.mlh1_beta, s.mlh1_expr, s=7, marker=mk[c], color=colr, lw=0, alpha=0.8)
    ax.scatter([], [], color=ORANGE, s=8, label='MSI'); ax.scatter([], [], color='#b5b5b5', s=8, label='other'); ax.set_xlabel('MLH1 promoter methylation (beta)'); ax.set_ylabel('MLH1 mRNA (log2)')
    for c in co: ax.scatter([], [], color='#555', s=8, marker=mk[c], lw=0, label=c.upper())
    ax.set_ylim(2.6, 13.2); ax.legend(frameon=False, fontsize=6, loc='upper right', ncol=2, handletextpad=0.1, labelspacing=0.25, columnspacing=0.8)
    pos = [(0, slice(2, 4)), (0, slice(4, 6)), (1, slice(0, 2))]
    spec = [('meth_beta', 'mrna', 'MLH1 methylation (beta)', 'MLH1 mRNA (log2)', 'b', 'Methylation to mRNA', float(FN['rho_mr'].replace('$-$', '-'))), ('mrna', 'protein', 'MLH1 mRNA (log2)', 'MLH1 protein (log ratio)', 'c', 'mRNA to protein', float(FN['rho_rp'])), ('meth_beta', 'protein', 'MLH1 methylation (beta)', 'MLH1 protein (log ratio)', 'd', 'Methylation to protein', float(FN['rho_mp'].replace('$-$', '-')))]
    for (r, c), (xc, yc, xl, yl, nm, ttl, rho) in zip(pos, spec):
        ax = fig.add_subplot(gs[r, c]); letter(ax, nm); title(ax, ttl)
        d = ch.dropna(subset=[xc, yc]); ax.scatter(d[xc], d[yc], s=7, color=np.where(d.MSI, ORANGE, '#b5b5b5'), lw=0, alpha=0.85); ax.set_xlabel(xl); ax.set_ylabel(yl)
        ax.text(0.97, 0.05 if nm == 'c' else 0.95, f'Spearman {rho:.2f}', transform=ax.transAxes, ha='right', va='bottom' if nm == 'c' else 'top', fontsize=6.3)
    ax = fig.add_subplot(gs[1, 2:4]); letter(ax, 'e'); title(ax, 'GSE39582 colon tumors')
    gd['grp'] = gd.mmr.astype(str) + ' ' + gd.cimp.astype(str); g = gd[gd.mmr.isin(['dMMR', 'pMMR'])]
    grp = [('pMMR', '-'), ('pMMR', '+'), ('dMMR', '-'), ('dMMR', '+')]
    for i, (mm_, ci) in enumerate(grp):
        y = g[(g.mmr == mm_) & (g.cimp == ci)].MLH1_mrna.dropna(); ax.scatter(np.full(len(y), i) + np.random.default_rng(2).uniform(-0.2, 0.2, len(y)), y, s=4, color=ORANGE if mm_ == 'dMMR' else '#9a9a9a', lw=0, alpha=0.7); ax.plot([i - 0.3, i + 0.3], [y.median()] * 2, color='k', lw=1.2)
    ax.set_xticks(range(4)); ax.set_xticklabels([f'{a}\nCIMP {b}' for a, b in grp], fontsize=5.8); ax.set_ylabel('MLH1 mRNA (log2)')
    ax = fig.add_subplot(gs[1, 4:6]); letter(ax, 'f'); title(ax, 'Purity adjustment')
    for i, r in pu.iterrows(): ax.plot([0, 1], [r.AUC_unadjusted, r.AUC_adjusted], '-o', ms=3.5, color=BLUE, lw=0.9); ax.text(1.04, r.AUC_adjusted + (0.004 if i != 0 else -0.004), r.task.replace('_', ' ').replace('stad', 'stomach').replace('coadread', 'colorectal').replace('ucec', 'endometrial'), fontsize=6.3, va='center')
    ax.set_xticks([0, 1]); ax.set_xticklabels(['Before', 'After purity\nadjustment']); ax.set_xlim(-0.15, 2.2); ax.set_ylim(0.92, 1.01); ax.set_ylabel('Methylation-alone AUROC')
    save(fig, 'fig5')

# ------------------------------------------------------------------ Fig 6 benchmark
def fig6():
    a3 = pd.read_csv(R / 'artifacts/stats_v218/a3_row_metrics.csv'); MAIN = ['LE', 'late_stack', 'l2_concat', 'enet_concat', 'svm_rbf', 'xgboost', 'mrna_only_lr', 'mmdynamics', 'cmgl', 'tabpfnwide', 'mogonet']
    nm = {'LE': 'LE', 'late_stack': 'Stacked LE', 'l2_concat': 'L2C', 'enet_concat': 'ENET', 'svm_rbf': 'SVM', 'xgboost': 'XGB', 'mrna_only_lr': 'MRNA', 'mmdynamics': 'MMDynamics', 'cmgl': 'CMGL', 'tabpfnwide': 'TabPFN-Wide', 'mogonet': 'MOGONET'}
    d = a3[a3.row.isin(MAIN)]; P = d.pivot(index='task', columns='row', values='f1_macro')[MAIN]; P = P.loc[P.mean(axis=1).sort_values(ascending=False).index]
    fig = plt.figure(figsize=(W - 0.1, 8.0)); gs = fig.add_gridspec(3, 6, height_ratios=[1.45, 1, 1.15], hspace=0.68, wspace=1.3)
    ax = fig.add_subplot(gs[0, :]); letter(ax, 'a'); title(ax, 'Macro-F1 per task and classifier')
    im = ax.imshow(P.T.values, cmap='viridis', aspect='auto', vmin=0.3, vmax=1.0)
    for j, t in enumerate(P.index):
        b = np.nanargmax(P.loc[t].values); ax.scatter(j, b, marker='*', s=22, color='white', edgecolor='k', lw=0.3, zorder=3)
    ax.set_yticks(range(11)); ax.set_yticklabels([nm[c] for c in MAIN]); ax.set_xticks(range(len(P))); ax.set_xticklabels(P.index, rotation=90, fontsize=6.1); ax.spines[:].set_visible(False)
    ax.set_facecolor('#d9d9d9'); cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.012); cb.set_label('Macro-F1 (grey: not run)', fontsize=6.3); cb.ax.tick_params(labelsize=6.3); cb.outline.set_linewidth(0.4)
    ax.text(1.0, 1.02, 'star: best on the task', transform=ax.transAxes, ha='right', va='bottom', fontsize=6.3)
    dv = pd.read_csv(R / 'paper/numbers/deep_vs_best_simple.csv'); dg = pd.read_csv(F / 'v222/diablo_panelA_per_task.csv')
    ax = fig.add_subplot(gs[1, 0:3]); letter(ax, 'b'); title(ax, 'Share of the best simple model')
    groups = [('MMDynamics', dv[dv.deep == 'mmdynamics'].ratio), ('CMGL', dv[dv.deep == 'cmgl'].ratio), ('TabPFN-Wide', dv[dv.deep == 'tabpfnwide'].ratio), ('MOGONET', dv[dv.deep == 'mogonet'].ratio), ('DIABLO, CV pick', dg.ratio_best_simple)]
    ax.axhline(1, color='#555', lw=0.6, ls='--')
    for i, (n, y) in enumerate(groups):
        ax.scatter(np.full(len(y), i) + np.random.default_rng(3).uniform(-0.2, 0.2, len(y)), y, s=6, color=PURPLE if not n.startswith('DIABLO') else ORANGE, alpha=0.7, lw=0); ax.plot([i - 0.3, i + 0.3], [y.median()] * 2, color='k', lw=1.3)
    ax.set_xticks(range(5)); ax.set_xticklabels([f'{n}\n({len(y)})' for n, y in groups], fontsize=6.1, rotation=35, ha='right'); ax.set_ylabel('Ratio (bar: median)')
    nz = pd.read_csv(F / 'stats_v218/fig_noise_v218_panel_a.csv'); nb = pd.read_csv(F / 'stats_v218/fig_noise_v218_panel_b.csv'); gc = {'design': BLUE, 'heldout': ORANGE, 'panel': GREEN}
    ax = fig.add_subplot(gs[1, 3:6]); letter(ax, 'c'); title(ax, 'Gap against chance')
    for g, s in nz.groupby('group'): ax.scatter(s.null_p95, s.gap, s=9, color=gc[g], lw=0, label={'heldout': 'held-out'}.get(g, g))
    ax.plot([0, 0.1], [0, 0.1], color='#555', lw=0.6, ls='--'); ax.set_xlabel('Gap expected by chance (95th percentile)'); ax.set_ylabel('Observed gap'); ax.legend(frameon=False, fontsize=6, loc='upper left')
    ax = fig.add_subplot(gs[2, 0:3]); letter(ax, 'd'); title(ax, 'Gap with corrected interval')
    nb = nb.sort_values('gap').reset_index(drop=True); sig = nb.p_holm < 0.05
    ax.vlines(nb.index, nb.ci_lo, nb.ci_hi, color=[gc[g] for g in nb.group], lw=0.7); ax.scatter(nb.index, nb.gap, s=8, color=[gc[g] if s else 'white' for g, s in zip(nb.group, sig)], edgecolor=[gc[g] for g in nb.group], lw=0.6, zorder=3)
    ax.axhline(0, color='#555', lw=0.6); ax.set_xticks([]); ax.set_xlabel('Task (sorted)'); ax.set_ylabel('Best minus LE, macro-F1')
    me = pd.read_csv(R / 'paper/numbers/method_designs.csv'); ax = fig.add_subplot(gs[2, 3:6]); letter(ax, 'e'); title(ax, 'Designs of our own'); ax.axis('off'); ax.set_xlim(0, 1); ax.set_ylim(0, len(me) + 1)
    plain = {'P3-X ensemble': 'Frozen ensemble of experts', 'PaD': 'Gene-set prior model', 'ARB-LST': 'Anchored residual boosting', 'QAGG': 'Q-aggregation',
             'EBSEL': 'Empirical Bayes selection', 'DFF': 'Driver-first gate', 'BRM': 'Biology-routed model choice', 'DoseSplit': 'Genome-order model'}
    ax.text(0.0, len(me) + 0.5, 'Design', fontsize=6.3, fontweight='bold', va='center'); ax.text(0.66, len(me) + 0.5, 'Stopped by', fontsize=6.3, fontweight='bold', va='center')
    ax.plot([0, 1], [len(me)] * 2, color='#555', lw=0.6)
    for i, r in me.iterrows():
        y = len(me) - i - 0.5; ax.text(0.0, y, plain[r.design], fontsize=6.3, va='center'); ax.text(0.66, y, r.rule_that_stopped_it.replace(' at stage 1', ', stage 1'), fontsize=6.3, va='center')
    save(fig, 'fig6')

# ------------------------------------------------------------------ readability test: tie on real labels and planted frontier
def fig_frontier():
    t = pd.read_csv(F / 'v228/real_tost_pair_B.csv'); us = pd.read_csv(F / 'v228/u_star.csv').set_index('layer')
    S = json.load(open(R / 'docs/v228/scores_v228.json'))['planted']['u_star']
    fig, (a, b) = plt.subplots(1, 2, figsize=(W, 2.3), gridspec_kw={'wspace': 0.55, 'width_ratios': [1, 1.15]})
    letter(a, 'a'); title(a, 'Real labels'); band(a, True)
    x = np.arange(len(t)); a.errorbar(x, t.ratio, yerr=[t.ratio - t.lo90, t.hi90 - t.ratio], fmt='o', ms=4, color=BLUE, capsize=2.5, lw=1, zorder=3)
    a.set_xticks(x); a.set_xticklabels([f'{int(n):,}' for n in t['size']]); a.set_xlim(-0.4, len(t) - 0.6); a.set_ylim(0.94, 1.06)
    a.set_xlabel('Training patients'); a.set_ylabel('Expression only / multi-omic')
    letter(b, 'b'); title(b, 'Planted labels')
    layers = [('meth', 'Methylation'), ('mirna', 'miRNA'), ('rppa', 'RPPA')]
    for i, (l, _) in enumerate(layers):
        r = us.loc[l]; b.errorbar(r.u_star, i, xerr=[[r.u_star - r.lo], [r.hi - r.u_star]], fmt='o', ms=4, color=BLUE, capsize=2.5, lw=1, label='Fitted models' if i == 0 else None)
        b.plot(S[l]['oracle']['u_star'], i, marker='D', ms=4, mfc='white', mec=ORANGE, ls='none', label='Reader with true directions' if i == 0 else None)
    b.set_yticks(range(3)); b.set_yticklabels([n for _, n in layers]); b.set_ylim(2.5, -0.9); b.set_xlim(0, 0.6)
    b.set_xlabel('Smallest detected layer-only share'); b.legend(frameon=False, loc='upper right', ncol=2, fontsize=6, handletextpad=0.3, columnspacing=0.8)
    save(fig, 'fig_frontier')

if __name__ == '__main__':
    for f in (fig1, fig2, fig3, fig4, fig5, fig6, fig_frontier): f(); print('done', f.__name__)
