#!/usr/bin/env python3
"""Builds the 12 supplementary figures S1 to S12 (Additional file 1) from the stored CSV and JSON files.
Run: python3 paper/scripts/make_supp_figures.py. Output: paper/figures/figS1.pdf ... figS12.pdf (and .png). Arial, 7 pt text, no typed data.
S1 cross-repeat oracle, S2 metric agreement, S3 carrier map, S4 DIABLO, S5 outside check of the class rule, S6 win share per class,
S7 shared errors, S8 Polycomb and overlap, S9 failed biology tests, S10 prostate ETS genes, S11 EBV in ACRG, S12 glioma groups.
The old S1 (per-fold scores) and S14 (epoch inflation) were cut: no stored fold-level table and no traced source."""
from pathlib import Path
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
R = Path(__file__).resolve().parents[2]; F = R / 'figures'; OUT = R / 'paper/figures'; OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family': 'Arial', 'font.size': 7, 'axes.titlesize': 7.5, 'axes.labelsize': 7, 'xtick.labelsize': 6.5, 'ytick.labelsize': 6.5,
                     'legend.fontsize': 6.5, 'axes.linewidth': 0.6, 'pdf.fonttype': 42, 'axes.spines.top': False, 'axes.spines.right': False,
                     'xtick.major.width': 0.6, 'ytick.major.width': 0.6, 'xtick.major.size': 2.5, 'ytick.major.size': 2.5, 'lines.linewidth': 1.0})
BLUE, ORANGE, GREEN, PURPLE, GREY, GOLD, RED = '#0072B2', '#D55E00', '#009E73', '#CC79A7', '#8c8c8c', '#E69F00', '#B2182B'
GC = {'design': BLUE, 'heldout': ORANGE, 'panel': GREEN}
GN = {'design': 'Design', 'heldout': 'Held-out', 'panel': 'Panel'}
W = 7.0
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
def title(ax, s): ax.set_title(s, loc='center', pad=4)
def save(fig, name): place_letters(fig); fig.savefig(OUT / f'{name}.pdf', bbox_inches='tight'); fig.savefig(OUT / f'{name}.png', dpi=200, bbox_inches='tight'); plt.close(fig)
def jitter(n, w=0.18, seed=1): return np.random.default_rng(seed).uniform(-w, w, n)

# ---------------------------------------------------------------- S1 cross-repeat oracle
def s1():
    d = pd.read_csv(R / 'artifacts/stats_v218/a2_crossrepeat.csv'); g = pd.read_csv(R / 'artifacts/stats_v218/a2_group.csv').set_index('group')
    fig, ax = plt.subplots(1, 2, figsize=(W, 3.0), gridspec_kw={'wspace': 0.4})
    a = ax[0]
    for i, k in enumerate(['design', 'heldout', 'panel']):
        y = d[d.group == k].honest_gain_vs_LE; a.scatter(np.full(len(y), i) + jitter(len(y), seed=i), y, s=9, color=GC[k], alpha=0.8, lw=0)
        a.plot([i - 0.3, i + 0.3], [y.mean()] * 2, color='k', lw=1.4)
    a.axhline(0, color='#555', lw=0.6, ls='--'); a.set_xticks(range(3)); a.set_xticklabels([f'{GN[k]}\n({int(g.loc[k, "n_tasks"])} tasks)' for k in ['design', 'heldout', 'panel']])
    a.set_ylabel('Macro-F1 of the picked row minus LE\non the repeats not used to pick'); title(a, 'Score on the other repeats'); letter(a, 'a')
    b = ax[1]
    for k in ['design', 'heldout', 'panel']:
        x = d[d.group == k]; b.scatter(x.same_fold_gap_vs_LE, x.honest_gain_vs_LE, s=11, color=GC[k], alpha=0.85, lw=0, label=GN[k])
    m = max(d.same_fold_gap_vs_LE.max(), d.honest_gain_vs_LE.max()) * 1.05; b.plot([0, m], [0, m], color='#555', lw=0.6, ls='--'); b.axhline(0, color='#bbb', lw=0.5)
    b.set_xlabel('Advantage on the repeats used to pick (macro-F1)'); b.set_ylabel('Advantage on the other repeats (macro-F1)'); b.legend(frameon=False, loc='upper left'); title(b, 'In-sample against out-of-sample advantage'); letter(b, 'b')
    save(fig, 'figS1')

# ---------------------------------------------------------------- S2 metric agreement
def s2():
    a_ = pd.read_csv(F / 'stats_v218/fig_metrics_v218_panel_a.csv'); b_ = pd.read_csv(F / 'stats_v218/fig_metrics_v218_panel_b.csv')
    mets = ['bal_acc', 'auroc', 'auprc', 'logloss', 'ece']; ml = ['Balanced\naccuracy', 'AUROC', 'AUPRC', 'Log-loss', 'Calibration\nerror']
    fig, ax = plt.subplots(1, 2, figsize=(W, 3.0), gridspec_kw={'wspace': 0.3})
    a = ax[0]
    for j, k in enumerate(['design', 'heldout', 'panel']):
        for i, m in enumerate(mets):
            y = a_[(a_.group == k) & (a_.metric == m)].tau; x = i + (j - 1) * 0.27; a.scatter(x + jitter(len(y), 0.07, seed=i + 10 * j), y, s=5, color=GC[k], alpha=0.7, lw=0, label=GN[k] if i == 0 else None)
            a.plot([x - 0.11, x + 0.11], [y.median()] * 2, color='k', lw=1.2)
    a.axhline(0, color='#555', lw=0.6, ls='--'); a.set_xticks(range(5)); a.set_xticklabels(ml); a.set_ylabel("Kendall's tau with macro-F1 ranking"); a.legend(frameon=False, ncol=3, loc='upper center', bbox_to_anchor=(0.5, -0.2), markerscale=2); title(a, 'Rank agreement per task (bar, median)'); letter(a, 'a')
    b = ax[1]
    for j, k in enumerate(['design', 'heldout', 'panel']):
        y = [b_[(b_.group == k) & (b_.metric == m)].share_same_top.iloc[0] for m in mets]; b.bar(np.arange(5) + (j - 1) * 0.27, y, width=0.25, color=GC[k], label=GN[k])
    b.set_xticks(range(5)); b.set_xticklabels(ml); b.set_ylabel('Share of tasks with the same top row'); b.set_ylim(0, 1); b.legend(frameon=False, ncol=3, loc='upper center', bbox_to_anchor=(0.5, -0.2)); title(b, 'Same best classifier as macro-F1'); letter(b, 'b')
    save(fig, 'figS2')

# ---------------------------------------------------------------- S3 carrier map
def s3():
    d = pd.read_csv(R / 'poster/figs_v2/data/driver_strength_by_class.csv'); d['lab'] = d.cohort.str.upper() + ' ' + d['class'].astype(str)
    cols = [('best_mrna', 'mRNA'), ('best_meth', 'Methylation'), ('best_mirna', 'miRNA')]
    d['win'] = d[[c for c, _ in cols]].idxmax(axis=1); d = d.sort_values(['cohort', 'class']).reset_index(drop=True)
    fig, ax = plt.subplots(1, 1, figsize=(4.2, 0.17 * len(d) + 1.0))
    M = d[[c for c, _ in cols]].to_numpy(); im = ax.imshow(M, cmap='viridis', vmin=0.5, vmax=1.0, aspect='auto')
    ax.set_xticks(range(3)); ax.set_xticklabels([n for _, n in cols]); ax.xaxis.tick_top(); ax.set_yticks(range(len(d))); ax.set_yticklabels(d.lab, fontsize=5.8)
    for i in range(len(d)):
        j = [c for c, _ in cols].index(d.win[i]); ax.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, ec='white', lw=1.1))
    for s in ax.spines.values(): s.set_visible(False)
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03); cb.set_label('Best single-feature AUROC (one class against the rest)'); cb.outline.set_linewidth(0.4)
    save(fig, 'figS3')
    return len(d), d.cohort.nunique()

# ---------------------------------------------------------------- S4 DIABLO per task
def s4():
    d = pd.read_csv(F / 'v222/diablo_panelA_per_task.csv').sort_values('ratio_best_simple').reset_index(drop=True)
    fig, ax = plt.subplots(1, 2, figsize=(W, 3.4), gridspec_kw={'wspace': 0.32, 'width_ratios': [1.6, 1]})
    a = ax[0]; a.bar(range(len(d)), d.ratio_best_simple, color=[ORANGE if x else PURPLE for x in d.diablo_is_best], width=0.8); a.axhline(1, color='#555', lw=0.6, ls='--')
    a.set_xticks(range(len(d))); a.set_xticklabels(d.task, rotation=90, fontsize=4.6); a.set_ylabel('DIABLO / CV-picked simple model'); title(a, 'Per task'); letter(a, 'a')
    b = ax[1]; b.scatter(d.ratio_le, d.ratio_best_simple, s=10, color=PURPLE, lw=0, alpha=0.85); m = [0, max(1.05, d.ratio_le.max(), d.ratio_best_simple.max())]; b.plot(m, m, color='#555', lw=0.6, ls='--')
    b.set_xlabel('DIABLO / late fusion'); b.set_ylabel('DIABLO / CV-picked simple model'); title(b, 'Two reference rows'); letter(b, 'b')
    save(fig, 'figS4')
    return len(d)

# ---------------------------------------------------------------- S5 outside check of the class rule and mRNA-only tier
# same names as LAB in make_additional_files.py
TIER_NAMES = {'y_coad_cit': 'genomic subtype (GSE39582)', 'y_coad_cptac2': 'microsatellite instability (CPTAC-2)', 'y_stad_acrg': 'molecular subtype (ACRG)', 'y_stad_lauren_acrg': 'Lauren type (ACRG)', 'y_stad_grade_acrg': 'grade (ACRG)', 'y_brca_lob_metabric': 'ductal against lobular (METABRIC)', 'y_lgg_cgga_grade': 'grade (CGGA)', 'y_lgg_idh_cgga': 'IDH mutation (CGGA)', 'y_lgg_codel_cgga': '1p/19q codeletion (CGGA)'}
def s5():
    V = json.load(open(R / 'artifacts/transfer_v220_scored/scored_v220.json')); pa = pd.read_csv(F / 'v220/panel_a.csv'); nl = pd.read_csv(F / 'v220/panel_b.csv').iloc[:, 0]
    fig = plt.figure(figsize=(W, 5.6)); gs = fig.add_gridspec(2, 2, wspace=0.35, hspace=0.75, height_ratios=[1, 0.75])
    names = {'LE': 'LE', 'ENET': 'ENET', 'XGB': 'XGB', 'MRNA': 'MRNA', 'L2C': 'L2C'}; cols = {'LE': ORANGE, 'ENET': BLUE, 'XGB': GOLD, 'MRNA': GREEN, 'L2C': PURPLE}
    a = fig.add_subplot(gs[0, 0])
    for r in names: x = pa[pa.row == r]; a.scatter(x.macro_f1_tcga, x.macro_f1_outside, s=9, color=cols[r], lw=0, alpha=0.85, label=r)
    a.plot([0.3, 1], [0.3, 1], color='#555', lw=0.6, ls='--'); a.set_xlabel('Macro-F1 in TCGA'); a.set_ylabel('Macro-F1 outside TCGA'); a.legend(frameon=False, ncol=3, loc='upper center', bbox_to_anchor=(0.45, -0.2), fontsize=6.2, handletextpad=0.1, columnspacing=0.5); title(a, 'Inside against outside'); letter(a, 'a')
    b = fig.add_subplot(gs[0, 1]); b.hist(nl, bins=40, color='#c9c9c9'); b.axvline(V['primary']['T'], color=RED, lw=1); top = b.get_ylim()[1]; b.set_ylim(0, top * 1.3); b.lines[-1].set_ydata([0, 1 / 1.3]); b.text(0.5, 0.98, f"observed (red): p = {V['primary']['p']:.2f}", transform=b.transAxes, color=RED, fontsize=6.2, ha='center', va='top')
    b.set_xlabel('Mean regret under shuffled classes'); b.set_ylabel('Shuffles'); title(b, 'Class shuffles'); letter(b, 'b')
    c = fig.add_subplot(gs[1, :]); t1 = pd.DataFrame([{'task': t, 'platform': V['S3'][t]['platform'], 'share': V['S3'][t]['outside'] / V['S3'][t]['tcga']} for t in V['T1']]).sort_values(['platform', 'share']).reset_index(drop=True)
    c.barh(range(len(t1)), t1.share, color=[ORANGE if p == 'array' else BLUE for p in t1.platform], height=0.7); c.axvline(1, color='#555', lw=0.6, ls='--'); c.set_yticks(range(len(t1))); c.set_yticklabels(t1.task.map(TIER_NAMES), fontsize=5.6)
    c.set_xlabel('Share of the TCGA score kept'); title(c, 'mRNA-only tier'); letter(c, 'c')
    from matplotlib.patches import Patch
    c.legend(handles=[Patch(color=BLUE, label='RNA-seq'), Patch(color=ORANGE, label='Array')], frameon=False, loc='upper center', bbox_to_anchor=(0.4, -0.2), ncol=2, fontsize=5.8)
    save(fig, 'figS5')
    return pa.task.nunique(), len(t1)

# ---------------------------------------------------------------- S6 win share per class and row
def s6():
    w = pd.read_csv(F / 'v217/panel_b_win_share.csv', index_col=0); p = pd.read_csv(R / 'docs/RESULT_v217_mechanism_panel_per_task.csv'); rows = ['LE', 'ENET', 'XGB', 'MRNA', 'L2C']
    p['top'] = p[rows].max(axis=1); mr = pd.DataFrame({c: [(p[p['class'] == k].top - p[p['class'] == k][c]).mean() for k in w.index] for c in rows}, index=w.index)
    fig, ax = plt.subplots(1, 2, figsize=(W, 2.6), gridspec_kw={'wspace': 0.45})
    for a, M, lab, cm, vmax, tt in [(ax[0], w, 'Share of tasks won', 'Blues', 1.0, 'Win share'), (ax[1], mr, 'Mean regret (macro-F1)', 'Oranges', mr.to_numpy().max(), 'Mean regret')]:
        im = a.imshow(M.to_numpy(), cmap=cm, vmin=0, vmax=vmax, aspect='auto'); a.set_xticks(range(5)); a.set_xticklabels(rows); a.set_yticks(range(3)); a.set_yticklabels([f'{k.capitalize()}\n({int((p["class"] == k).sum())} tasks)' for k in M.index])
        for i in range(3):
            for j in range(5): a.text(j, i, f'{M.iloc[i, j]:.2f}' if tt == 'Win share' else f'{M.iloc[i, j]:.3f}', ha='center', va='center', fontsize=6, color='white' if M.iloc[i, j] > 0.6 * vmax else 'black')
        cb = fig.colorbar(im, ax=a, fraction=0.05, pad=0.03); cb.set_label(lab); cb.outline.set_linewidth(0.4); title(a, tt)
        for s in a.spines.values(): s.set_visible(False)
    letter(ax[0], 'a', dx=-0.3); letter(ax[1], 'b', dx=-0.3)
    save(fig, 'figS6')
    return len(p)

# ---------------------------------------------------------------- S7 shared errors
def s7():
    d = pd.read_csv(F / 'bio_v216/fig_b4_panel_ab.csv'); t = d[d.status == 'tested'].sort_values('odds_ratio').reset_index(drop=True)
    fig, ax = plt.subplots(1, 2, figsize=(W, 4.0), gridspec_kw={'wspace': 0.55, 'width_ratios': [1.1, 1]})
    a = ax[0]
    for i, r in t.iterrows(): a.plot([r.flag_rate_other, r.flag_rate_shared], [i, i], color='#bbb', lw=0.8, zorder=1)
    a.scatter(t.flag_rate_other, range(len(t)), s=9, color=GREY, lw=0, label='Other tumors', zorder=2); a.scatter(t.flag_rate_shared, range(len(t)), s=9, color=RED, lw=0, label='Shared errors', zorder=2)
    a.set_yticks(range(len(t))); a.set_yticklabels(t.task, fontsize=5.2); a.set_xlabel('Share flagged as boundary tumors'); a.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.4, -0.08), ncol=2); title(a, 'Boundary tumors'); letter(a, 'a', dx=-0.55)
    b = ax[1]; b.scatter(t.odds_ratio, range(len(t)), s=10, c=[GREEN if x else GREY for x in t.pass_task], lw=0); b.set_xscale('log'); b.axvline(1, color='#555', lw=0.6, ls='--'); b.axvline(2, color=RED, lw=0.6, ls=':')
    b.set_yticks([]); b.set_xlabel('Odds ratio (log scale)'); title(b, 'Boundary flag and shared errors'); letter(b, 'b', dx=-0.1)
    b.scatter([], [], c=GREEN, s=10, label='Task passes (OR at least 2, p below 0.01)'); b.scatter([], [], c=GREY, s=10, label='Task does not pass'); b.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.1), fontsize=5.8)
    save(fig, 'figS7')
    return len(t), int(t.pass_task.sum())

# ---------------------------------------------------------------- S8 Polycomb and overlap
def s8():
    b = pd.read_csv(F / 'bio_v216/fig_b2_panel_b.csv'); a = pd.read_csv(F / 'bio_v216/fig_b2_panel_a.csv')
    fig, ax = plt.subplots(1, 2, figsize=(W, 3.4), gridspec_kw={'wspace': 0.45})
    x = ax[0]; sigs = list(dict.fromkeys(b.sig)); gs_ = {'BENPORATH_ES_WITH_H3K27ME3': (BLUE, 'ES H3K27me3 set'), 'BENPORATH_PRC2_TARGETS': (ORANGE, 'PRC2 target set')}
    for k, (c, lab) in gs_.items():
        z = b[b.geneset == k].set_index('sig').reindex(sigs); x.scatter(z.odds_ratio, np.arange(len(sigs)) + (0.12 if c == ORANGE else -0.12), s=14, color=c, lw=0, label=lab)
    x.set_xscale('log'); x.axvline(1, color='#555', lw=0.6, ls='--'); x.set_yticks(range(len(sigs))); x.set_yticklabels(sigs, fontsize=6); x.set_xlabel('Odds ratio (log scale)'); x.legend(frameon=False, loc='upper center', bbox_to_anchor=(0.4, -0.18), ncol=2); title(x, 'Polycomb enrichment of hypermethylated promoters'); letter(x, 'a', dx=-0.35)
    y = ax[1]; y.scatter(a.null_p95, a.overlap, s=10, c=[RED if f else GREY for f in a.above_p95], lw=0); m = max(a.null_p95.max(), a.overlap.max()) * 1.05; y.plot([0, m], [0, m], color='#555', lw=0.6, ls='--')
    y.set_xlabel('95th percentile of the matched random overlap'); y.set_ylabel('Observed overlap of hypermethylated promoters'); title(y, f'{len(a)} pairs of signatures'); letter(y, 'b')
    y.scatter([], [], c=RED, s=10, label=f'Above the 95th percentile ({int(a.above_p95.sum())})'); y.scatter([], [], c=GREY, s=10, label='At or below'); y.legend(frameon=False, loc='upper left')
    save(fig, 'figS8')
    return len(sigs), len(a), int(a.above_p95.sum())

# ---------------------------------------------------------------- S9 failed biology tests
def s9():
    c = pd.read_csv(F / 'bio_v216/fig_b2_panel_c.csv'); p = pd.read_csv(F / 'bio_v216/fig_b3_panel_b.csv'); km = pd.read_csv(F / 'bio_v216/fig_b5_panel_a.csv'); s6_ = pd.read_csv(F / 'bio_v216/fig_b6_panel_a.csv')
    fig, ax = plt.subplots(2, 2, figsize=(W, 6.0), gridspec_kw={'wspace': 0.45, 'hspace': 0.55})
    a = ax[0, 0]; a.scatter(c.auc_mrna, c.auc_meth, s=7, c=[RED if f else GREY for f in c.flag], lw=0, alpha=0.8); a.plot([0.4, 1], [0.4, 1], color='#555', lw=0.6, ls='--')
    a.set_xlabel('mRNA-alone AUROC'); a.set_ylabel('Methylation-alone AUROC'); title(a, 'Core score flag (red: flagged)'); letter(a, 'a')
    b = ax[0, 1]; q = p[p.cancer != 'POOLED'].sort_values('OR').reset_index(drop=True); pooled = p[p.cancer == 'POOLED']
    b.errorbar(q.OR, range(len(q)), xerr=[q.OR - q.lo, q.hi - q.OR], fmt='o', ms=3, color=BLUE, lw=0.7, capsize=0)
    if len(pooled): b.errorbar(pooled.OR, [len(q) + 0.8], xerr=[pooled.OR - pooled.lo, pooled.hi - pooled.OR], fmt='D', ms=4, color=RED, lw=1)
    b.axvline(1, color='#555', lw=0.6, ls='--'); b.set_yticks(list(range(len(q))) + ([len(q) + 0.8] if len(pooled) else [])); b.set_yticklabels(list(q.cancer) + (['Pooled'] if len(pooled) else []), fontsize=5.6)
    b.set_xlabel('Odds ratio of a late fusion error per 0.2 drop in purity'); title(b, 'Error against tumor purity'); letter(b, 'b', dx=-0.25)
    k = ax[1, 0]
    for grp, col in [('G-CIMP-like', BLUE), ('CIMP-low', ORANGE)]:
        z = km[km.group == grp]; n0 = int(z.at_risk.iloc[0]); k.step(z.time_days / 365.25, z.surv, where='post', color=col, label=f'{grp} (n at start {n0})')
    k.set_xlabel('Years'); k.set_ylabel('Progression-free survival'); k.set_ylim(0, 1.02); k.legend(frameon=False, loc='lower left'); title(k, 'IDH-mutant glioma by methylation group'); letter(k, 'c')
    s = ax[1, 1]; r = s6_; s.scatter(r['index'], r.gain_LE / r.gain_multi_mean, s=8, c=[PURPLE if f else BLUE for f in r.circular], lw=0, alpha=0.85)
    s.set_xlabel('Silencing index of the class'); s.set_ylabel('Late fusion / mean of other rows'); title(s, f'Silencing index, {len(r)} tasks (pink: circular)'); letter(s, 'd', dx=-0.22)
    save(fig, 'figS9')
    return len(c), int(c.flag.sum()), len(q), len(r)

# ---------------------------------------------------------------- S10 prostate ETS genes
def s10():
    d = pd.read_csv(R / 'poster/figs_v2/data/prad_ets.csv'); order = d['class'].value_counts().index.tolist(); order = sorted(order, key=lambda s: s)
    fig, ax = plt.subplots(1, 3, figsize=(W, 2.8), gridspec_kw={'wspace': 0.35}, sharey=True)
    for i, (a, gn) in enumerate(zip(ax, ['ERG', 'ETV1', 'ETV4'])):
        data = [d[d['class'] == k][gn].to_numpy() for k in order]; bp = a.boxplot(data, vert=False, widths=0.6, showfliers=False, patch_artist=True, medianprops=dict(color='k', lw=1))
        for p_ in bp['boxes']: p_.set(facecolor='#dbe9f5', edgecolor='#555', lw=0.6)
        for j, y in enumerate(data): a.scatter(y, np.full(len(y), j + 1) + jitter(len(y), 0.2, seed=j), s=2.5, color=BLUE, alpha=0.5, lw=0)
        a.set_yticks(range(1, len(order) + 1)); a.set_xlabel('Expression (log2)'); title(a, gn); letter(a, 'abc'[i], dx=-0.12 if i else -0.62)
    ax[0].set_yticklabels([f'{k} (n {int((d["class"] == k).sum())})' for k in order], fontsize=6)
    save(fig, 'figS10')
    return len(d)

# ---------------------------------------------------------------- S11 EBV in ACRG
def s11():
    d = pd.read_csv(F / 'bio_v216/fig_b1_replication_panel_e.csv'); fig, ax = plt.subplots(1, 2, figsize=(5.0, 2.8), gridspec_kw={'wspace': 0.4}); out = {}
    for i, (a, gn) in enumerate(zip(ax, ['CD274', 'PDCD1LG2'])):
        for j, (v, lab, col) in enumerate([(0, 'Other', GREY), (1, 'EBV', ORANGE)]):
            y = d[d.EBV == v][gn]; a.scatter(np.full(len(y), j) + jitter(len(y), seed=i + j), y, s=6, color=col, alpha=0.75, lw=0); a.plot([j - 0.3, j + 0.3], [y.median()] * 2, color='k', lw=1.3)
        u = mannwhitneyu(d[d.EBV == 1][gn], d[d.EBV == 0][gn]); out[gn] = 1 * u.statistic / ((d.EBV == 1).sum() * (d.EBV == 0).sum())
        a.set_xticks([0, 1]); a.set_xticklabels([f'Other\n(n {int((d.EBV == 0).sum())})', f'EBV\n(n {int((d.EBV == 1).sum())})']); a.set_ylabel(f'{gn} mRNA (log2)'); title(a, gn); letter(a, 'ab'[i], dx=-0.3)
    save(fig, 'figS11')
    return len(d), int(d.EBV.sum())

# ---------------------------------------------------------------- S12 glioma groups
def s12():
    d = pd.read_csv(F / 'bio_v216/fig_b1_replication_panel_f.csv'); km = pd.read_csv(F / 'bio_v216/fig_b5_panel_a.csv')
    fig, ax = plt.subplots(1, 2, figsize=(W, 3.0), gridspec_kw={'wspace': 0.35})
    a = ax[0]
    for j, (v, col) in enumerate([('WT', BLUE), ('MUT', ORANGE)]):
        y = d[d.idh1 == v].PC1; a.scatter(np.full(len(y), j) + jitter(len(y), 0.2, seed=j), y, s=7, color=col, alpha=0.75, lw=0); a.plot([j - 0.3, j + 0.3], [y.median()] * 2, color='k', lw=1.3)
    a.axhline(0, color='#555', lw=0.6, ls='--'); a.set_xticks([0, 1]); a.set_xticklabels([f'IDH1 wild type\n(n {int((d.idh1 == "WT").sum())})', f'IDH1 mutant\n(n {int((d.idh1 == "MUT").sum())})']); a.set_ylabel('Methylation PC1'); title(a, 'Label-free split of GSE36278'); letter(a, 'a')
    acc = ((d.called_mutant) == (d.idh1 == 'MUT')).mean()
    b = ax[1]
    for grp, col in [('G-CIMP-like', BLUE), ('CIMP-low', ORANGE)]:
        z = km[km.group == grp]; b.step(z.time_days / 365.25, z.surv, where='post', color=col, label=grp)
    b.set_xlabel('Years'); b.set_ylabel('Progression-free survival'); b.set_ylim(0, 1.02); b.legend(frameon=False, loc='lower left'); title(b, 'TCGA IDH-mutant glioma by methylation group'); letter(b, 'b')
    save(fig, 'figS12')
    return len(d), acc

if __name__ == '__main__':
    info = dict(S3=s3(), S4=s4(), S5=s5(), S6=s6(), S7=s7(), S8=s8(), S9=s9(), S10=s10(), S11=s11(), S12=s12())
    s1(); s2()
    json.dump({k: (list(v) if isinstance(v, tuple) else v) for k, v in info.items()}, open(R / 'paper/numbers/supp_figure_counts.json', 'w'), indent=1, default=float)
    mac = dict(SsThreeClasses=info['S3'][0], SsThreeCoh=info['S3'][1], SsFourN=info['S4'], SsFiveTasks=info['S5'][0], SsFiveTier=info['S5'][1], SsSixN=info['S6'], SsSevenN=info['S7'][0], SsSevenPass=info['S7'][1],
               SsEightSig=info['S8'][0], SsEightPairs=info['S8'][1], SsEightAbove=info['S8'][2], SsNineCore=info['S9'][0], SsNineFlag=info['S9'][1], SsNineCancers=info['S9'][2], SsNineSil=info['S9'][3],
               SsTenN=info['S10'], SsElevenN=info['S11'][0], SsElevenEbv=info['S11'][1], SsTwelveN=info['S12'][0], SsTwelveAcc=f"{info['S12'][1]:.3f}")
    open(R / 'paper/numbers/supp_counts.tex', 'w').write('% Generated by paper/scripts/make_supp_figures.py. Do not edit.\n' + ''.join(f'\\newcommand{{\\N{k}}}{{{v}}}\n' for k, v in mac.items()))
    print(info)
