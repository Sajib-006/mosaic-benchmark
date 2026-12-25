"""Figures for v216 round 2. Usage: fig_round2_v216.py b2|b5|b4|b6 <artifact dir for that part> <figure dir>"""
import sys, pandas as pd, numpy as np, json
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family': 'Arial', 'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlesize': 8, 'pdf.fonttype': 42})
part, A, F = sys.argv[1:4]
C1, C2, CG = '#d95f02', '#1b9e77', '#7f7f7f'
def save(fig, name):
    plt.tight_layout(); fig.savefig(f'{F}/{name}.pdf'); fig.savefig(f'{F}/{name}.png', dpi=300)

if part == 'b2':
    pr = pd.read_csv(f'{A}/b2_pairs.csv'); pc = pd.read_csv(f'{A}/b2_polycomb.csv'); cl = pd.read_csv(f'{A}/b2_pred_classes.csv'); pj = json.load(open(f'{A}/b2_pred.json'))
    order = ['MSI_UCEC', 'MSI_STAD', 'MSI_COADREAD', 'EBV_STAD', 'IDH_LGG', 'CIMP_HNSC', 'CIMP_LIHC', 'CIMP_PCPG', 'CIMP_THCA']; k = len(order)
    fig, ax = plt.subplots(1, 3, figsize=(7.6, 3.5), gridspec_kw={'width_ratios': [1.2, 1, 0.9], 'wspace': 0.9})
    a = ax[0]; Mx = np.full((k, k), np.nan); Sg = np.zeros((k, k), bool)
    for _, r in pr.iterrows():
        x, y = order.index(r.a), order.index(r.b); lo, hi = min(x, y), max(x, y)
        Mx[hi, lo] = np.log2((r.overlap + 0.5) / (r.null_mean + 0.5)); Sg[hi, lo] = r.above_p95
    im = a.imshow(Mx, cmap='RdBu_r', vmin=-2.5, vmax=2.5)
    for y in range(k):
        for x in range(k):
            if Sg[y, x]: a.text(x, y, '*', ha='center', va='center', fontsize=9, color='k')
    lab = [o.replace('_', ' ') for o in order]; a.set_xticks(range(k)); a.set_xticklabels(lab, rotation=90, fontsize=6.5); a.set_yticks(range(k)); a.set_yticklabels(lab, fontsize=6.5)
    a.spines[['left', 'bottom']].set_visible(False); a.tick_params(length=0)
    cb = fig.colorbar(im, ax=a, fraction=0.046, pad=0.03); cb.set_label('log2 (observed / null mean)', fontsize=6); cb.ax.tick_params(labelsize=6.5)
    a.set_title(f'a  Overlap vs null (* above 95th pct, {int(pr.above_p95.sum())} of {len(pr)})', fontsize=7.5)
    pr.to_csv(f'{F}/fig_b2_panel_a.csv', index=False)
    a = ax[1]; sets = ['BENPORATH_PRC2_TARGETS', 'BENPORATH_ES_WITH_H3K27ME3']; names = ['PRC2 targets', 'H3K27me3 in ES']
    for j, gs in enumerate(sets):
        g = pc[pc.geneset == gs].set_index('sig').reindex(order)
        for n, (sg, rr) in enumerate(g.iterrows()):
            circ = rr.kind == 'circular'
            a.scatter(rr.odds_ratio, n + (j - .5) * .3, s=14, marker=['o', 's'][j], facecolors='white' if circ else [C1, C2][j], edgecolors=[C1, C2][j], linewidths=.8, zorder=3, label=names[j] if n == 0 else None)
    a.axvline(1, color='k', lw=.6, ls=':'); a.set_xscale('log'); a.set_yticks(range(k)); a.set_yticklabels(lab, fontsize=6.5); a.set_ylim(k - .4, -.6)
    a.set_xticks([1, 2, 5, 10, 20]); a.set_xticklabels(['1', '2', '5', '10', '20']); a.minorticks_off(); a.set_xlim(0.8, 25)
    a.scatter([], [], s=14, facecolors='white', edgecolors='k', linewidths=.8, label='Open: label from same clusters'); a.set_xlabel('Odds ratio'); a.set_title('b  Polycomb enrichment', fontsize=7.5); a.legend(frameon=False, fontsize=6, loc='upper center', bbox_to_anchor=(0.4, -0.2), ncol=1)
    pc.to_csv(f'{F}/fig_b2_panel_b.csv', index=False)
    a = ax[2]; rng = np.random.default_rng(0)
    for f_, colr in [(0, C2), (1, C1)]:
        g = cl[cl.flag == f_]; a.scatter(rng.normal(f_, .06, len(g)), g.core_score, s=9, color=colr, alpha=.7, linewidths=0)
        a.plot([f_ - .2, f_ + .2], [g.core_score.median()] * 2, color='k', lw=1.2)
    a.set_xticks([0, 1]); a.set_xticklabels([f'mRNA better\n(n={int((cl.flag == 0).sum())})', f'Methylation\nas good (n={int((cl.flag == 1).sum())})'], fontsize=6.5)
    a.set_ylabel('Core score (beta gap)'); a.set_title('c  Core score by class', fontsize=7.5); a.axhline(0, color='k', lw=.4, ls=':')
    a.text(0.03, 0.97, f"AUC {pj['AUC_core_for_flag']:.2f} (bar 0.75)", transform=a.transAxes, ha='left', va='top', fontsize=6.5)
    cl.to_csv(f'{F}/fig_b2_panel_c.csv', index=False)
    fig.subplots_adjust(left=0.1, right=0.98, top=0.9, bottom=0.3); fig.savefig(f'{F}/fig_b2_core.pdf'); fig.savefig(f'{F}/fig_b2_core.png', dpi=300)

if part == 'b5':
    s = pd.read_csv(f'{A}/b5a_samples.csv'); lr = pd.read_csv(f'{A}/b5b_lrt.csv'); cx = pd.read_csv(f'{A}/b5a_cox.csv')
    fig, ax = plt.subplots(1, 2, figsize=(6.4, 2.8))
    a = ax[0]; rows = []
    for v, colr, lab in [(0, C2, 'G-CIMP-like'), (1, C1, 'CIMP-low')]:
        g = s[(s.cimp_low == v)].dropna(subset=['PFI', 'PFI.time']); t = np.sort(g['PFI.time'].unique()); S = 1.0; xs, ys = [0], [1.0]
        for tt in t:
            d = ((g['PFI.time'] == tt) & (g.PFI == 1)).sum(); n = (g['PFI.time'] >= tt).sum()
            if d: S *= 1 - d / n; xs += [tt / 365.25, tt / 365.25]; ys += [ys[-1], S]
            rows.append(dict(group=lab, time_days=tt, at_risk=int(n), events=int(d), surv=S))
        xs.append(g['PFI.time'].max() / 365.25); ys.append(S)
        a.plot(xs, ys, color=colr, lw=1.2, label=f'{lab} (n={len(g)})')
    r = cx[cx.endpoint == 'PFI'].iloc[0]
    a.text(0.97, 0.97, f'HR {r.HR:.2f} ({r.lo:.2f} to {r.hi:.2f})\np = {r.p:.2f}', transform=a.transAxes, ha='right', va='top', fontsize=7)
    a.set_xlabel('Years'); a.set_ylabel('Progression-free'); a.set_ylim(0, 1.02); a.set_title('a  IDH-mutant glioma'); a.legend(frameon=False, fontsize=6.5, loc='lower left')
    pd.DataFrame(rows).to_csv(f'{F}/fig_b5_panel_a.csv', index=False)
    a = ax[1]; p = lr[lr.endpoint == 'PFI'].reset_index(drop=True)
    for i, rr in p.iterrows():
        if rr.powered and pd.notna(rr.get('p_holm', np.nan)):
            a.barh(i, -np.log10(max(rr.p_holm, 1e-300)), color=C1 if rr.p_holm < 0.01 else C2, height=.6)
        else:
            a.text(0.12, i, 'power-limited', va='center', fontsize=6.5, color=CG)
    a.axvline(2, color='k', lw=.6, ls='--'); a.set_ylim(-0.7, len(p) - 0.3); a.set_xlim(0, 5.6); a.text(2.08, len(p) - 0.45, 'bar: Holm p < 0.01', fontsize=6.5, va='top'); a.set_yticks(range(len(p))); a.set_yticklabels(p.task.str.upper(), fontsize=7)
    a.set_xlabel('-log10 Holm p (late fusion call added)'); a.set_title('b  Late fusion call and PFI')
    p.drop(columns=[c for c in ('cov0', 'added') if c in p]).to_csv(f'{F}/fig_b5_panel_b.csv', index=False)
    save(fig, 'fig_b5_survival')

if part == 'b4':
    t = pd.read_csv(f'{A}/b4_tasks.csv'); g = t[t.status == 'tested'].sort_values('odds_ratio').reset_index(drop=True)
    fig, ax = plt.subplots(1, 2, figsize=(6.8, 5.2), sharey=True, gridspec_kw={'width_ratios': [1.1, 1], 'wspace': 0.08})
    a = ax[0]; XMAX = 300
    for i, r in g.iterrows():
        inf = not np.isfinite(r.odds_ratio)
        a.scatter(XMAX if inf else r.odds_ratio, i, s=16, color=C1 if r.pass_task else C2, marker='>' if inf else 'o', zorder=3)
    a.axvline(1, color='k', lw=.6, ls=':'); a.axvline(2, color='k', lw=.6, ls='--'); a.set_xscale('log'); a.set_xlim(0.3, 700)
    a.text(2.15, -0.9, 'bar: OR 2', fontsize=6.5, va='center')
    a.set_yticks(range(len(g))); a.set_yticklabels([f'{n.replace("_", " ")} ({k})' for n, k in zip(g.task, g.n_shared)], fontsize=6.5); a.set_ylim(-1.5, len(g) - 0.3)
    a.set_xlabel('Odds ratio (boundary flag), triangle = infinite'); a.set_title('a  Shared errors vs other tumors')
    a.scatter([], [], s=16, color=C1, label='Meets bar'); a.scatter([], [], s=16, color=C2, label='Misses bar'); a.legend(frameon=False, fontsize=6.5, loc='lower right')
    a = ax[1]; x = np.arange(len(g))
    a.barh(x + .2, g.flag_rate_shared, .4, color=C1, label='Shared errors'); a.barh(x - .2, g.flag_rate_other, .4, color=C2, label='Other tumors')
    a.set_xlabel('Share with boundary flag'); a.set_title('b  Boundary flag rate'); a.set_xlim(0, 1.05)
    a.legend(frameon=False, fontsize=6.5, loc='upper center', bbox_to_anchor=(0.5, -0.1), ncol=2)
    a.tick_params(axis='y', length=0)
    t.to_csv(f'{F}/fig_b4_panel_ab.csv', index=False)
    fig.subplots_adjust(left=0.2, right=0.98, top=0.95, bottom=0.12); fig.savefig(f'{F}/fig_b4_shared_errors.pdf'); fig.savefig(f'{F}/fig_b4_shared_errors.png', dpi=300)

if part == 'b6':
    d = pd.read_csv(f'{A}/b6_tasks.csv'); res = json.load(open(f'{A}/b6.json'))
    fig, ax = plt.subplots(1, 1, figsize=(3.4, 3.0)); a = ax
    for circ, colr, lab in [(False, C2, 'Non-circular'), (True, C1, 'Circular label')]:
        g = d[d.circular == circ]; a.scatter(g['index'], g.gain_LE, s=14, color=colr, label=f'{lab} (n={len(g)})', linewidths=0)
    a.axhline(1, color='k', lw=.5, ls=':'); a.set_xlabel('Silencing index'); a.set_ylabel('Late fusion / mRNA-only macro-F1')
    a.text(0.97, 0.03, f"all: rho {res['all']['rho']:.2f}, p {res['all']['p_perm']:.2g}\nnon-circular: rho {res['noncircular']['rho']:.2f}, p {res['noncircular']['p_perm']:.2g}",
           transform=a.transAxes, ha='right', va='bottom', fontsize=6.5)
    a.set_ylim(0.84, 1.26); a.set_title('a  Silencing index and fusion gain'); a.legend(frameon=False, fontsize=6.5, loc='upper left')
    d.to_csv(f'{F}/fig_b6_panel_a.csv', index=False)
    save(fig, 'fig_b6_silencing')
