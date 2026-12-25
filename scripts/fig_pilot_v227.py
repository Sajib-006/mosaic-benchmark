#!/usr/bin/env python3
"""v227 pilot figure (docs/RESULT_v227_pilot.md). Reads the CSVs and JSON written by score_pilot_v227.py. Writes one CSV per panel and figures/v227_pilot/pilot_v227.png and .pdf. Computes no new score. Usage: fig_pilot_v227.py ROOT"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
R = Path(sys.argv[1]); F = R / 'figures/v227_pilot'; d = json.loads((R / 'docs/v227/pilot_scores_v227.json').read_text()); D = float(np.log(1 / 0.95))
plt.rcParams.update({'font.family': ['Arial', 'Liberation Sans', 'DejaVu Sans'], 'font.size': 8, 'axes.spines.top': False, 'axes.spines.right': False})
W1 = pd.read_csv(F / 'p1_per_cell.csv'); G = pd.read_csv(F / 'p2_gain_by_u.csv'); U = pd.read_csv(F / 'p2_per_unit.csv')
a = W1.groupby('size')[['yA', 'yB']].agg(['mean', 'sem']); a.columns = ['yA_mean', 'yA_sem', 'yB_mean', 'yB_sem']; a = a.reset_index(); a['ratioA'] = np.exp(a.yA_mean); a['ratioB'] = np.exp(a.yB_mean); a.to_csv(F / 'panel_a_noise_by_size.csv', index=False)
b = G[G.arm_mode == 'p2p'].groupby(['size', 'layer', 'u'])[['gA', 'gB', 'gO']].mean().reset_index(); b.to_csv(F / 'panel_b_gain_by_u_pooled.csv', index=False)
c = G[G.arm_mode == 'p2s'].groupby(['size', 'layer', 'u'])[['gA', 'gB', 'gO']].mean().reset_index(); c.to_csv(F / 'panel_c_gain_single_cancer.csv', index=False)
rows = []
for k, v in d['P2']['gates']['G1'].items():
    for pair, x in v.items(): rows.append(dict(arm_size=k, row=pair, share_above_delta=x['share'], mean_gain=x['ci']['mu'], hi90=x['ci']['hi'], n_units=x['n'], passes=x['pass_']))
pd.DataFrame(rows).to_csv(F / 'panel_d_false_detection_u0.csv', index=False)
k4 = [dict(arm='single', row=r, D=v['D'], band=v['band'], outside=v['outside']) for r, v in d['P3']['single'].items()] + [dict(arm='pooled', row=r, D=v['D'], band=v['band'], outside=v['outside']) for r, v in d['P3']['pooled'].items()]
pd.DataFrame(k4).to_csv(F / 'panel_e_shuffled_labels.csv', index=False)
col = {'meth': '#0072B2', 'mirna': '#D55E00', 'rppa': '#009E73'}
fig, ax = plt.subplots(2, 3, figsize=(7.2, 4.6)); ax = ax.ravel()
ax[0].errorbar(a['size'], a.ratioA, yerr=a.ratioA * a.yA_sem, marker='o', color='#444', label='MRNA / LE'); ax[0].errorbar(a['size'], a.ratioB, yerr=a.ratioB * a.yB_sem, marker='s', color='#CC79A7', label='INT_M / INT')
ax[0].axhspan(0.95, 1 / 0.95, color='#ddd', alpha=.6); ax[0].set_xscale('log'); ax[0].set_xticks([250, 1000, 4000]); ax[0].set_xticklabels(['250', '1,000', '4,000']); ax[0].minorticks_off(); ax[0].set_xlabel('Training patients'); ax[0].set_ylabel('Ratio, layers shuffled'); ax[0].legend(frameon=False); ax[0].set_title('Noise of the H2 test')
for i, (tab, sizes, nm) in enumerate(((b, (250, 4000), 'Pooled TCGA'),)):
    for l in col:
        for n, ls in zip(sizes, ('--', '-')):
            t = tab[(tab['size'] == n) & (tab.layer == l)].sort_values('u'); ax[1].plot(t.u, t.gB, ls, color=col[l], marker='o', ms=3, label=f'{l} {n}' if ls == '-' else None)
    o = tab[tab['size'] == 4000].groupby('u').gO.mean(); ax[1].plot(o.index, o.values, ':', color='k', label='oracle 4000'); ax[1].axhline(D, color='r', lw=.6); ax[1].set_xlabel('Planted layer-only share u'); ax[1].set_ylabel('Gain, pair B'); ax[1].legend(frameon=False, fontsize=6); ax[1].set_title('Pooled TCGA')
for l in col:
    for n, ls in zip((100, 240), ('--', '-')):
        t = c[(c['size'] == n) & (c.layer == l)].sort_values('u'); ax[2].plot(t.u, t.gB, ls, color=col[l], marker='o', ms=3)
o = c[c['size'] == 240].groupby('u').gO.mean(); ax[2].plot(o.index, o.values, ':', color='k'); ax[2].axhline(D, color='r', lw=.6); ax[2].set_xlabel('Planted layer-only share u'); ax[2].set_ylabel('Gain, pair B'); ax[2].set_title('Single cancers')
r = pd.read_csv(F / 'panel_d_false_detection_u0.csv'); r['lab'] = r.arm_size + ' ' + r.row; ax[3].barh(r.lab, r.share_above_delta, color=np.where(r.passes, '#888', '#d33')); ax[3].set_xlabel('Share of u = 0 units with gain above 5 percent'); ax[3].tick_params(axis='y', labelsize=5); ax[3].set_title('False detection (G1)')
e = pd.DataFrame(k4); e = e[e.arm == 'single']; ax[4].errorbar(e.D, range(len(e)), xerr=e.band, fmt='o', color='#444', ms=3); ax[4].set_yticks(range(len(e))); ax[4].set_yticklabels(e.row, fontsize=5); ax[4].axvline(0, color='k', lw=.4); ax[4].set_xlabel('Mean deviation from chance, with band'); ax[4].set_title('Shuffled labels, single cancers')
ax[5].axis('off'); ax[5].text(0, .9, 'Kill rules\n' + '\n'.join(f'{k}: {"fires" if v else "does not fire"}' for k, v in d['fired'].items()) + '\n\nVerdict: ' + d['verdict'], va='top', fontsize=9)
fig.tight_layout(); fig.savefig(F / 'pilot_v227.png', dpi=200); fig.savefig(F / 'pilot_v227.pdf'); print('ok')
