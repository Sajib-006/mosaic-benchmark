#!/usr/bin/env python3
"""v212 bio: LGG probe-level G3 vs G2 (descriptive, all 508 rows) and CIMP-high vs low probe counts. Old cohort only."""
import sys, numpy as np, pandas as pd
from pathlib import Path
from scipy.stats import ttest_ind
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
import pad_features_v210 as PF
ROOT = Path(__file__).resolve().parents[1]; OUT = ROOT / 'artifacts/bench_v212/biomarkers'
z = np.load(ROOT / 'data/raw/bench_v192/sets/lgg.npz', allow_pickle=True); y = z['y'].astype(str); B = z['meth_X']; cols = np.asarray(z['meth_cols']).astype(str)
B = np.where(np.isnan(B), np.nanmedian(B, 0), B)
a, b = y == 'G3', y == 'G2'; t, p = ttest_ind(B[a], B[b], equal_var=False)
cm = PF.load_cpg_map().groupby('cg').agg(genes=('symbol', lambda s: ';'.join(dict.fromkeys(s))), promoter=('promoter', 'max')).reset_index()
df = pd.DataFrame({'cg': cols, 'mean_beta_G3': B[a].mean(0), 'mean_beta_G2': B[b].mean(0), 't': t, 'p': p}); df['diff_G3_minus_G2'] = df.mean_beta_G3 - df.mean_beta_G2
df = df.merge(cm, on='cg', how='left'); n = len(df); df['q_BH'] = np.minimum.accumulate((df.p.fillna(1).sort_values().values * n / np.arange(1, n + 1))[::-1])[::-1].clip(max=1)[np.argsort(np.argsort(df.p.fillna(1).values))]
df = df.sort_values('t', ascending=False); pd.concat([df.head(30), df.tail(30)]).to_csv(OUT / 'lgg_top_cpg.csv', index=False)
print('n probes', n, 'q<0.05 up G3', int(((df.q_BH < .05) & (df.t > 0)).sum()), 'up G2', int(((df.q_BH < .05) & (df.t < 0)).sum()), 'max |diff|', float(df.diff_G3_minus_G2.abs().max()))
print('lgg cpg done')
