#!/usr/bin/env python3
"""v227 planning power (docs/PREREG_v227.md section 7). No data is read and no model is run.
Every SD below is a stored number from v222, v225 or v226 (source named next to it).
Statistic: mean over units of y, CR2 cluster standard error (cancer type = cluster), t with G - 1 df.
Same form as scripts/power_v222.py and v225_lib.power_low_side. Seed 2027, 20,000 simulations per row."""
import numpy as np
from scipy import stats

rng = np.random.default_rng(2027); S = 20000
D = -np.log(0.95)          # 0.0513, the 5 percent margin on the log scale
DS = D / 4                 # 0.0128 per doubling: 5 percent over the four doublings from 250 to 4,000


def cr2(x, g):
    N = x.shape[1]; G = g.max() + 1; m = x.mean(1, keepdims=True); e = x - m; V = np.zeros(x.shape[0])
    for k in range(G):
        i = g == k; V += e[:, i].sum(1) ** 2 / (1 - i.sum() / N)
    return m[:, 0], np.sqrt(V) / N, G - 1


def draw(mu, sd, tau, g):
    return mu + rng.normal(0, tau, (S, g.max() + 1))[:, g] + rng.normal(0, sd, (S, len(g)))


def tost(mu, sd, tau, g, d):
    m, se, df = cr2(draw(mu, sd, tau, g), g)
    return np.mean(np.maximum(1 - stats.t.cdf((m + d) / se, df), stats.t.cdf((m - d) / se, df)) < 0.05)


def upper_below(mu, sd, tau, g, d):
    m, se, df = cr2(draw(mu, sd, tau, g), g); return np.mean(m + stats.t.ppf(0.95, df) * se < d)


def lower_above(mu, sd, tau, g, d):
    m, se, df = cr2(draw(mu, sd, tau, g), g); return np.mean(m - stats.t.ppf(0.95, df) * se > d)


def cl(sizes): return np.repeat(np.arange(len(sizes)), sizes)


PLAN = cl([9, 8, 7, 7, 6, 6, 5, 5, 4, 4, 3, 3, 2, 1])     # 70 cells in 14 cancer types (planning guess)
FLOOR = cl([7, 6, 5, 5, 4, 4, 4, 4, 3, 3, 3, 2])          # 50 cells in 12 cancer types (the K0 floor)

print('A. H2 level: TOST at 4,000 patients, true ratio 1.0, margin 0.95 to 1.053')
print('cell SD | cancer SD | power 70 cells, 14 cancers | power 50 cells, 12 cancers | source')
for sd, tau, src in ((0.031, 0.0, 'v222 outside, 30 tasks, SE 0.0057'), (0.055, 0.0, 'v222 curves at full size, 18 tasks, SE 0.0122'),
                     (0.06, 0.02, 'middle'), (0.093, 0.0, 'v225 pair B at about 100 patients'), (0.093, 0.03, 'v225 pair B plus a cancer SD'),
                     (0.110, 0.078, 'v225 pair A at about 100 patients, shuffled layers')):
    print(f'{sd} | {tau} | {tost(0, sd, tau, PLAN, D):.2f} | {tost(0, sd, tau, FLOOR, D):.2f} | {src}')

print('\nB. H2 slope: TOST, margin 0.0128 per doubling')
print('cell slope SD | cancer slope SD | true slope | power 70/14 | power 50/12 | source')
for sd, src in ((0.014, 'v222 MRNA/LE: SE 0.0033 with 18 tasks'), (0.023, 'between the two'), (0.033, 'v222 MRNA/INT: SE 0.0078 with 18 tasks')):
    for tau in (0.0, 0.004):
        for mu in (0.0, -0.006):
            print(f'{sd} | {tau} | {mu} | {tost(mu, sd, tau, PLAN, DS):.2f} | {tost(mu, sd, tau, FLOOR, DS):.2f} | {src}')

print('\nC. H2 slope: power to call a real fall (upper end of the 90 percent interval below 0)')
for sd in (0.014, 0.033):
    for mu in (-0.0128, -0.02):
        print(f'cell slope SD {sd} | cancer SD 0.004 | true slope {mu} | {upper_below(mu, sd, 0.004, PLAN, 0.0):.2f} | {upper_below(mu, sd, 0.004, FLOOR, 0.0):.2f}')

print('\nD. H1b, single-cancer arm: upper end of the 90 percent interval of the mean gain at u = 0.5 below 0.0513 (7 cancers)')
print('labels per cancer and layer | true gain | unit SD | cancer SD | power | source of the SD')
for per in (2, 4, 6):
    g = cl([per] * 7)
    for mu in (0.005, 0.02):
        for sd, tau, src in ((0.077, 0.023, 'v225 pair B at u 0.5, about 100 patients'), (0.05, 0.023, 'same, cells of 300 or more'), (0.095, 0.042, 'v225 pair A at u 0.5')):
            print(f'{per} | {mu} | {sd} | {tau} | {upper_below(mu, sd, tau, g, D):.2f} | {src}')

print('\nE. Oracle gate, single-cancer arm: lower end of the 90 percent interval of the oracle gain at u = 0.5 above 0.0513 (7 cancers)')
for per in (2, 4):
    g = cl([per] * 7)
    for mu, sd, tau in ((0.126, 0.073, 0.022), (0.126, 0.05, 0.022), (0.10, 0.073, 0.022)):
        print(f'{per} labels per cancer | true oracle gain {mu} | unit SD {sd} | cancer SD {tau} | power {lower_above(mu, sd, tau, g, D):.2f}')

print('\nF. Share of units the oracle detects at u = 0.5 (gain above 0.0513), bar 0.80')
for mu, sd in ((0.126, 0.073), (0.126, 0.05), (0.144, 0.055)):
    p = 1 - stats.norm.cdf((D - mu) / sd)
    print(f'true gain {mu} SD {sd}: unit detection {p:.2f}; P(share at least 0.80) with 42 units {1 - stats.binom.cdf(33, 42, p):.2f}, with 84 units {1 - stats.binom.cdf(67, 84, p):.2f}')

print('\nG. Pooled arm, planted, one layer and one size: 19 cancers x 2 kinds = 38 units')
g = cl([2] * 19)
for mu, sd, tau in ((0.0, 0.08, 0.02), (0.02, 0.08, 0.02), (0.10, 0.08, 0.02), (0.126, 0.10, 0.03)):
    print(f'true gain {mu} | unit SD {sd} | cancer SD {tau} | P(upper end below 0.0513) {upper_below(mu, sd, tau, g, D):.2f} | P(lower end above 0.0513) {lower_above(mu, sd, tau, g, D):.2f}')

print('\nH. H1a: gain at u = 0.5 rises with size (lower end of the 90 percent interval of the slope above 0), 38 units, 19 cancers')
for mu in (0.0125, 0.025):
    for sd in (0.025, 0.04):
        print(f'true slope of the gain per doubling {mu} | unit slope SD {sd} | cancer SD 0.005 | power {lower_above(mu, sd, 0.005, g, 0.0):.2f}')
