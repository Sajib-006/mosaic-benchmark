#!/usr/bin/env python3
"""v222 power for the outside-TCGA mRNA-only tie test (docs/PREREG_v222_standard.md, analysis 4).
Statistic: mean over new outside tasks of log(macro-F1 MRNA / macro-F1 LE). Test: TOST with margin log(1/m) on both sides,
SE = CR2 cluster standard error (cohort = cluster), df = G - 1. For an intercept-only model CR2 reduces to
V = sum_g S_g^2 / (1 - n_g / N) / N^2, with S_g the sum of residuals in cohort g.
Inputs come only from stored results: v220 outside table (RESULT_v220_transfer.md) and paper/numbers/mrna_vs_le.csv. No model is run."""
import numpy as np
from scipy import stats

MR = np.array([.892, .792, .699, .732, .936, .790, .458, .577, .599, .541]); LE = np.array([.916, .728, .671, .756, .946, .826, .466, .507, .638, .434])
COH = np.array([0, 0, 0, 1, 2, 3, 0, 1, 2, 3])


def cr2_tost(x, g, d):
    """x: sims x N, g: cohort index per task (N,), d: margin on the log scale. Returns TOST p (max of the two one-sided p) and NI p."""
    N = x.shape[1]; G = g.max() + 1; m = x.mean(1, keepdims=True); e = x - m
    V = np.zeros(x.shape[0])
    for k in range(G):
        idx = g == k; n_k = idx.sum()
        if n_k == 0: continue
        V += e[:, idx].sum(1) ** 2 / (1 - n_k / N)
    se = np.sqrt(V) / N; df = max(G - 1, 1); m = m[:, 0]
    p_lo = 1 - stats.t.cdf((m + d) / se, df); p_hi = stats.t.cdf((m - d) / se, df)
    return np.maximum(p_lo, p_hi), p_lo


def main():
    lr = np.log(MR / LE)
    print(f'v220 outside: mean ratio {np.exp(lr.mean()):.4f}, sd of log ratio over tasks {lr.std(ddof=1):.4f}')
    cm = np.array([lr[COH == c].mean() for c in range(4)]); print(f'v220 cohort means of log ratio {np.round(cm, 3)}, sd {cm.std(ddof=1):.4f}')
    p, _ = cr2_tost(lr[None, :], COH, -np.log(0.95)); print(f'v220 10 tasks under the v222 test (descriptive, already seen): TOST p {p[0]:.3f}')
    rng = np.random.default_rng(2026); S = 20000
    print('margin | sd_task | sd_cohort | true ratio | N tasks | G cohorts | P(equivalent) | P(non-inferior)')
    for marg in (0.95, 0.93):
        d = -np.log(marg)
        for sd in (0.06, 0.09, 0.12):
            for tau in (0.0, 0.02, 0.04):
                for mu in (0.0, 0.015, -0.015):
                    for N, G in ((20, 8), (30, 10), (40, 10)):
                        g = np.arange(N) % G
                        x = mu + rng.normal(0, tau, (S, G))[:, g] + rng.normal(0, sd, (S, N))
                        pt, pn = cr2_tost(x, g, d)
                        print(f'{marg} | {sd} | {tau} | {np.exp(mu):.3f} | {N} | {G} | {np.mean(pt < 0.05):.2f} | {np.mean(pn < 0.05):.2f}', flush=True)


if __name__ == '__main__':
    main()
