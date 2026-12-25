# v211 round 1 screen result (INTERIM, 2026-11-04 21:00)

Plan: docs/PLAN_v211_crossdomain_methods.md. Old sets only, CPU only, no f_* file touched. Reference file artifacts/bench_v211/refs/refs_long.csv, sha256 438c8582f3a74fb0868b46e63e6c97542113fdee59ab1ee91445c65333a2c6c7. P3-X and P4-X values match stage0_choose_10sets.log for all 10 sets.
Full per-set tables: artifacts/bench_v211/<idea>/decision_stage1.md and .json.

## Stage 1 (folds 0-2), rules 4.4 and 4.6 applied by screen_eval_v211.py

| Idea | mean F1 (9 sets) | mean / max regret1 | worst gain vs LE | prad gain vs LE | hnsc gain vs LE | Verdict |
|---|---|---|---|---|---|---|
| QAGG | 0.8491 | 0.0098 / 0.0431 | -0.0293 (coadread) | +0.0727 | +0.0639 | KILL |
| EBSEL | 0.8521 | 0.0068 / 0.0616 | -0.0477 (coadread) | +0.0813 | +0.0624 | KILL |
| ARB | running | | | | | pending |

Reference on the same folds: P4-X mean/max regret1 0.0072 / 0.0438, P3-X 0.0144 / 0.0667, P7-X 0.0115 / 0.0726, LST 0.0208 / 0.0410.

QAGG: C1 fails (coadread -0.029, stad -0.010, brca_tcga -0.005 ok; limit -0.010), C2 fails (max regret1 0.0431 > 0.030). Kill rule K2 (gain below -0.010) fires. K1 (max regret1 at least 0.005 below P3-X) holds in its favour, unit tests pass.
EBSEL: C1 and C2 fail (coadread gain -0.048, max regret1 0.0616). Kill K2 (gain below -0.015) fires. Median shrinkage 0.79 (fine), stability change share 0.157 (fine), mean regret1 0.0068 is 0.0047 below P7-X (fine), unit tests pass. Only the coadread worst case kills it.

## ARB
Self-test and stage 1 are running (tmux mosaic_v211, windows arb and arbtest2). Stage 2 and 4.5 are not run yet.
