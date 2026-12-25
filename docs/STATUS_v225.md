# Status v225 (protein layer test), pilot

Updated 2026-12-09.

| Step | State |
|---|---|
| Step 0 (E72) | done, commit e090929. 48 tasks, 10 cohorts, K0 no, K3 no, K6 no |
| Code and unit tests | done, 11 tests pass |
| Freeze 1 (E73) | done, commit a5ed66c, sha256 5e06162b8a34ba767161b3d5a6ffc92261207355d8ee9767dd1ec67b9cc29c27 |
| P1 noise and power (E74) | done, scored once. Pair A power 0.478 (below 0.70), pair B 0.968 |
| P2 planted gate and shuffled labels (E75) | done, scored once. G1 0.100 passes, G2 0.133 fails (bar 0.80). K4 fires (late_stack 0.437) |
| Pilot verdict (E76) | KILL by K1, K2 and K4. docs/RESULT_v225_pilot.md |
| Main test (E77 to E80) | not started. Do not start |

Figure: figures/v225_pilot/fig_v225_pilot.png (and .pdf, one CSV per panel). Predictions: ARC artifacts/v225_pilot/.
