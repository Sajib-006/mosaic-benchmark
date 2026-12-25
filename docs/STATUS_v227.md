# Status of v227 (readability frontier), 2026-12-21

State: pilot done and scored. Verdict KILL (K1 and K2 fire). The main study was not started and will not start under this plan.

| Step | State | Where |
|---|---|---|
| Plan | done | docs/PREREG_v227.md, amendment A1 in section 18 |
| Step 0 | done | docs/STEP0_v227.md (E87, E100 to E102) |
| A1 K6 fix | done, K6 clears (TCGA mean -0.176, largest 0.147) | E103 |
| Freeze 1 | done, sha256 c4735d2e957adcbfd0864a7ea5615cb019f5f70f8a2b191b0580ea722e915c68 | E88, commit aa0b0b1 |
| Pilot fits | done on 2026-12-16 and 17 (CPU 23 jobs, falcon A30 12 jobs) | E106 |
| Pilot score | done once, KILL | docs/RESULT_v227_pilot.md, E89 to E91 |
| Freeze 2, main fits, final scoring | not run, pilot killed | E92 to E97 |

Numbers to remember: P1 ratio of mRNA alone to fused with shuffled layers 1.08, 1.22, 1.39 at 250, 1,000 and 4,000 patients (pair B 1.03, 1.03, 1.02). Pilot compute 23.2 CPU node-hours and 34.1 GPU hours.
Files not in git: prediction files in artifacts/v227 on ARC (about 4,600 files), planted label arrays and caches in data/processed/v227 on ARC.
Open for the lead: whether to write a new plan. The two kill causes are fixable by design (a fused row that does not carry three noise heads at 4,000 patients, and a G1 rule that counts units rather than an interval), but any change is a new pre-registration, not a rescue.
