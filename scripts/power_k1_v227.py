#!/usr/bin/env python3
"""v227 step 0 item 9: the K1 power function with the real cell counts per cancer type (docs/v227/counts_v227.json). No data is read except label counts.
power_tie(sd_cell, sd_cancer, cells) : power of the TOST tie test at 4,000 (true ratio 1.0).   power_flat(sd_cell, sd_cancer, cells): power of the flat-slope TOST (true slope 0).
Same CR2 form and the same draws as scripts/power_v227_plan.py (functions imported from it). Usage: power_k1_v227.py ROOT [--check]
--check runs the function on the plan's cell structure (70 cells in 14 cancer types, 50 in 12) and prints the plan's table rows next to the planning script's values."""
import sys, json, io, contextlib
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).parent))
with contextlib.redirect_stdout(io.StringIO()): import power_v227_plan as PP
D, DS = PP.D, PP.DS
def cells_per_cancer(root):
    t = json.loads((Path(root) / 'docs/v227/tasklist_v227.json').read_text())['tasks']; cnt = {}
    for x in t:
        for c in x['cells']: cnt[c] = cnt.get(c, 0) + 1
    return cnt
def clusters(cnt): return PP.cl(list(cnt.values()))
def power_tie(sd_cell, sd_cancer, g, mu=0.0): return float(PP.tost(mu, sd_cell, sd_cancer, g, D))
def power_flat(sd_slope, sd_cancer, g, mu=0.0): return float(PP.tost(mu, sd_slope, sd_cancer, g, DS))
if __name__ == '__main__':
    root = sys.argv[1]; cnt = cells_per_cancer(root); g = clusters(cnt); print('real cells', len(g), 'in', len(cnt), 'cancer types', dict(sorted(cnt.items(), key=lambda kv: -kv[1])))
    rows = {'tie 0.055/0': (0.055, 0.0), 'tie 0.093/0.03': (0.093, 0.03), 'tie 0.110/0.078': (0.110, 0.078)}
    for k, (a, b) in rows.items(): print(f'{k}: power {power_tie(a, b, g):.2f}')
    for k, (a, b, mu) in {'flat pair A 0.014/0.004': (0.014, 0.004, 0.0), 'flat pair A with fall 0.006': (0.014, 0.004, -0.006), 'flat pair B 0.033/0.004': (0.033, 0.004, 0.0), 'call a real fall pair B': (0.033, 0.004, -0.0128)}.items():
        print(f'{k}: power {power_flat(a, b, g, mu) if "fall" not in k or "call" not in k else float(PP.upper_below(mu, a, b, g, 0.0)):.2f}')
    if '--check' in sys.argv:
        plan = PP.cl([5] * 14); floor = PP.cl([4] * 10 + [5, 5])
        print('check plan 70/14 :', 'tie .093/.03', round(power_tie(0.093, 0.03, plan), 2), '(plan 0.92)', 'tie .11/.078', round(power_tie(0.11, 0.078, plan), 2), '(plan 0.23)', 'flat A', round(power_flat(0.014, 0.004, plan), 2), '(plan 1.00)', 'flat B', round(power_flat(0.033, 0.004, plan), 2), '(plan 0.80)')
        print('check floor 50/12:', 'tie .093/.03', round(power_tie(0.093, 0.03, floor), 2), '(plan 0.82)', 'tie .11/.078', round(power_tie(0.11, 0.078, floor), 2), '(plan 0.16)', 'flat B', round(power_flat(0.033, 0.004, floor), 2), '(plan 0.61)')
