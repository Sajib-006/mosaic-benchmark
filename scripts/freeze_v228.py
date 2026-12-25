#!/usr/bin/env python3
"""v228 Freeze 1 (docs/PREREG_v228.md). Run once after the unit tests and before any v228 fit. Writes docs/FREEZE_v228.md and docs/FREEZE_v228.hash. Reads hashes and counts only. Usage: freeze_v228.py ROOT"""
import sys, json, hashlib, glob
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
R = Path(sys.argv[1]); D = R / 'docs'; V = D / 'v228'; SC = Path(__file__).parent
sha = lambda p: hashlib.sha256(Path(p).read_bytes()).hexdigest(); J = lambda p: json.loads(Path(p).read_text())
codes = sorted(set([Path(p).name for p in glob.glob(str(SC / '*v228*')) if not p.endswith('.pyc')] + ['v227_lib.py', 'fit_v227.py', 'scorelib_v227.py']))
code = '\n'.join(f'| scripts/{c} | {sha(SC / c)} |' for c in codes)
pt = J(V / 'planted_v228.json'); k6 = J(V / 'k6_tcga_v228.json')['summary']; fh = J(V / 'fold_hashes_v228.json'); le = J(V / 'le_centre_v228.json')
from fit_v228 import units
uc = {m: len(units(m)) for m in ('real', 'planted', 'k4')}
rows = '\n'.join(f"| {m['name']} | {m['u']} | {m['layer']} | {m['kind']} | {m['draw']} | {m['seed']} | {m['y_sha256'][:16]} |" for m in pt['labels'])
md = f"""# Freeze 1 of v228 (code, data, labels, rules)

Date: 2026-12-22. Plan: docs/PREREG_v228.md. Written before any v228 fit exists. After this file no rule, label, size, row, seed, margin or bar changes. No second pilot, no v229.

## 1. Rules fixed here
1. Everything in docs/PREREG_v228.md sections 3 to 8 is part of this freeze. Key numbers: delta = log(1 / 0.95) = 0.0513. Primary test: pair B (INT_M / INT), 4,000 pooled patients, TOST alpha 0.05, CR2 by cancer type. G1 interval rule only. G2 and K4 and K6 as v227. K3 on the baseline-corrected gain at u = 1.
2. Units: real {uc['real']}, planted {uc['planted']}, k4 {uc['k4']}. The M rows of the 8 pilot labels at sizes 250, 1000, 4000 (draw 0) are read from artifacts/v227/p1.
3. K6 before this freeze: mean R2 {k6['mean_r2']:.3f}, largest {k6['max_r2']:.3f}, fires {k6['K6_fires']} ({k6['n']} labels with u above 0).
4. Descriptive LE check (section 2 of the plan): docs/v228/le_centre_v228.json, sha256 {sha(V / 'le_centre_v228.json')}.
5. Tests: scripts/test_v228.py printed ALL PASSED. The fit script refuses without this file, its .hash file, and the hashes of fit_v228.py, fit_v227.py and v227_lib.py inside this file.
6. Scoring: scripts/score_v228.py, once, after every prediction file exists.

## 2. Code hashes (sha256)

| File | sha256 |
|---|---|
{code}

## 3. Data hashes
- docs/v228/planted_v228.json: {sha(V / 'planted_v228.json')}
- docs/v228/fold_hashes_v228.json: {sha(V / 'fold_hashes_v228.json')} (smallest class count in any 4,000 subsample {fh['min_patients_per_class_in_any_subsample']}, nested {fh['nested']})
- docs/v228/k6_tcga_v228.json: {sha(V / 'k6_tcga_v228.json')}
- data/processed/v228/planted_tcga.npz: {sha(R / 'data/processed/v228/planted_tcga.npz')}
- v227 data files (unchanged, reused): docs/v227/fold_hashes_v227.json {sha(D / 'v227/fold_hashes_v227.json')}, docs/v227/tasklist_v227.json {sha(D / 'v227/tasklist_v227.json')}, data/processed/v227/permutations_v227.npz {sha(R / 'data/processed/v227/permutations_v227.npz')}, docs/v227/SHA256SUMS_v227.txt {sha(D / 'v227/SHA256SUMS_v227.txt')}
- docs/PREREG_v228.md: {sha(D / 'PREREG_v228.md')}

## 4. Planted labels ({len(pt['labels'])})

| Label | u | Layer | Kind | Draw | Seed | y hash |
|---|---|---|---|---|---|---|
{rows}
"""
(D / 'FREEZE_v228.md').write_text(md); (D / 'FREEZE_v228.hash').write_text(sha(D / 'FREEZE_v228.md') + '  FREEZE_v228.md\n'); print('freeze written', sha(D / 'FREEZE_v228.md'))
