#!/usr/bin/env python3
"""Fake-data test of the v222 scoring code paths (no real score is read). Run: python tests/test_v222_score.py"""
import os, sys, json, tempfile
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'scripts'))
tmp = Path(tempfile.mkdtemp()); os.environ['V222_ART'] = str(tmp / 'art'); os.environ['V222_SC'] = str(tmp / 'sc'); os.environ['V222_FIG'] = str(tmp / 'fig'); os.environ['V222_SKIP_L1C'] = '1'
import v222_common as C, score_v222_standard as S
rng = np.random.default_rng(0)
# fake curves: MRNA == LE + small noise at every size
for t in C.CURVE_TASKS:
    d0 = tmp / 'art/curves_v222/simple' / t; d0.mkdir(parents=True); (d0 / 'eligibility.json').write_text(json.dumps({str(f): True for f in C.SIZES}))
    for f in C.SIZES:
        d = d0 / f'f{int(round(f * 100)):03d}'; d.mkdir(); rows = []
        for fo in range(10):
            base = 0.6 + 0.2 * f + rng.normal(0, 0.02)
            for m in S.SIMPLE_ROWS: rows.append({'task': t, 'size': f, 'fold': fo, 'method': m, 'f1_macro': base + (0.001 * rng.normal() if m != 'late_equal' else 0)})
        pd.DataFrame(rows).to_csv(d / 'folds.csv', index=False)
S.score_curves(); j = json.loads((tmp / 'sc/curves.json').read_text()); assert j['outcome'] == 'TIE AT EVERY SIZE', j['outcome']
# fake 2a: epigenetic tasks lose more when methylation is dropped (P2 should pass)
for t in C.TASKS63:
    d = tmp / 'art/missing_v222/testtime' / t; d.mkdir(parents=True); rows = []
    for fo in range(5):
        for r in ('late_equal', 'enet_concat', 'l2_concat', 'xgboost', 'mrna_only_lr'):
            rows.append({'task': t, 'fold': fo, 'row': r, 'mode': 'full', 'cond': 'full', 'f1_macro': 0.8})
            for c in ('drop_meth', 'drop_mirna', 'drop_mrna', 'drop_meth_mirna'):
                v = 0.8 * (0.6 if (C.CLASS[t] == 'epigenetic' and c == 'drop_meth') else 0.95); md = ['drop'] if r in ('late_equal', 'mrna_only_lr') else ['mask', 'refit']
                for m in (md if r != 'late_equal' else ['drop', 'mask']): rows.append({'task': t, 'fold': fo, 'row': r, 'mode': m, 'cond': c, 'f1_macro': (np.nan if (r == 'mrna_only_lr' and c == 'drop_mrna') else v + rng.normal(0, 0.01))})
    pd.DataFrame(rows).to_csv(d / 'folds.csv', index=False); (d / 'COMPLETE').write_text('x')
S.score_missing(); j = json.loads((tmp / 'sc/missing.json').read_text()); assert j['P2']['pass'], j['P2']
print('ok score paths')
