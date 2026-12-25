#!/usr/bin/env python3
"""v204: fast pilot harness for cross-field candidate methods (docs/crossfield_review/).
A candidate is a function f(pf, y, tr, te, ncls, seed) -> test class probabilities, where pf = {omic: matrix} after the shared
training-only prefilter (bench_data_v193.prefilter). Everything is inside the outer training rows; test labels are used only
to score. Same folds, rows and label budgets as all earlier runs. Output: artifacts/bench_v204/<method>/<dataset><lf>/folds.csv,
then a paired comparison with tuned late fusion (late_equal) on the same folds.
Sanity: method 'late_equal_ref' must reproduce the stored late_equal scores exactly.
Usage: python3 pilot_harness_v204.py --method NAME --datasets brca_tcga lgg rosmap kipan brca --folds 10 [--label-frac 0.25]"""
import argparse, importlib, json, sys, time
import numpy as np, pandas as pd
from sklearn.metrics import f1_score
from sklearn.model_selection import StratifiedKFold
from sklearn.preprocessing import LabelEncoder
sys.path.insert(0, '/mnt/disk/sajibacharjeedip/projects/MOSAIC/scripts')
import bench_data_v193 as BD
import run_simple_baselines_v193 as S
SEED = 2026; OUT = BD.ROOT / 'artifacts/bench_v204'


def late_equal_ref(pf, y, tr, te, ncls, seed):
    widths = {o: v.shape[1] for o, v in pf.items()}; X = np.hstack([pf[o] for o in widths])
    return S.per_omic_stack(X, y, tr, te, widths, ncls, StratifiedKFold(3, shuffle=True, random_state=seed))['late_equal'][0]


def get_method(name):
    if name == 'late_equal_ref': return late_equal_ref
    return getattr(importlib.import_module('candidates_v204'), name)


def stored_late_equal(dataset, lf):
    tag = f'_lf{int(round(lf * 100))}' if lf < 1 else ''; g = pd.read_csv(BD.ROOT / f'artifacts/bench_v193/simple/{dataset}{tag}/folds.csv')
    return g[g.method == 'late_equal'].set_index('fold').f1_macro


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--method', required=True); ap.add_argument('--datasets', nargs='+', default=['brca_tcga', 'lgg', 'rosmap', 'brca', 'kipan'])
    ap.add_argument('--folds', type=int, default=10); ap.add_argument('--label-frac', type=float, default=1.0); a = ap.parse_args(); fn = get_method(a.method)
    lf = f'_lf{int(round(a.label_frac * 100))}' if a.label_frac < 1 else ''; rng = np.random.default_rng(0); summary = []
    for d in a.datasets:
        blocks, ystr, _ = BD.load(d); y = LabelEncoder().fit_transform(ystr); ncls = int(y.max()) + 1; out = OUT / a.method / (d + lf); out.mkdir(parents=True, exist_ok=True)
        rows = pd.read_csv(out / 'folds.csv').to_dict('records') if (out / 'folds.csv').exists() else []; done = {r['fold'] for r in rows}
        for fi, (tr, te) in enumerate(BD.folds(d, ystr)):
            if fi >= a.folds: break
            if fi in done: continue
            t0 = time.time(); tr = BD.subsample(tr, y, a.label_frac, SEED + fi); pf = BD.prefilter(blocks, tr)
            _m = sys.modules.get('candidates_v204')
            if _m is not None: _m.CTX = {'dataset': d, 'fold': fi}
            p = fn(pf, y, tr, te, ncls, SEED + fi); f = f1_score(y[te], p.argmax(1), average='macro')
            rows.append({'dataset': d, 'fold': fi, 'method': a.method, 'f1_macro': f, 'acc': float((p.argmax(1) == y[te]).mean()), 'sec': time.time() - t0})
            pd.DataFrame(rows).to_csv(out / 'folds.csv', index=False); np.save(out / f'prob_fold{fi}.npy', p)
            print(f'  {a.method} {d}{lf} fold {fi} f1 {f:.3f} {time.time() - t0:.0f}s', flush=True)
        m = pd.DataFrame(rows).set_index('fold').f1_macro; ref = stored_late_equal(d, a.label_frac); idx = m.index.intersection(ref.index)
        diff = (m[idx] - ref[idx]).values; bs = [rng.choice(diff, len(diff)).mean() for _ in range(4000)]
        summary.append({'dataset': d + lf, 'n': len(idx), 'method': round(m[idx].mean(), 4), 'late_equal': round(ref[idx].mean(), 4), 'diff': round(diff.mean(), 4),
                        'lo': round(np.percentile(bs, 2.5), 4), 'hi': round(np.percentile(bs, 97.5), 4), 'wins': int((diff > 0).sum())})
    s = pd.DataFrame(summary); print(s.to_string(index=False)); s.to_csv(OUT / a.method / f'summary{lf}.csv', index=False)


if __name__ == '__main__':
    main()
