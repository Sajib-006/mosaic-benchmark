#!/usr/bin/env python3
"""v222 analysis 5: DIABLO (mixOmics block.splsda) on the benchmark folds (docs/PREREG_v222_standard.md section 6).
Same prefilter as every row (training rows only), then per block the top 2,000 features by training variance, then scripts/run_diablo_v222.R tunes and predicts.
Usage: python diablo_v222.py --task NAME [--folds 10] [--shuffle-control]  (shuffled-label self-test: ucec folds 0 to 2, within 0.05 of chance)"""
import argparse, json, os, platform, subprocess, sys, time, warnings
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import bench_data_v193 as BD
from sklearn.metrics import f1_score
from sklearn.preprocessing import LabelEncoder
warnings.filterwarnings('ignore')
SEED = 2026; TOP = 2000; OUT = BD.ROOT / 'artifacts/diablo_v222'; OM = ['mrna', 'meth', 'mirna']; MAXSEC = 1800


def run_fold(blocks, y, tr, te, fold, ncls, workdir):
    d = Path(workdir); d.mkdir(parents=True, exist_ok=True); pf = BD.prefilter(blocks, tr)
    for o in OM:
        X = pf[o]; keep = np.argsort(-X[tr].var(0))[:TOP] if X.shape[1] > TOP else np.arange(X.shape[1])   # unsupervised, training rows only
        np.savetxt(d / f'tr_{o}.csv', X[np.ix_(tr, keep)], delimiter=',', fmt='%.5g'); np.savetxt(d / f'te_{o}.csv', X[np.ix_(te, keep)], delimiter=',', fmt='%.5g')
    (d / 'ytr.txt').write_text('\n'.join(str(int(v)) for v in y[tr]) + '\n'); (d / 'classes.txt').write_text('\n'.join(str(k) for k in range(ncls)) + '\n')
    t0 = time.time(); r = subprocess.run(['Rscript', str(HERE / 'run_diablo_v222.R'), str(d), str(fold)], capture_output=True, text=True, timeout=MAXSEC + 60); sec = time.time() - t0
    if r.returncode: err = (r.stderr or ''); print('R ERROR LINES', [l for l in err.splitlines() if ('rror' in l or 'xecution' in l or 'object' in l)][-8:], flush=True); (d.parent / f'R_stderr_f{fold}.txt').write_text(err); raise RuntimeError('DIABLO R failed: ' + r.stderr[-500:])
    pred = np.loadtxt(d / 'pred.csv', dtype=int, ndmin=1); P = np.zeros((len(te), ncls)); P[np.arange(len(te)), pred] = 1.0
    return P, sec


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--task', required=True); ap.add_argument('--folds', type=int, default=10); ap.add_argument('--shuffle-control', action='store_true'); a = ap.parse_args()
    blocks, ystr, ids = BD.load(a.task); le = LabelEncoder().fit(ystr); y0 = le.transform(ystr); ncls = len(le.classes_); fl = BD.folds(a.task, ystr)
    d = OUT / ('shuffle_control' if a.shuffle_control else 'runs') / a.task; d.mkdir(parents=True, exist_ok=True); fp = d / 'folds.csv'; rows = [r for r in pd.read_csv(fp).to_dict('records') if r.get('status') == 'ok'] if fp.exists() else []   # a crashed fold is rerun with the same settings, never kept
    for fi in range(min(a.folds, len(fl))):
        if any(r['fold'] == fi for r in rows): continue
        tr, te = fl[fi]; y = y0; yt = None
        if a.shuffle_control:
            y = y0.copy(); r2 = np.random.default_rng(100 + fi); y[tr] = y0[tr][r2.permutation(len(tr))]; yt = y0[te][r2.permutation(len(te))]
        try: P, sec = run_fold(blocks, y, tr, te, fi, ncls, workdir=d / f'work_f{fi}'); status = 'ok'
        except Exception as e:
            print('FAIL', a.task, fi, str(e)[:300], flush=True); P = np.full((len(te), ncls), 1.0 / ncls); P[:, 0] = 1.0; sec = float('nan'); status = 'failed'
        pr = P.argmax(1); info = (d / f'work_f{fi}/info.txt').read_text().strip() if (d / f'work_f{fi}/info.txt').exists() else ''
        rows.append({'task': a.task, 'fold': fi, 'method': 'diablo', 'f1_macro': f1_score(y0[te], pr, average='macro'), 'acc': float((pr == y0[te]).mean()), 'f1_chance': (f1_score(yt, pr, average='macro') if yt is not None else float('nan')),
                     'sec': sec, 'status': status, 'setting': info, 'host': platform.node()})
        pd.DataFrame(rows).to_csv(fp, index=False); pd.DataFrame(P, columns=[f'p_{c}' for c in le.classes_]).assign(task=a.task, fold=fi, method='diablo', idx=te, truth=ystr[te]).to_csv(d / f'pred_fold{fi}.csv', index=False)
        print(f'  diablo {a.task} fold {fi} {sec:.0f}s f1 {rows[-1]["f1_macro"]:.3f} {info}', flush=True)
        import shutil; shutil.rmtree(d / f'work_f{fi}', ignore_errors=True)
    (d / 'COMPLETE').write_text('complete\n')


if __name__ == '__main__':
    main()
