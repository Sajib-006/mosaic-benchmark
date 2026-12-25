#!/usr/bin/env python3
"""v222 analysis 3: runtime and memory on an exclusive node (docs/PREREG_v222_standard.md section 4). Descriptive.
Tasks f_paad_grade (173), ucec (398), kipan (641); folds 0 and 1. Every row runs in its own process (so peak resident memory is per row).
Per row and fold: seconds for tuning, one final fit and prediction; peak resident memory (ru_maxrss); peak GPU memory (torch max_memory_allocated and an nvidia-smi poll);
thread counts; test macro-F1 (checked against the stored fold score, the timed code is the benchmarked code).
    driver : python runtime_v222.py --node cpu|gpu          (CPU node: simple rows, MRNA, late fusion, DIABLO if present; GPU node: deep rows and XGB on cuda)
    one    : python runtime_v222.py --one --task T --fold F --row R --out FILE"""
import argparse, json, os, platform, resource, subprocess, sys, threading, time, warnings
from pathlib import Path
import numpy as np, pandas as pd
HERE = Path(__file__).resolve().parent; sys.path.insert(0, str(HERE))
import v222_common as C
import bench_data_v193 as BD
warnings.filterwarnings('ignore')
SEED = 2026; TASKS = ['f_paad_grade', 'ucec', 'kipan']; FOLDS = [0, 1]; OUT = BD.ROOT / 'artifacts/runtime_v222'
CPU_ROWS = ['late_fusion', 'enet_concat', 'l2_concat', 'svm_rbf', 'xgboost', 'mrna_only_lr', 'diablo']
GPU_ROWS = ['xgboost_cuda', 'mmdynamics', 'mogonet', 'cmgl', 'tabpfnwide']
STORED = {'late_fusion': 'late_equal', 'enet_concat': 'enet_concat', 'l2_concat': 'l2_concat', 'svm_rbf': 'svm_rbf', 'xgboost': 'xgboost', 'xgboost_cuda': 'xgboost'}


class GpuPoll(threading.Thread):
    def __init__(self): super().__init__(daemon=True); self.peak = 0; self.stop = False; self.base = self.read()
    def read(self):
        try: return max(int(x) for x in os.popen('nvidia-smi --query-gpu=memory.used --format=csv,noheader,nounits').read().split())
        except Exception: return 0
    def run(self):
        while not self.stop: self.peak = max(self.peak, self.read()); time.sleep(0.5)


def one(task, fold, row, out):
    from sklearn.metrics import f1_score
    from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold
    from sklearn.preprocessing import LabelEncoder
    from sklearn.base import clone
    blocks, ystr, _ = BD.load(task); le = LabelEncoder().fit(ystr); y = le.transform(ystr); ncls = len(le.classes_); tr, te = BD.folds(task, ystr)[fold]
    gp = None
    if row in GPU_ROWS:
        gp = GpuPoll(); gp.start()
        import torch; torch.cuda.reset_peak_memory_stats()
    t_all = time.time(); pf = BD.prefilter(blocks, tr); t_pre = time.time() - t_all; widths = {o: v.shape[1] for o, v in pf.items()}; X = np.hstack([pf[o] for o in widths]); res = {}
    if row in ('enet_concat', 'l2_concat', 'svm_rbf', 'xgboost', 'xgboost_cuda'):
        import run_simple_baselines_v193 as S
        name = 'xgboost' if row.startswith('xgboost') else row; pipe, space = S.spaces(widths, ncls, 'cuda' if row == 'xgboost_cuda' else 'cpu')[name]; inner = StratifiedKFold(3, shuffle=True, random_state=SEED + fold)
        rs = RandomizedSearchCV(pipe, space, n_iter=S.NITER, cv=inner, scoring='f1_macro', random_state=SEED, n_jobs=6 if name != 'xgboost' else 3, error_score=0)
        t1 = time.time(); rs.fit(X[tr], y[tr]); t_tune = time.time() - t1; t1 = time.time(); clone(rs.best_estimator_).fit(X[tr], y[tr]); t_fit = time.time() - t1; t1 = time.time(); p = rs.predict_proba(X[te]); t_pred = time.time() - t1
    elif row == 'late_fusion':
        import run_simple_baselines_v193 as S
        inner = StratifiedKFold(3, shuffle=True, random_state=SEED + fold); t1 = time.time(); r = S.per_omic_stack(X, y, tr, te, widths, ncls, inner); t_tune = time.time() - t1; t_fit = t_pred = float('nan'); p = r['late_equal'][0]
    elif row == 'mrna_only_lr':
        import candidates_v204 as K
        t1 = time.time(); p = K.mrna_only_lr(pf, y, tr, te, ncls, SEED + fold); t_tune = time.time() - t1; t_fit = t_pred = float('nan')
    elif row == 'diablo':
        import diablo_v222 as DB
        t1 = time.time(); p, t_fit = DB.run_fold(blocks, y, tr, te, fold, ncls, workdir=str(out) + '_diablo'); t_tune = time.time() - t1; t_pred = float('nan')
    else:
        import run_deep_baselines_v193 as D
        if row in ('mmdynamics', 'mogonet'):
            run, grid = (D.mmdyn_run, D.MM_GRID) if row == 'mmdynamics' else (D.mogonet_run, D.mo_grid(task))
            p, _, extra, t_tune, t_fit = D.select_and_fit(run, grid, pf, y, tr, te, SEED + fold, ncls); t_pred = float('nan')
        elif row == 'cmgl': p, kk, t_tune = D.cmgl_fit(pf, y, tr, te, fold, ncls); t_fit = t_pred = float('nan')
        else: p, t_fit, t_pred = D.tabpfnwide_fit(pf, y, tr, te, ncls); t_tune = 0.0
    wall = time.time() - t_all; f = float(f1_score(y[te], p.argmax(1), average='macro')); rec = {'task': task, 'n': len(y), 'fold': fold, 'row': row, 'f1_macro': f, 'sec_prefilter': t_pre, 'sec_tuning': t_tune, 'sec_single_fit': t_fit,
        'sec_predict': t_pred, 'sec_wall': wall, 'max_rss_gb': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e6, 'max_rss_children_gb': resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1e6,
        'host': platform.node(), 'cpus_visible': len(os.sched_getaffinity(0)), 'omp_threads': os.environ.get('OMP_NUM_THREADS'), 'slurm_job': os.environ.get('SLURM_JOB_ID')}
    if gp is not None:
        import torch; gp.stop = True; rec.update({'gpu_torch_peak_gb': torch.cuda.max_memory_allocated() / 1e9, 'gpu_smi_peak_gb': max(gp.peak - gp.base, 0) / 1024, 'gpu': os.popen('nvidia-smi --query-gpu=name --format=csv,noheader').read().strip()})
    # check against the stored fold score (L1c rules): same rule as analysis 1
    key = STORED.get(row); sp = BD.ROOT / f'artifacts/bench_v193/simple/{task}/folds.csv'
    if key and sp.exists():
        g = pd.read_csv(sp); g = g[(g.fold == fold) & (g.method == key)]
        if len(g): rec['stored_f1'] = float(g.f1_macro.iloc[0])
    if row == 'mrna_only_lr':
        mp = BD.ROOT / f'artifacts/bench_v204/mrna_only_lr/{task}/folds.csv'
        if mp.exists(): g = pd.read_csv(mp); g = g[g.fold == fold]; rec['stored_f1'] = float(g.f1_macro.iloc[0]) if len(g) else float('nan')
    Path(out).write_text(json.dumps(rec))


def driver(node, rows=None):
    OUT.mkdir(parents=True, exist_ok=True); rows = rows or (CPU_ROWS if node == 'cpu' else GPU_ROWS); env = dict(os.environ)
    (OUT / f'env_{node}.json').write_text(json.dumps({'node': platform.node(), 'cpus': len(os.sched_getaffinity(0)), 'slurm_job': os.environ.get('SLURM_JOB_ID'), 'nodelist': os.environ.get('SLURM_JOB_NODELIST'),
        'exclusive_requested': True, 'gpu': os.popen('nvidia-smi --query-gpu=name,memory.total --format=csv,noheader').read().strip()}))
    for t in TASKS:
        for fo in FOLDS:
            for r in rows:
                if r == 'diablo' and not (HERE / 'diablo_v222.py').exists(): continue
                f = OUT / f'{node}_{t}_f{fo}_{r}.json'
                if f.exists(): continue
                t0 = time.time(); pr = subprocess.run([sys.executable, str(HERE / 'runtime_v222.py'), '--one', '--task', t, '--fold', str(fo), '--row', r, '--out', str(f)], env=env, capture_output=True, text=True)
                print(t, fo, r, f'{time.time() - t0:.0f}s', 'rc', pr.returncode, pr.stderr[-300:] if pr.returncode else '', flush=True)
                (OUT / 'logs').mkdir(exist_ok=True); (OUT / 'logs' / f'{node}_{t}_f{fo}_{r}.log').write_text(pr.stdout + '\n' + pr.stderr)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--one', action='store_true'); ap.add_argument('--node'); ap.add_argument('--task'); ap.add_argument('--fold', type=int); ap.add_argument('--row'); ap.add_argument('--out'); ap.add_argument('--rows', nargs='+')
    a = ap.parse_args()
    if a.one: one(a.task, a.fold, a.row, a.out)
    else: driver(a.node, a.rows)
