#!/usr/bin/env python3
"""v193 step 2: published deep baselines on the fixed folds (docs/PLAN_v193_method.md, docs/PROTOCOL_CONSISTENCY_v193.md).

Official model code of MMDynamics, MOGONET, CMGL and TabPFN-Wide, wrapped so that:
- folds, prefilter and metrics are the shared ones (bench_data_v193),
- supervised feature selection (ANOVA top-k per omic) and scaling are fit on training rows only,
- settings and the number of epochs are chosen on an inner 20% validation split of the outer training part,
  never on the outer test fold; the final model is refit on the whole outer training part,
- each method keeps the settings its own paper describes (up to 20 combinations) plus the ANOVA feature count in {500, 1000, 2000}.
CMGL uses its own validation-based early stopping and k search. TabPFN-Wide is in-context: no tuning.
Run with the venv python: venvs/bench193/bin/python scripts/run_deep_baselines_v193.py --method mmdynamics --dataset rosmap
"""
from pathlib import Path
import argparse, copy, itertools, json, os, platform, random, sys, tempfile, time, warnings
import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from sklearn.feature_selection import f_classif
from sklearn.metrics import accuracy_score, f1_score, roc_auc_score
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import LabelEncoder

sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'scripts'))
import bench_data_v193 as BD

ROOT = BD.ROOT; OUT = ROOT / 'artifacts/bench_v193/deep'; EXT = ROOT / 'external'; SEED = 2026; MAXSET = 20; HOST = platform.node()
KS = [500, 1000, 2000]; warnings.filterwarnings('ignore')
np.asscalar = lambda a: a.item()          # numpy 2 removed asscalar; MOGONET's utils still call it (same behaviour)
DEV = torch.device('cuda' if torch.cuda.is_available() else 'cpu')


def seed_all(s):
    random.seed(s); np.random.seed(s); torch.manual_seed(s); torch.cuda.manual_seed_all(s)


def anova_select(X, y, rows, k):
    """Top-k columns by ANOVA F computed on `rows` only."""
    Xr = np.nan_to_num(X[rows]); f = np.nan_to_num(f_classif(Xr, y[rows])[0]); return np.argsort(-f)[:min(k, X.shape[1])]


def minmax(Xtr, Xother):
    lo, hi = Xtr.min(0, keepdims=True), Xtr.max(0, keepdims=True) + 1e-10
    return (Xtr - lo) / (hi - lo + 0), [(x - lo) / (hi - lo + 0) for x in Xother]


def prep_views(pf, y, tr_rows, other_rows_list, k):
    """ANOVA top-k per omic on tr_rows, min-max with training statistics. Returns (list of train arrays, list of lists of other arrays)."""
    trs, others = [], [[] for _ in other_rows_list]
    for o, X in pf.items():
        cols = anova_select(X, y, tr_rows, k); Xtr, rest = minmax(X[np.ix_(tr_rows, cols)], [X[np.ix_(r, cols)] for r in other_rows_list])
        trs.append(Xtr.astype(np.float32)); [others[i].append(rest[i].astype(np.float32)) for i in range(len(rest))]
    return trs, others


def macro(y, prob): return f1_score(y, prob.argmax(1), average='macro')


# ------------------------------------------------------------------ MMDynamics (official model.py)
def mmdyn_run(tr_views, ytr, ev_views, yev, p, ncls, max_epochs=1500, stop_epoch=None):
    sys.path.insert(0, str(EXT / 'mmdynamics')); from model import MMDynamic
    seed_all(SEED); dims = [x.shape[1] for x in tr_views]; model = MMDynamic(dims, [p['hidden']], ncls, dropout=p['dropout']).to(DEV)
    opt = torch.optim.Adam(model.parameters(), lr=p['lr'], weight_decay=1e-4); sch = torch.optim.lr_scheduler.StepLR(opt, step_size=500, gamma=0.2)
    Xt = [torch.tensor(x, device=DEV) for x in tr_views]; Xe = [torch.tensor(x, device=DEV) for x in ev_views]; yt = torch.tensor(ytr, device=DEV)
    track = []
    for ep in range(1, (stop_epoch or max_epochs) + 1):
        model.train(); opt.zero_grad(); loss, _ = model(Xt, yt); torch.mean(loss).backward(); opt.step(); sch.step()
        if stop_epoch is None and ep % 50 == 0 or ep == stop_epoch:
            model.eval()
            with torch.no_grad(): prob = F.softmax(model.infer(Xe), 1).cpu().numpy()
            track.append((ep, prob))
    return track


MM_GRID = [dict(lr=lr, hidden=h, dropout=d, k=k) for lr, h, d, k in itertools.product([1e-4, 3e-4, 1e-3], [256, 500, 1000], [0.3, 0.5], KS)]


# ------------------------------------------------------------------ MOGONET (official models.py, utils.py, train_test.py functions)
def mogonet_run(tr_views, ytr, ev_views, yev, p, ncls, pre_epochs=300, max_epochs=700, stop_epoch=None):
    sys.path.insert(0, str(ROOT / 'data/raw/mogonet_v178/MOGONET'))
    from models import init_model_dict, init_optim
    from utils import cal_sample_weight, gen_adj_mat_tensor, gen_test_adj_mat_tensor, cal_adj_mat_parameter
    from train_test import train_epoch, test_epoch
    seed_all(SEED); nv = len(tr_views); ntr, nev = len(ytr), ev_views[0].shape[0]
    tr_list = [torch.tensor(x, device=DEV) for x in tr_views]; trte_list = [torch.tensor(np.vstack([a, b]), device=DEV) for a, b in zip(tr_views, ev_views)]
    idx = {'tr': list(range(ntr)), 'te': list(range(ntr, ntr + nev))}; adj_tr, adj_te = [], []
    for i in range(nv):
        par = cal_adj_mat_parameter(p['adj'], tr_list[i], 'cosine'); adj_tr.append(gen_adj_mat_tensor(tr_list[i], par, 'cosine')); adj_te.append(gen_test_adj_mat_tensor(trte_list[i], idx, par, 'cosine'))
    lab = torch.LongTensor(ytr).to(DEV); oh = F.one_hot(lab, ncls).float(); sw = torch.FloatTensor(cal_sample_weight(ytr, ncls)).to(DEV)
    md = init_model_dict(nv, ncls, [x.shape[1] for x in tr_views], p['dims'], ncls ** nv); [md[m].to(DEV) for m in md]
    od = init_optim(nv, md, 1e-3, 1e-3)
    for _ in range(pre_epochs): train_epoch(tr_list, adj_tr, lab, oh, sw, md, od, train_VCDN=False)
    od = init_optim(nv, md, 5e-4, 1e-3); track = []
    for ep in range(1, (stop_epoch or max_epochs) + 1):
        train_epoch(tr_list, adj_tr, lab, oh, sw, md, od)
        if stop_epoch is None and ep % 50 == 0 or ep == stop_epoch: track.append((ep, test_epoch(trte_list, adj_te, idx['te'], md)))
    return track


def mo_grid(dataset):
    """Edges per node in {2, 5, 10} (the set MOGONET's paper tunes over) x ANOVA feature count; GCN widths as the official code sets them per dataset
    (ROSMAP 200-200-100, the larger sets 400-400-200). Epochs: 300 pretrain + up to 700 joint (official: 500 + 2500), chosen on the inner validation split."""
    dims = [200, 200, 100] if dataset == 'rosmap' else [400, 400, 200]
    return [dict(adj=a, dims=dims, k=k) for a, k in itertools.product([2, 5, 10], KS)]


# ------------------------------------------------------------------ generic select-then-refit driver for epoch-tracked methods
def select_and_fit(run, grid, pf, y, tr, te, inner_seed, ncls):
    rng = random.Random(SEED); settings = grid if len(grid) <= MAXSET else rng.sample(grid, MAXSET)
    itr, iva = train_test_split(np.arange(len(tr)), test_size=0.2, stratify=y[tr], random_state=inner_seed); a, b = tr[itr], tr[iva]
    t0 = time.time(); best = (-1, None, None)
    for p in settings:
        tr_views, (va_views,) = prep_views(pf, y, a, [b], p['k'])
        track = run(tr_views, y[a], va_views, y[b], p, ncls)
        for ep, prob in track:
            f = macro(y[b], prob)
            if f > best[0]: best = (f, p, ep)
    t_tune = time.time() - t0; f_val, p, ep = best
    t0 = time.time(); tr_views, (te_views,) = prep_views(pf, y, tr, [te], p['k']); track = run(tr_views, y[tr], te_views, None, p, ncls, stop_epoch=ep); t_fit = time.time() - t0
    return track[-1][1], f_val, {'setting': json.dumps(p), 'epochs': ep}, t_tune, t_fit


# ------------------------------------------------------------------ CMGL (official train_mrf / warmup_knn_k / train_gnn on temp folders)
def cmgl_fit(pf, y, tr, te, fold, ncls, k=1000):
    """Official CMGL pipeline on temp folders. One fixed ANOVA feature count (k = 1000 per omic, its paper uses 5000/200/5000/5000 on other data);
    CMGL keeps its own validation-based early stopping and k-nearest-neighbour search (7, 11, 15, 19, 23).
    It is trained on 80% of the outer training part and validated on the other 20%; it is not refit on all of it."""
    sys.path.insert(0, str(EXT / 'CMGL'))
    from train_test import train_mrf, train_gnn, warmup_knn_k
    itr, iva = train_test_split(np.arange(len(tr)), test_size=0.2, stratify=y[tr], random_state=SEED + fold); a, b = tr[itr], tr[iva]
    t0 = time.time()
    with tempfile.TemporaryDirectory(dir=str(ROOT / 'artifacts/bench_v193')) as tmp:
        d = Path(tmp) / 'fold'; d.mkdir(); sel = {o: anova_select(X, y, a, k) for o, X in pf.items()}
        for name, rows in (('tr', a), ('val', b), ('te', te)):
            np.savetxt(d / f'labels_{name}.csv', y[rows], fmt='%d', delimiter=',')
            for i, o in enumerate(pf, 1): np.savetxt(d / f'{i}_{name}.csv', pf[o][np.ix_(rows, sel[o])], delimiter=',')
        seed_all(42); mrf = train_mrf(str(d), [1, 2, 3], ncls, 5e-4, 150); kk = warmup_knn_k(mrf, 5e-4, 500, dataset_name='bench')
        seed_all(42); out = Path(tmp) / 'out'; summ = train_gnn(mrf, 5e-4, 500, kk, dataset_name='bench', output_dir=str(out))
        pr = pd.read_csv(out / 'predictions.csv'); prob = pr[[c for c in pr.columns if c.startswith('prob_')]].to_numpy()
    return prob, kk, time.time() - t0


# ------------------------------------------------------------------ TabPFN-Wide
def tabpfnwide_fit(pf, y, tr, te, ncls):
    from tabpfnwide.classifier import TabPFNWideClassifier
    X = np.hstack([pf[o] for o in pf]); t0 = time.time(); clf = TabPFNWideClassifier(model_name="wide-v2-5k", device=str(DEV)); clf.fit(X[tr], y[tr]); t_fit = time.time() - t0
    t0 = time.time(); prob = clf.predict_proba(X[te]); return prob, t_fit, time.time() - t0


def metrics(y, p, ncls):
    pred = p.argmax(1); d = {'acc': accuracy_score(y, pred), 'f1_macro': f1_score(y, pred, average='macro'), 'f1_weighted': f1_score(y, pred, average='weighted')}
    if ncls == 2: d['auc'] = roc_auc_score(y, p[:, 1])
    return d


def main():
    ap = argparse.ArgumentParser(); ap.add_argument('--method', required=True, choices=['mmdynamics', 'mogonet', 'cmgl', 'tabpfnwide']); ap.add_argument('--dataset', required=True)
    ap.add_argument('--max-folds', type=int, default=25); ap.add_argument('--noise', type=float, default=0.0); ap.add_argument('--label-frac', type=float, default=1.0); a = ap.parse_args()
    tag = (f'_noise{int(round(a.noise * 100))}' if a.noise > 0 else '') + (f'_lf{int(round(a.label_frac * 100))}' if a.label_frac < 1 else ''); out = OUT / a.method / (a.dataset + tag); out.mkdir(parents=True, exist_ok=True)
    import sklearn
    (out / 'environment.json').write_text(json.dumps({'host': HOST, 'n_cpu': os.cpu_count(), 'python': platform.python_version(), 'torch': torch.__version__, 'sklearn': sklearn.__version__,
        'numpy': np.__version__, 'gpu': os.popen('nvidia-smi --query-gpu=name --format=csv,noheader').read().strip(), 'cuda_visible': os.environ.get('CUDA_VISIBLE_DEVICES'),
        'note': 'shared server; timings are bookkeeping only'}, indent=2))
    blocks, ystr, ids = BD.load(a.dataset); le = LabelEncoder().fit(ystr); y0 = le.transform(ystr); ncls = len(le.classes_)
    rows = pd.read_csv(out / 'folds.csv').to_dict('records') if (out / 'folds.csv').exists() else []; done = {r['fold'] for r in rows}
    for fi, (tr, te) in enumerate(BD.folds(a.dataset, ystr)):
        if fi >= a.max_folds or fi in done: continue
        y = BD.noisy(y0, tr, a.noise, SEED + fi); tr = BD.subsample(tr, y, a.label_frac, SEED + fi)
        t00 = time.time(); pf = BD.prefilter(blocks, tr); extra = {}
        if a.method in ('mmdynamics', 'mogonet'):
            run, grid = (mmdyn_run, MM_GRID) if a.method == 'mmdynamics' else (mogonet_run, mo_grid(a.dataset))
            prob, f_val, extra, t_tune, t_fit = select_and_fit(run, grid, pf, y, tr, te, SEED + fi, ncls); t_pred = float('nan'); inner = f_val
        elif a.method == 'cmgl':
            prob, kk, t_tune = cmgl_fit(pf, y, tr, te, fi, ncls); inner = float('nan'); t_fit = float('nan'); t_pred = float('nan')
            extra = {'setting': json.dumps({'k_features': 1000, 'knn_k': int(kk)})}
        else:
            prob, t_fit, t_pred = tabpfnwide_fit(pf, y, tr, te, ncls); t_tune = 0.0; inner = float('nan')
        bad = ~np.isfinite(prob).all(1)   # crash handling: a diverged run gives NaN rows; they get the training class frequencies (logged in nan_rows)
        if bad.any(): prob = prob.copy(); prob[bad] = np.bincount(y[tr], minlength=ncls) / len(tr); extra['nan_rows'] = int(bad.sum())
        m = metrics(y[te], prob, ncls)
        rows.append({'dataset': a.dataset, 'fold': fi, 'method': a.method, 'inner_f1': inner, 'sec_tuning': t_tune, 'sec_single_fit': t_fit, 'sec_predict': t_pred,
                     'device': str(DEV), 'host': HOST, **extra, **m})
        pd.DataFrame(rows).to_csv(out / 'folds.csv', index=False)
        pd.DataFrame(prob, columns=[f'p_{c}' for c in le.classes_]).assign(dataset=a.dataset, fold=fi, method=a.method, idx=te, truth=ystr[te]).to_csv(out / f'pred_fold{fi}.csv', index=False)
        print(f'  {a.method} {a.dataset} fold {fi} {time.time() - t00:.0f}s', {k: round(v, 3) for k, v in m.items()}, extra.get('setting', ''), flush=True)
    g = pd.DataFrame(rows)[['acc', 'f1_macro', 'f1_weighted'] + (['auc'] if ncls == 2 else [])].agg(['mean', 'sem']).round(4); print(g.to_string()); g.to_csv(out / 'summary.csv')
    if len(rows) >= 25: (out / 'COMPLETE').write_text('complete\n')


if __name__ == '__main__':
    main()
