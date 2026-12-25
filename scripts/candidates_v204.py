#!/usr/bin/env python3
"""v204 candidate methods for pilot_harness_v204.py. Each: f(pf, y, tr, te, ncls, seed) -> test probabilities.
Only rows `tr` (outer training) may be used for fitting and tuning; `te` rows only for the final prediction."""
import numpy as np
from scipy.stats import loguniform
from sklearn.base import clone
from sklearn.feature_selection import SelectKBest, f_classif
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RandomizedSearchCV, StratifiedKFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import f1_score
NITER = 20


def per_omic_lr(pf, y, tr, te, ncls, seed):
    """Tuned per-omic L2 logistic (exactly as late_equal): returns test probs per omic and inner out-of-fold probs per omic."""
    inner = StratifiedKFold(3, shuffle=True, random_state=seed); P_te, OOF = {}, {}
    for o, X in pf.items():
        pipe = Pipeline([('k', SelectKBest(f_classif)), ('sc', StandardScaler()), ('m', LogisticRegression(class_weight='balanced', max_iter=3000))])
        rs = RandomizedSearchCV(pipe, {'k__k': [min(k, X.shape[1]) for k in (250, 500, 1000, 2000)], 'm__C': loguniform(1e-4, 10)}, n_iter=NITER, cv=inner, scoring='f1_macro', random_state=2026, n_jobs=6)
        rs.fit(X[tr], y[tr]); P_te[o] = rs.predict_proba(X[te]); oof = np.zeros((len(tr), ncls))
        for a, b in inner.split(np.zeros(len(tr)), y[tr]): oof[b] = clone(rs.best_estimator_).fit(X[tr[a]], y[tr[a]]).predict_proba(X[tr[b]])
        OOF[o] = oof
    return P_te, OOF


def macro_f1_weights(P, y, ncls, iters=3, grid=np.exp(np.linspace(-1.5, 1.5, 31))):
    """Plug-in decision rule for macro-F1: per-class multiplicative weights on probabilities, coordinate ascent on OOF probs."""
    w = np.ones(ncls)
    for _ in range(iters):
        for k in range(ncls):
            best = (f1_score(y, (P * w).argmax(1), average='macro'), w[k])
            for g in grid:
                w2 = w.copy(); w2[k] = g; f = f1_score(y, (P * w2).argmax(1), average='macro')
                if f > best[0] + 1e-9: best = (f, g)
            w[k] = best[1]
    return w


def late_equal_f1rule(pf, y, tr, te, ncls, seed):
    """late_equal + macro-F1 plug-in decision weights learned on inner out-of-fold probabilities."""
    P_te, OOF = per_omic_lr(pf, y, tr, te, ncls, seed); pt, po = np.mean(list(P_te.values()), 0), np.mean(list(OOF.values()), 0)
    w = macro_f1_weights(po, y[tr], ncls); p = pt * w; return p / p.sum(1, keepdims=True)


def _tabpfn_per_omic(pf, y, tr, te, ncls, seed, k=500):
    """Per omic: ANOVA top-k on training rows (TabPFN v2 is pretrained for <= 500 features), z-score, TabPFN v2 (no tuning)."""
    import os, torch
    from tabpfn import TabPFNClassifier
    ck = os.path.expanduser('~/.cache/tabpfn/tabpfn-v2-classifier-finetuned-zk73skhh.ckpt'); P = {}
    for o, X in pf.items():
        f = np.nan_to_num(f_classif(np.nan_to_num(X[tr]), y[tr])[0]); c = np.argsort(-f)[:min(k, X.shape[1])]
        sc = StandardScaler().fit(X[np.ix_(tr, c)]); A, B = sc.transform(X[np.ix_(tr, c)]), sc.transform(X[np.ix_(te, c)])
        m = TabPFNClassifier(n_estimators=8, device='cuda' if torch.cuda.is_available() else 'cpu', random_state=seed, model_path=ck, ignore_pretraining_limits=True)
        m.fit(A, y[tr]); p = np.zeros((len(te), ncls)); p[:, m.classes_] = np.concatenate([m.predict_proba(B[i:i + 64]) for i in range(0, len(B), 64)]); P[o] = p; torch.cuda.empty_cache()
    return P


def late_tabpfn(pf, y, tr, te, ncls, seed):
    """Late fusion with per-omic TabPFN v2 experts, equal average."""
    return np.mean(list(_tabpfn_per_omic(pf, y, tr, te, ncls, seed).values()), 0)


def late_lr_tabpfn(pf, y, tr, te, ncls, seed):
    """Six experts: tuned per-omic L2 logistic (as late_equal) + per-omic TabPFN v2, equal average."""
    P_lr, _ = per_omic_lr(pf, y, tr, te, ncls, seed); P_t = _tabpfn_per_omic(pf, y, tr, te, ncls, seed)
    return np.mean(list(P_lr.values()) + list(P_t.values()), 0)


def _coop_fit(Xs, y, ncls, rho, lam, cw, dev, iters=150):
    """Multiclass cooperative learning: logits = sum_m X_m W_m + b; loss = weighted CE + rho/2 * mean over omic pairs of
    ||X_m W_m - X_m' W_m'||^2 (per patient) + lam * sum_m ||W_m||^2. Full-batch L-BFGS."""
    import torch
    T = [torch.tensor(x, dtype=torch.float32, device=dev) for x in Xs]; yt = torch.tensor(y, device=dev); n = len(y)
    W = [torch.zeros(x.shape[1], ncls, device=dev, requires_grad=True) for x in T]; b = torch.zeros(ncls, device=dev, requires_grad=True)
    opt = torch.optim.LBFGS(W + [b], lr=1, max_iter=iters, history_size=20, line_search_fn='strong_wolfe'); w = torch.tensor(cw, dtype=torch.float32, device=dev)
    def closure():
        opt.zero_grad(); F_ = [x @ Wm for x, Wm in zip(T, W)]; L = torch.nn.functional.cross_entropy(sum(F_) + b, yt, weight=w)
        if rho > 0 and len(F_) > 1:
            pairs = [((F_[i] - F_[j]) ** 2).sum(1).mean() for i in range(len(F_)) for j in range(i + 1, len(F_))]; L = L + rho / 2 * sum(pairs) / len(pairs)
        L = L + lam * sum((Wm ** 2).sum() for Wm in W); L.backward(); return L
    opt.step(closure)
    return [Wm.detach() for Wm in W], b.detach()


def _coop_predict(Xs, W, b, dev):
    import torch
    with torch.no_grad(): lg = sum(torch.tensor(x, dtype=torch.float32, device=dev) @ Wm for x, Wm in zip(Xs, W)) + b
    return torch.softmax(lg, 1).cpu().numpy()


def coop_multinomial(pf, y, tr, te, ncls, seed):
    """Cooperative learning (Ding et al. 2022) extended to multiclass logistic; rho, lam, k chosen by inner 3-fold CV (macro-F1)."""
    import torch
    dev = 'cuda' if torch.cuda.is_available() else 'cpu'; inner = list(StratifiedKFold(3, shuffle=True, random_state=seed).split(np.zeros(len(tr)), y[tr]))
    def views(rows_fit, rows_other, k):
        A, B = [], []
        for o, X in pf.items():
            f = np.nan_to_num(f_classif(np.nan_to_num(X[rows_fit]), y[rows_fit])[0]); c = np.argsort(-f)[:min(k, X.shape[1])]
            sc = StandardScaler().fit(X[np.ix_(rows_fit, c)]); A.append(sc.transform(X[np.ix_(rows_fit, c)]) / np.sqrt(len(c))); B.append(sc.transform(X[np.ix_(rows_other, c)]) / np.sqrt(len(c)))
        return A, B
    cwf = lambda yy: len(yy) / (ncls * np.maximum(np.bincount(yy, minlength=ncls), 1))
    grid = [(k, r, l) for k in (500, 1000) for r in (0.0, 0.1, 0.5, 2.0, 8.0) for l in (1e-4, 1e-3, 1e-2, 1e-1)]
    cache = {k: [views(tr[a], tr[b_], k) for a, b_ in inner] for k in (500, 1000)}; best = (-1, None)
    for k, r, l in grid:
        fs = []
        for (a, b_), (A, B) in zip(inner, cache[k]):
            W, b0 = _coop_fit(A, y[tr[a]], ncls, r, l, cwf(y[tr[a]]), dev); fs.append(f1_score(y[tr[b_]], _coop_predict(B, W, b0, dev).argmax(1), average='macro'))
        if np.mean(fs) > best[0]: best = (np.mean(fs), (k, r, l))
    k, r, l = best[1]; A, B = views(tr, te, k); W, b0 = _coop_fit(A, y[tr], ncls, r, l, cwf(y[tr]), dev)
    print(f'    coop chose k={k} rho={r} lam={l} inner={best[0]:.3f}', flush=True); return _coop_predict(B, W, b0, dev)


def _graph(pf, y, tr, te, k, inductive):
    """Multi-omic patient graph over [train; test]. Per omic: ANOVA top-1000 on training rows, z-score with training stats, cosine kNN
    (k neighbours), symmetrised; omics averaged; symmetric normalisation. Labels are never used except the ANOVA ranking on training rows.
    inductive=True removes test-test edges, so each test patient is scored from training patients only."""
    rows = np.concatenate([tr, te]); n = len(rows); A = np.zeros((n, n))
    for o, X in pf.items():
        f = np.nan_to_num(f_classif(np.nan_to_num(X[tr]), y[tr])[0]); c = np.argsort(-f)[:min(1000, X.shape[1])]
        sc = StandardScaler().fit(X[np.ix_(tr, c)]); Z = np.nan_to_num(sc.transform(X[np.ix_(rows, c)])); Z /= (np.linalg.norm(Z, axis=1, keepdims=True) + 1e-9)
        Sm = Z @ Z.T; np.fill_diagonal(Sm, -np.inf); nn = np.argsort(-Sm, axis=1)[:, :k]; Ao = np.zeros((n, n)); Ao[np.repeat(np.arange(n), k), nn.ravel()] = 1; A += np.maximum(Ao, Ao.T)
    A /= len(pf)
    if inductive: A[len(tr):, len(tr):] = 0
    d = A.sum(1) + 1e-9; return A / np.sqrt(d)[:, None] / np.sqrt(d)[None, :]


def _prop(S, Y0, alpha, iters=40):
    Z = Y0.copy()
    for _ in range(iters): Z = alpha * (S @ Z) + (1 - alpha) * Y0
    return Z


def _cs(pf, y, tr, te, ncls, seed, inductive):
    """Correct & Smooth (Huang et al. 2021) on top of tuned late fusion. Base = late_equal. Correct: propagate the training patients' out-of-fold
    residuals over the graph and add lam x (propagated residual) to the test probabilities. Smooth: propagate the corrected scores with the
    training labels fixed as one-hot (weight beta). (k, alpha, lam, beta) chosen by inner 3-fold CV macro-F1 on the training rows (pseudo-test = inner fold)."""
    P_te, OOF = per_omic_lr(pf, y, tr, te, ncls, seed); pt, po = np.mean(list(P_te.values()), 0), np.mean(list(OOF.values()), 0); ntr = len(tr)
    Y1 = np.eye(ncls)[y[tr]]; inner = list(StratifiedKFold(3, shuffle=True, random_state=seed).split(np.zeros(ntr), y[tr])); best = (-1, None)
    Ss = {k: _graph(pf, y, tr, te, k, inductive) for k in (10, 20)}
    for k, S in Ss.items():
        Str = S[:ntr, :ntr]
        for alpha in (0.5, 0.8, 0.95):
            for lam in (0.0, 0.5, 1.0, 2.0):
                for beta in (0.0, 0.5):
                    fs = []
                    for a, b in inner:
                        E = np.zeros((ntr, ncls)); E[a] = Y1[a] - po[a]; Eh = _prop(Str, E, alpha); Pc = np.clip(po + lam * Eh, 0, None)
                        if beta > 0: Y0 = Pc.copy(); Y0[a] = Y1[a]; Pc = (1 - beta) * Pc + beta * _prop(Str, Y0, alpha)
                        fs.append(f1_score(y[tr][b], Pc[b].argmax(1), average='macro'))
                    if np.mean(fs) > best[0]: best = (np.mean(fs), (k, alpha, lam, beta))
    k, alpha, lam, beta = best[1]; S = Ss[k]; E = np.zeros((len(S), ncls)); E[:ntr] = Y1 - po; Eh = _prop(S, E, alpha); Pc = np.concatenate([po, pt]); Pc = np.clip(Pc + lam * Eh, 0, None)
    if beta > 0: Y0 = Pc.copy(); Y0[:ntr] = Y1; Pc = (1 - beta) * Pc + beta * _prop(S, Y0, alpha)
    print(f'    cs chose k={k} alpha={alpha} lam={lam} beta={beta} inner={best[0]:.3f}', flush=True); p = Pc[ntr:] + 1e-9; return p / p.sum(1, keepdims=True)


def cs_inductive(pf, y, tr, te, ncls, seed): return _cs(pf, y, tr, te, ncls, seed, True)


def cs_transductive(pf, y, tr, te, ncls, seed): return _cs(pf, y, tr, te, ncls, seed, False)


def adaptive_blend(pf, y, tr, te, ncls, seed):
    """Adaptive heterogeneous late fusion. Experts: (1) tuned per-omic L2 logistic (late_equal), (2) per-omic TabPFN v2, (3) RBF-SVM on concatenated
    ANOVA-selected features (tuned). Each gives test probabilities and out-of-fold probabilities on the training rows (inner 3-fold).
    Weights on the simplex minimise out-of-fold log-loss. The final model is either 'late_equal only' or the weighted blend, whichever has
    the higher out-of-fold macro-F1 (the weighted blend must beat late_equal on the same out-of-fold rows). No test labels, no outer-fold information used."""
    import torch
    from scipy.optimize import minimize
    from sklearn.model_selection import cross_val_predict
    from sklearn.svm import SVC
    inner = StratifiedKFold(3, shuffle=True, random_state=seed); ntr = len(tr)
    P_lr, OOF_lr = per_omic_lr(pf, y, tr, te, ncls, seed); E = {'LE': (np.mean(list(P_lr.values()), 0), np.mean(list(OOF_lr.values()), 0))}
    P_t = _tabpfn_per_omic(pf, y, tr, te, ncls, seed); O_t = {o: np.zeros((ntr, ncls)) for o in pf}
    for a, b in inner.split(np.zeros(ntr), y[tr]):
        Pb = _tabpfn_per_omic({o: X for o, X in pf.items()}, y, tr[a], tr[b], ncls, seed)
        for o in pf: O_t[o][b] = Pb[o]
    E['TAB'] = (np.mean(list(P_t.values()), 0), np.mean(list(O_t.values()), 0))
    X = np.hstack([pf[o] for o in pf]); widths = {o: v.shape[1] for o, v in pf.items()}
    from run_simple_baselines_v193 import spaces
    pipe, space = spaces(widths, ncls)['svm_rbf']
    rs = RandomizedSearchCV(pipe, space, n_iter=NITER, cv=inner, scoring='f1_macro', random_state=2026, n_jobs=6, error_score=0).fit(X[tr], y[tr])
    oof = np.zeros((ntr, ncls))
    for a, b in inner.split(np.zeros(ntr), y[tr]): oof[b][:, :] = 0; oof[b] = clone(rs.best_estimator_).fit(X[tr[a]], y[tr[a]]).predict_proba(X[tr[b]])
    E['SVM'] = (rs.predict_proba(X[te]), oof)
    names = list(E); O = np.stack([E[n][1] for n in names]); T = np.stack([E[n][0] for n in names]); yt = y[tr]
    def nll(z):
        w = np.exp(z) / np.exp(z).sum(); p = np.tensordot(w, O, 1); return -np.log(p[np.arange(ntr), yt] + 1e-9).mean()
    z = minimize(nll, np.zeros(len(names)), method='Nelder-Mead', options={'maxiter': 400}).x; w = np.exp(z) / np.exp(z).sum()
    f_le = f1_score(yt, O[0].argmax(1), average='macro'); f_bl = f1_score(yt, np.tensordot(w, O, 1).argmax(1), average='macro'); use_blend = f_bl > f_le + 1e-9
    print(f'    blend w={dict(zip(names, np.round(w, 2)))} oofF1 LE {f_le:.3f} blend {f_bl:.3f} -> {"blend" if use_blend else "LE only"}', flush=True)
    return np.tensordot(w, T, 1) if use_blend else T[0]


CTX = {}


def _experts_base(pf, y, tr, te, ncls, seed):
    """LE (tuned per-omic logistic), TAB (per-omic TabPFN v2), SVM (RBF on concatenated ANOVA features): test probs and inner 3-fold out-of-fold probs."""
    from sklearn.svm import SVC
    from run_simple_baselines_v193 import spaces
    inner = StratifiedKFold(3, shuffle=True, random_state=seed); ntr = len(tr)
    P_lr, OOF_lr = per_omic_lr(pf, y, tr, te, ncls, seed); E = {'LE': (np.mean(list(P_lr.values()), 0), np.mean(list(OOF_lr.values()), 0))}
    P_t = _tabpfn_per_omic(pf, y, tr, te, ncls, seed); O_t = {o: np.zeros((ntr, ncls)) for o in pf}
    for a, b in inner.split(np.zeros(ntr), y[tr]):
        Pb = _tabpfn_per_omic(pf, y, tr[a], tr[b], ncls, seed)
        for o in pf: O_t[o][b] = Pb[o]
    E['TAB'] = (np.mean(list(P_t.values()), 0), np.mean(list(O_t.values()), 0))
    X = np.hstack([pf[o] for o in pf]); widths = {o: v.shape[1] for o, v in pf.items()}; pipe, space = spaces(widths, ncls)['svm_rbf']
    rs = RandomizedSearchCV(pipe, space, n_iter=NITER, cv=inner, scoring='f1_macro', random_state=2026, n_jobs=6, error_score=0).fit(X[tr], y[tr]); oof = np.zeros((ntr, ncls))
    for a, b in inner.split(np.zeros(ntr), y[tr]): oof[b] = clone(rs.best_estimator_).fit(X[tr[a]], y[tr[a]]).predict_proba(X[tr[b]])
    E['SVM'] = (rs.predict_proba(X[te]), oof)
    return E


def _experts_deep(pf, y, tr, te, ncls, seed):
    """MMDynamics and CMGL. Test probabilities = the stored outer-fold predictions of the already-run baselines (same model, same folds). Out-of-fold
    probabilities on the training rows: refit on 2/3 of the training rows with the setting the baseline picked for this fold (MMDynamics: setting and epochs
    from its stored run; CMGL: the same pipeline with its own validation stopping and k search) and predict the held-out third."""
    import json, os, sys
    import pandas as pd
    import run_deep_baselines_v193 as DB
    d, fi = CTX['dataset'], CTX['fold']; ntr = len(tr); inner = StratifiedKFold(3, shuffle=True, random_state=seed); E = {}
    root = DB.OUT
    # MMDynamics
    row = pd.read_csv(root / 'mmdynamics' / d / 'folds.csv').set_index('fold').loc[fi]; p = json.loads(row['setting']); ep = int(row['epochs'])
    pr = pd.read_csv(root / 'mmdynamics' / d / f'pred_fold{fi}.csv'); assert (pr.idx.values == te).all(); pt = pr[[c for c in pr.columns if c.startswith('p_')]].to_numpy(); oof = np.zeros((ntr, ncls))
    for a, b in inner.split(np.zeros(ntr), y[tr]):
        trv, (evv,) = DB.prep_views(pf, y, tr[a], [tr[b]], p['k']); oof[b] = DB.mmdyn_run(trv, y[tr[a]], evv, None, p, ncls, stop_epoch=ep)[-1][1]
    E['MM'] = (pt, oof)
    # CMGL
    pr = pd.read_csv(root / 'cmgl' / d / f'pred_fold{fi}.csv'); assert (pr.idx.values == te).all(); pt = pr[[c for c in pr.columns if c.startswith('p_')]].to_numpy(); oof = np.zeros((ntr, ncls))
    for j, (a, b) in enumerate(inner.split(np.zeros(ntr), y[tr])): oof[b] = DB.cmgl_fit(pf, y, tr[a], tr[b], 100 * fi + j, ncls)[0]
    E['CMGL'] = (pt, oof)
    return E


def adaptive_blend_deep(pf, y, tr, te, ncls, seed):
    """Adaptive heterogeneous late fusion with five experts (LE, TAB, SVM, MM, CMGL). The final model is the equal-weight average of the subset of
    experts with the highest inner out-of-fold macro-F1 (31 candidate subsets; ties go to the smaller subset, then to LE-containing ones).
    Only training rows and stored predictions of models trained on the same outer-training rows are used; test labels are never used."""
    import itertools
    E = _experts_base(pf, y, tr, te, ncls, seed); E.update(_experts_deep(pf, y, tr, te, ncls, seed)); names = list(E); yt = y[tr]; best = (-1, None)
    for r in range(1, len(names) + 1):
        for sub in itertools.combinations(names, r):
            f = f1_score(yt, np.mean([E[n][1] for n in sub], 0).argmax(1), average='macro')
            if f > best[0] + 1e-9: best = (f, sub)
    f_le = f1_score(yt, E['LE'][1].argmax(1), average='macro'); sub = best[1]
    print(f'    blend subset={sub} oofF1 {best[0]:.3f} (LE {f_le:.3f}) single: ' + ' '.join(f'{n} {f1_score(yt, E[n][1].argmax(1), average="macro"):.3f}' for n in names), flush=True)
    return np.mean([E[n][0] for n in sub], 0)


def _nsc_fit(A, yt, delta, ncls):
    """Nearest shrunken centroid (Tibshirani et al. 2002) on z-scored features A (training rows). Returns centroids, pooled s, log priors."""
    n, p = A.shape; cls = np.arange(ncls); cent = np.stack([A[yt == k].mean(0) if (yt == k).any() else np.zeros(p) for k in cls]); mk = np.array([max((yt == k).sum(), 1) for k in cls]); mu = A.mean(0)
    s = np.sqrt(sum(((A[yt == k] - cent[k]) ** 2).sum(0) for k in cls if (yt == k).any()) / max(n - ncls, 1)); s0 = np.median(s)
    d = (cent - mu) / (np.sqrt(1 / mk - 1 / n)[:, None] * (s + s0)); d = np.sign(d) * np.maximum(np.abs(d) - delta, 0); cs = mu + np.sqrt(1 / mk - 1 / n)[:, None] * (s + s0) * d
    return cs, s + s0, np.log(mk / n)


def _nsc_score(B, cs, s, lp): return -(((B[:, None, :] - cs[None]) / s) ** 2).sum(2) / 2 + lp


def nsc_late(pf, y, tr, te, ncls, seed):
    """E3 expert X1: per omic, ANOVA top-k + z-score + nearest shrunken centroid; (k, delta, temperature) by inner 3-fold CV (k, delta by macro-F1, temperature by log-loss);
    omics' probabilities averaged. Mirrors how PAM50 labels are made (centroid correlation on mRNA); very different from L2 logistic."""
    inner = list(StratifiedKFold(3, shuffle=True, random_state=seed).split(np.zeros(len(tr)), y[tr])); P = []
    for o, X in pf.items():
        f = np.nan_to_num(f_classif(np.nan_to_num(X[tr]), y[tr])[0]); order = np.argsort(-f); best = (-1, None)
        for k in (50, 100, 200, 500):
            c = order[:min(k, X.shape[1])]; folds = []
            for a, b in inner:
                sc = StandardScaler().fit(X[np.ix_(tr[a], c)]); folds.append((sc.transform(X[np.ix_(tr[a], c)]), y[tr[a]], sc.transform(X[np.ix_(tr[b], c)]), y[tr[b]]))
            for delta in (0.0, 0.5, 1.0, 1.5, 2.0):
                S = [(_nsc_score(Bv, *_nsc_fit(Av, ya, delta, ncls)), yb) for Av, ya, Bv, yb in folds]
                for tau in (0.5, 1, 2, 5, 10, 20):
                    nl = np.mean([(-np.log(np.exp((s - s.max(1, keepdims=True)) / tau)[np.arange(len(yb)), yb] / np.exp((s - s.max(1, keepdims=True)) / tau).sum(1) + EPS_)).mean() for s, yb in S])
                    fs = np.mean([f1_score(yb, s.argmax(1), average='macro') for s, yb in S])
                    if fs > best[0] + 1e-9 or (abs(fs - best[0]) <= 1e-9 and best[1] is not None and -nl > best[1][4]): best = (fs, (k, delta, tau, fs, -nl))
        k, delta, tau = best[1][:3]; c = order[:min(k, X.shape[1])]; sc = StandardScaler().fit(X[np.ix_(tr, c)]); cs, s, lp = _nsc_fit(sc.transform(X[np.ix_(tr, c)]), y[tr], delta, ncls)
        z = _nsc_score(sc.transform(X[np.ix_(te, c)]), cs, s, lp) / tau; z -= z.max(1, keepdims=True); p = np.exp(z); P.append(p / p.sum(1, keepdims=True))
    return np.mean(P, 0)


EPS_ = 1e-9


def mrna_only_lr(pf, y, tr, te, ncls, seed):
    """Control: the same tuned pipeline as one late-fusion expert (ANOVA top-k + z-score + L2 logistic, k and C by inner 3-fold CV, 20 settings), on the mRNA block only."""
    inner = StratifiedKFold(3, shuffle=True, random_state=seed); X = pf['mrna']
    pipe = Pipeline([('k', SelectKBest(f_classif)), ('sc', StandardScaler()), ('m', LogisticRegression(class_weight='balanced', max_iter=3000))])
    rs = RandomizedSearchCV(pipe, {'k__k': [min(k, X.shape[1]) for k in (250, 500, 1000, 2000)], 'm__C': loguniform(1e-4, 10)}, n_iter=NITER, cv=inner, scoring='f1_macro', random_state=2026, n_jobs=6)
    rs.fit(X[tr], y[tr]); return rs.predict_proba(X[te])
