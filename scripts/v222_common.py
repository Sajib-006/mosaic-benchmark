#!/usr/bin/env python3
"""v222 shared helpers for analyses 1, 2, 3 and 5 (docs/PREREG_v222_standard.md). Task lists, cancer and class tables, the TOST test with a
CR2 cluster standard error for a mean, and the nested label-budget subset. No model is fit here."""
import json, sys
from pathlib import Path
import numpy as np
from scipy import stats

ROOT = Path('/mnt/disk/sajibacharjeedip/projects/MOSAIC')
if not ROOT.exists(): ROOT = Path('/projects/apruden_lab/sajib_mosaic')
sys.path.insert(0, str(ROOT / 'scripts'))
MARGIN = float(np.log(1 / 0.95))   # 0.0513

# ---- Analysis 1: the 18 curve tasks (section 2.2, fixed by the rule on stored counts)
CURVE_TASKS = ['d_blca_e2f3', 'd_lgg_codel', 'd_lihc_8p', 'f_blca_tp53', 'kipan', 'lgg', 'm_blca_cdkn2a', 'm_blca_pap', 'm_hnsc_ccnd1', 'm_hnsc_grade',
               'm_lgg_idh', 'm_prad_pten', 'r_brca_lobular', 'r_hnsc_cdkn2a', 'r_hnsc_sox2', 'r_stad_grade', 'r_ucec_grade', 'ucec']
CURVE_DEEP_TASKS = ['kipan', 'lgg', 'ucec', 'f_blca_tp53']
SIZES = [0.10, 0.25, 0.50, 0.75, 1.00]

# ---- the 42 benchmark tasks (paper/numbers/mrna_vs_le.csv plus brca and rosmap)
BENCH42 = ['brca', 'brca_tcga', 'coadread', 'd_blca_e2f3', 'd_hnsc_egfr', 'd_lgg_codel', 'd_lihc_8p', 'd_paad_cdkn2a', 'd_prad_rb1', 'f_blca_tp53', 'f_cesc_grade',
           'f_cesc_pik3ca', 'f_lihc_cna', 'f_lihc_grade', 'f_paad_grade', 'f_paad_tp53', 'f_sarc_hist', 'f_sarc_tp53', 'f_thca_cna', 'f_thca_hist', 'hnsc', 'kipan', 'lgg',
           'm_blca_cdkn2a', 'm_blca_pap', 'm_hnsc_ccnd1', 'm_hnsc_grade', 'm_hnsc_meth', 'm_kirp_type', 'm_lgg_idh', 'm_lgg_tert', 'm_lihc_meth', 'm_lihc_myc', 'm_pcpg_meth',
           'm_prad_gleason', 'm_prad_pten', 'm_thca_meth', 'm_thca_mrna', 'prad', 'rosmap', 'stad', 'ucec']
BENCH40 = [t for t in BENCH42 if t not in ('brca', 'rosmap')]
V217_23 = ['r_hnsc_cdkn2a', 'r_hnsc_sox2', 'r_blca_ccnd1', 'r_prad_myc', 'r_cesc_sox2', 'r_sarc_cdkn2a', 'r_lgg_cdkn2a', 'r_esca_cdkn2a', 'r_sarc_rb1', 'r_esca_myc', 'r_sarc_meth',
           'r_luad_meth', 'r_ucec_meth', 'r_lihc_mrna', 'r_cesc_hist', 'r_paad_hist', 'r_stad_lauren', 'r_brca_lobular', 'r_blca_hyper', 'r_blca_hypo', 'r_ucec_mrna', 'r_ucec_grade', 'r_stad_grade']
TASKS63 = BENCH40 + V217_23
CIRCULAR = {'m_hnsc_meth', 'm_lihc_meth', 'm_pcpg_meth', 'm_thca_meth', 'm_thca_mrna', 'r_sarc_meth', 'r_luad_meth', 'r_ucec_meth', 'r_blca_hyper', 'r_blca_hypo',
            'r_ucec_mrna', 'r_lihc_mrna', 'hnsc', 'brca_tcga'}
# mechanism class: v217 class map for the 24 mapped tasks; the others by the frozen written rule (PREREG_v217 1.1), from the label definition only:
# amp/del of one gene = driver; histology or grade = expression; point mutation, arm-level or cluster of copy number = other (outside the panel).
CLASS = {'prad': 'driver', 'hnsc': 'expression', 'ucec': 'epigenetic', 'stad': 'epigenetic', 'coadread': 'epigenetic', 'kipan': 'expression', 'lgg': 'expression', 'brca': 'expression',
         'brca_tcga': 'expression', 'm_hnsc_ccnd1': 'driver', 'm_blca_cdkn2a': 'driver', 'm_prad_pten': 'driver', 'm_lihc_myc': 'driver', 'm_lgg_tert': 'driver', 'm_lgg_idh': 'epigenetic',
         'm_pcpg_meth': 'epigenetic', 'm_thca_meth': 'epigenetic', 'm_lihc_meth': 'epigenetic', 'm_hnsc_meth': 'epigenetic', 'm_blca_pap': 'expression', 'm_prad_gleason': 'expression',
         'm_kirp_type': 'expression', 'm_hnsc_grade': 'expression', 'm_thca_mrna': 'expression', 'rosmap': 'other',
         'd_blca_e2f3': 'driver', 'd_hnsc_egfr': 'driver', 'd_paad_cdkn2a': 'driver', 'd_prad_rb1': 'driver', 'd_lgg_codel': 'other', 'd_lihc_8p': 'other',
         'f_blca_tp53': 'other', 'f_cesc_pik3ca': 'other', 'f_paad_tp53': 'other', 'f_sarc_tp53': 'other', 'f_lihc_cna': 'other', 'f_thca_cna': 'other',
         'f_cesc_grade': 'expression', 'f_lihc_grade': 'expression', 'f_paad_grade': 'expression', 'f_sarc_hist': 'expression', 'f_thca_hist': 'expression',
         'r_hnsc_cdkn2a': 'driver', 'r_hnsc_sox2': 'driver', 'r_blca_ccnd1': 'driver', 'r_prad_myc': 'driver', 'r_cesc_sox2': 'driver', 'r_sarc_cdkn2a': 'driver', 'r_lgg_cdkn2a': 'driver',
         'r_esca_cdkn2a': 'driver', 'r_sarc_rb1': 'driver', 'r_esca_myc': 'driver', 'r_sarc_meth': 'epigenetic', 'r_luad_meth': 'epigenetic', 'r_ucec_meth': 'epigenetic',
         'r_lihc_mrna': 'expression', 'r_cesc_hist': 'expression', 'r_paad_hist': 'expression', 'r_stad_lauren': 'expression', 'r_brca_lobular': 'expression',
         'r_blca_hyper': 'epigenetic', 'r_blca_hypo': 'epigenetic', 'r_ucec_mrna': 'expression', 'r_ucec_grade': 'expression', 'r_stad_grade': 'expression'}
_CAN = {'brca_tcga': 'BRCA', 'coadread': 'COADREAD', 'hnsc': 'HNSC', 'kipan': 'KIPAN', 'lgg': 'LGG', 'prad': 'PRAD', 'stad': 'STAD', 'ucec': 'UCEC', 'brca': 'BRCA', 'rosmap': 'ROSMAP'}
def cancer(task):
    if task in _CAN: return _CAN[task]
    return task.split('_')[1].upper().replace('KIRP', 'KIRP')


# ---- nested, stratified label budget (section 2.3)
def subsample_nested(tr, y, f, seed):
    """Per class one fixed random order of that class's training patients (default_rng(seed)); keep the first max(3, round(f * n_class)). The 10 percent set
    sits inside the 25 percent set and so on. f >= 1 returns tr unchanged. The order depends on seed and class only, so it is the same for every f."""
    tr = np.asarray(tr)
    if f >= 1: return tr
    rng = np.random.default_rng(seed); K = int(y.max()) + 1; keep = []
    for k in range(K):
        rows = tr[y[tr] == k]; order = rows[rng.permutation(len(rows))]; keep.append(order[:max(3, int(round(f * len(rows))))])
    return np.sort(np.concatenate(keep))


def eligible(kept, y, ncls, minc=5):
    return bool(np.bincount(y[kept], minlength=ncls).min() >= minc)


# ---- TOST with a CR2 cluster standard error for a mean (section 5.4)
def cr2_mean(y, clusters):
    y = np.asarray(y, float); clusters = np.asarray(clusters); N = len(y); mu = y.mean(); V = 0.0; G = 0
    for g in np.unique(clusters):
        m = clusters == g; V += (y[m] - mu).sum() ** 2 / (1 - m.sum() / N); G += 1
    return mu, float(np.sqrt(V) / N), G - 1


def tost(y, clusters, delta=MARGIN, alpha=0.05):
    """Returns dict: mu, se, df, p_low (H0 mu <= -delta), p_high (H0 mu >= +delta), p = max, ratio, 90 percent interval of the ratio. Needs at least 2 clusters."""
    mu, se, df = cr2_mean(y, clusters)
    if df < 1 or se == 0: return {'mu': mu, 'se': se, 'df': df, 'p': float('nan'), 'ratio': float(np.exp(mu)), 'n': len(y)}
    p_low = float(stats.t.sf((mu + delta) / se, df)); p_high = float(stats.t.cdf((mu - delta) / se, df)); q = stats.t.ppf(1 - alpha, df)
    return {'mu': float(mu), 'se': se, 'df': df, 'p_low': p_low, 'p_high': p_high, 'p': max(p_low, p_high), 'ratio': float(np.exp(mu)),
            'lo90': float(np.exp(mu - q * se)), 'hi90': float(np.exp(mu + q * se)), 'n': len(y)}


def slope_test(per_task_slopes, clusters):
    """Mean of per-task OLS slopes, CR2 by cancer, two-sided p (section 2.4 C2)."""
    mu, se, df = cr2_mean(per_task_slopes, clusters)
    if df < 1 or se == 0: return {'mean_slope': float(mu), 'se': se, 'df': df, 'p': float('nan')}
    return {'mean_slope': float(mu), 'se': se, 'df': df, 'p': float(2 * stats.t.sf(abs(mu / se), df))}


def stack_with_heads(X, y, tr, te, widths, ncls, inner, niter=20, seed=2026, n_jobs=6):
    """Copy of run_simple_baselines_v193.per_omic_stack that also returns the test probabilities of each head (for the L1d check: the mRNA head must equal MRNA exactly).
    Same pipeline, grid, inner split and search seed, so late_equal and late_stack are the same numbers as the stored runs."""
    from scipy.stats import loguniform
    from sklearn.base import clone
    from sklearn.feature_selection import SelectKBest, f_classif
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import f1_score
    from sklearn.model_selection import RandomizedSearchCV
    from sklearn.pipeline import Pipeline
    from sklearn.preprocessing import StandardScaler
    s, P_te, OOF = 0, [], []
    for o, w in widths.items():
        idx = list(range(s, s + w)); s += w
        pipe = Pipeline([('k', SelectKBest(f_classif)), ('sc', StandardScaler()), ('m', LogisticRegression(class_weight='balanced', max_iter=3000))])
        rs = RandomizedSearchCV(pipe, {'k__k': [min(k, w) for k in (250, 500, 1000, 2000)], 'm__C': loguniform(1e-4, 10)}, n_iter=niter, cv=inner, scoring='f1_macro', random_state=seed, n_jobs=n_jobs)
        rs.fit(X[np.ix_(tr, idx)], y[tr]); best = rs.best_estimator_; P_te.append(best.predict_proba(X[np.ix_(te, idx)])); oof = np.zeros((len(tr), ncls))
        for a, b in inner.split(np.zeros(len(tr)), y[tr]):
            m = clone(best).fit(X[np.ix_(tr[a], idx)], y[tr][a]); oof[b] = m.predict_proba(X[np.ix_(tr[b], idx)])
        OOF.append(oof)
    eq_te, eq_oof = np.mean(P_te, 0), np.mean(OOF, 0); meta = LogisticRegression(class_weight='balanced', max_iter=3000).fit(np.hstack(OOF), y[tr]); st_oof = np.zeros_like(eq_oof)
    for a, b in inner.split(np.zeros(len(tr)), y[tr]):
        st_oof[b] = LogisticRegression(class_weight='balanced', max_iter=3000).fit(np.hstack(OOF)[a], y[tr][a]).predict_proba(np.hstack(OOF)[b])
    return ({'late_equal': (eq_te, f1_score(y[tr], eq_oof.argmax(1), average='macro')), 'late_stack': (meta.predict_proba(np.hstack(P_te)), f1_score(y[tr], st_oof.argmax(1), average='macro'))}, P_te)
