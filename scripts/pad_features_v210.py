#!/usr/bin/env python3
"""v210 PaD (Programs-and-Drivers) features. Plan: docs/PLAN_v210_interpretable_method.md section 5.1.
Every learned step (medians, SD, quantiles, coupled CpGs, gene universe) uses the outer-training rows only.
Never read an f_* set. The CpG-to-gene map is built from an OLD cancer's raw methylation file only (coadread)."""
from pathlib import Path
import gzip, json
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import rankdata

ROOT = Path('/mnt/disk/sajibacharjeedip/projects/MOSAIC'); RES = ROOT / 'data/raw/pad_v210'
PROMOTER = {'TSS1500', 'TSS200', "5'UTR", '1stExon'}; BODY = {'Body'}
RHO_CUT = -0.2; N_EXPR = 8000; N_METH = 4000; Q_LO, Q_HI = 0.05, 0.95; CIMP_MEDIAN = 0.2
OMIC_OF = {'e': 'expr', 'hp': 'expr', 'hn': 'expr', 'p': 'meth', 'b': 'meth', 'r': 'mirna', 'rh': 'mirna'}


def refuse_f(name):
    assert not str(name).startswith('f_'), f'refusing F set {name}'


# ---------------- resources (S0) ----------------
def read_gene_info():
    """Entrez <-> symbol, chromosome. Official symbol first, then a unique synonym."""
    df = pd.read_csv(RES / 'Homo_sapiens.gene_info.gz', sep='\t', usecols=['GeneID', 'Symbol', 'Synonyms', 'chromosome', 'type_of_gene'], dtype=str)
    sym2id = dict(zip(df.Symbol, df.GeneID)); syn = {}
    for gid, s in zip(df.GeneID, df.Synonyms):
        if s == '-': continue
        for t in s.split('|'): syn.setdefault(t, []).append(gid)
    for t, g in syn.items():
        if t not in sym2id and len(set(g)) == 1: sym2id[t] = g[0]
    return sym2id, dict(zip(df.GeneID, df.Symbol)), dict(zip(df.GeneID, df.chromosome))


def mrna_to_entrez(cols):
    """mRNA column labels to Entrez IDs. The Xena sets use gene symbols (old symbols included) and a few bare Entrez numbers; the MOGONET
    release uses 'symbol|Entrez'. Symbols resolve by official symbol, then a unique synonym. Unresolved or repeated ones keep a 'sym:' label (no probes map to them)."""
    sym2id, _, _ = read_gene_info(); out, seen = [], set()
    for c in np.asarray(cols).astype(str):
        if '|' in c and c.split('|')[-1].isdigit(): g = c.split('|')[-1]
        elif c.isdigit(): g = c
        else: g = sym2id.get(c.split('|')[0], 'sym:' + c)
        if g in seen: g = 'sym:' + c
        seen.add(g); out.append(g)
    return np.array(out)


def read_hallmark():
    out = {}
    for line in open(RES / 'h.all.v2024.1.Hs.entrez.gmt'):
        p = line.rstrip('\n').split('\t'); out[p[0].replace('HALLMARK_', '')] = p[2:]
    return out


def build_cpg_map(raw_file, out=None):
    """Probe-to-gene map from a raw methylation file (columns ENTITY_STABLE_ID, NAME, DESCRIPTION). One row per (probe, gene);
    region flags are the union of the probe's regions. Returns the DataFrame and a report dict."""
    sym2id, id2sym, _ = read_gene_info()
    df = pd.read_csv(raw_file, sep='\t', usecols=['ENTITY_STABLE_ID', 'NAME', 'DESCRIPTION'], dtype=str)
    n_probe = len(df); named = df.dropna(subset=['NAME']); named = named[named.NAME != 'NA']
    rows = []
    for cg, nm, ds in zip(named.ENTITY_STABLE_ID, named.NAME, named.DESCRIPTION):
        regs = set(str(ds).split(';')) if isinstance(ds, str) else set()
        prom, body = bool(regs & PROMOTER), bool(regs & BODY)
        if not (prom or body): continue
        for s in dict.fromkeys(nm.split(';')):
            g = sym2id.get(s)
            rows.append((cg, g if g is not None else '', s, prom, body))
    m = pd.DataFrame(rows, columns=['cg', 'entrez', 'symbol', 'promoter', 'body'])
    rep = {'n_probes_file': n_probe, 'n_probes_with_gene_name': int(len(named)), 'n_gene_probe_rows': len(m),
           'share_rows_without_entrez': float((m.entrez == '').mean())}
    m = m[m.entrez != '']
    if out is not None: m.to_csv(out, sep='\t', index=False, compression='gzip')
    return m, rep


def mapping_check(cpg_map, mrna_entrez):
    """Share of promoter probes (with a gene name) whose gene maps to an Entrez ID that is present in the mRNA block."""
    s = set(map(str, mrna_entrez)); pr = cpg_map[cpg_map.promoter]
    return float(pr.entrez.isin(s).mean()), int(pr.cg.nunique())


def load_cpg_map():
    return pd.read_csv(RES / 'cpg_gene_map.tsv.gz', sep='\t', dtype={'entrez': str})


# ---------------- per-fold features ----------------
def mvalue(beta):
    b = np.clip(beta, 1e-3, 1 - 1e-3); return np.log2(b / (1 - b))


def zscore_fit(A):
    mu = A.mean(0); sd = A.std(0); sd = np.where(sd < 1e-8, 1.0, sd); return mu, sd


def _spearman_cols(Rm, Re, gidx):
    """Pearson correlation of already-ranked columns. Rm: n x P (probe ranks), Re: n x G (gene ranks), gidx: gene index for each probe."""
    Rm = Rm - Rm.mean(0); Er = Re - Re.mean(0); Er = Er[:, gidx]
    num = (Rm * Er).sum(0); den = np.sqrt((Rm ** 2).sum(0) * (Er ** 2).sum(0))
    return np.where(den > 0, num / np.where(den > 0, den, 1), 0.0)


def build(raw, tr, cpg_map=None, hallmark=None, shuffle_seed=None, chunk=40000, log=print):
    """raw: dict with mrna, meth, mirna (n x p float, NaN allowed) and mrna_cols (Entrez strings), meth_cols (probe ids), mirna_cols.
    tr: training row indices (outer-training only). Returns a dict with the dense feature matrix X (all rows), program matrix S, group
    structure, feature type labels and a report. cpg_map and hallmark can be replaced (prior control)."""
    cpg_map = load_cpg_map() if cpg_map is None else cpg_map
    hallmark = read_hallmark() if hallmark is None else hallmark
    n = raw['mrna'].shape[0]; tr = np.asarray(tr); rep = {}
    # --- expression
    E = raw['mrna'].astype(np.float32); med = np.nanmedian(E[tr], 0); med = np.where(np.isnan(med), 0, med); E = np.where(np.isnan(E), med, E)
    genes = mrna_to_entrez(raw['mrna_cols']); _, id2sym, _ = read_gene_info(); gpos = {g: i for i, g in enumerate(genes)}
    mu, sd = zscore_fit(E[tr]); Z = (E - mu) / sd
    q_lo, q_hi = np.quantile(Z[tr], [Q_LO, Q_HI], axis=0)
    # --- methylation (probe level)
    reduced = raw.get('meth_is_gene_level', False)
    G = len(genes); P_c = np.zeros((n, G), np.float32); c_cnt = np.zeros(G); P_all = np.zeros((n, G), np.float32); a_cnt = np.zeros(G)
    P_b = np.zeros((n, G), np.float32); b_cnt = np.zeros(G); cimp_sum = np.zeros(n); cimp_cnt = 0; n_prom_probe = 0
    if reduced:
        # MOGONET release: gene-level methylation named by symbol; p_ig is that value, no body, no coupling step
        sym2id, _, _ = read_gene_info(); cols = np.asarray(raw['meth_cols']).astype(str)
        M = raw['meth'].astype(np.float32); medm = np.nanmedian(M[tr], 0); medm = np.where(np.isnan(medm), 0, medm); M = np.where(np.isnan(M), medm, M)
        hit = 0
        for j, s in enumerate(cols):
            g = sym2id.get(s)
            if g is not None and g in gpos: P_c[:, gpos[g]] = M[:, j]; c_cnt[gpos[g]] = 1; P_all[:, gpos[g]] = M[:, j]; a_cnt[gpos[g]] = 1; hit += 1
        rep['reduced_meth_genes_mapped'] = hit; rep['reduced_meth_genes_total'] = len(cols)
        cimp = None
    else:
        cm = cpg_map[cpg_map.entrez.isin(gpos)]
        pos = {c: i for i, c in enumerate(np.asarray(raw['meth_cols']).astype(str))}
        cm = cm[cm.cg.isin(pos)]
        cg_idx = cm.cg.map(pos).to_numpy(); g_idx = cm.entrez.map(gpos).to_numpy(); prom = cm.promoter.to_numpy(); body = cm.body.to_numpy()
        if shuffle_seed is not None:  # prior control: shuffle the probe-to-gene map (caller may do within-chromosome shuffles instead)
            g_idx = np.random.default_rng(shuffle_seed).permutation(g_idx)
        Mraw = raw['meth']; pr_probes = np.unique(cg_idx[prom]); n_prom_probe = len(pr_probes)
        # rank of expression for Spearman (training rows)
        Re = rankdata(E[tr], axis=0).astype(np.float32)
        probes_all = np.unique(cg_idx); n_coupled = 0
        for s0 in range(0, len(probes_all), chunk):
            pc = probes_all[s0:s0 + chunk]; Bc = Mraw[:, pc].astype(np.float32)
            medp = np.nanmedian(Bc[tr], 0); medp = np.where(np.isnan(medp), 0.5, medp); Bc = np.where(np.isnan(Bc), medp, Bc)
            Mc = mvalue(Bc); loc = {p: i for i, p in enumerate(pc)}
            sel = np.isin(cg_idx, pc); ci = np.fromiter((loc[p] for p in cg_idx[sel]), int, sel.sum()); gi = g_idx[sel]; pm = prom[sel]; bm = body[sel]
            # Spearman on promoter pairs (training rows)
            rho = np.zeros(len(ci))
            if pm.any():
                Rm = rankdata(Mc[tr][:, np.unique(ci[pm])], axis=0).astype(np.float32); lm = {p: i for i, p in enumerate(np.unique(ci[pm]))}
                rho[pm] = _spearman_cols(Rm[:, [lm[c] for c in ci[pm]]], Re, gi[pm])
            coupled = pm & (rho < RHO_CUT); n_coupled += int(coupled.sum())
            for mask, S, cnt in ((coupled, P_c, c_cnt), (pm, P_all, a_cnt), (bm, P_b, b_cnt)):
                if mask.any():
                    A = sp.csr_matrix((np.ones(mask.sum(), np.float32), (ci[mask], gi[mask])), shape=(len(pc), G))
                    S += (Mc @ A).astype(np.float32); cnt += np.asarray(A.sum(0)).ravel()
            # CIMP probes: promoter probes mostly unmethylated in the training rows (median beta < 0.2)
            pp = np.unique(ci[pm]); low = pp[np.median(Bc[tr][:, pp], 0) < CIMP_MEDIAN]
            if len(low): cimp_sum += Mc[:, low].sum(1); cimp_cnt += len(low)
        rep.update({'n_promoter_probes_mapped': int(n_prom_probe), 'n_coupled_pairs': int(n_coupled), 'n_probes_mapped': int(len(probes_all)), 'n_probes_total': int(Mraw.shape[1])})
        cimp = cimp_sum / max(cimp_cnt, 1) if cimp_cnt else None
    # p_ig: coupled promoter mean, else mean of all promoter probes; b_ig: body mean
    has_c = c_cnt > 0; has_p = a_cnt > 0; has_b = b_cnt > 0
    Pm = np.where(has_c, P_c / np.maximum(c_cnt, 1), np.where(has_p, P_all / np.maximum(a_cnt, 1), 0)).astype(np.float32)
    Bm = (P_b / np.maximum(b_cnt, 1)).astype(np.float32)
    has_pm = has_c | has_p
    # --- gene universe (label-free, training rows)
    var_e = E[tr].var(0); top_e = set(np.argsort(-var_e)[:N_EXPR].tolist())
    vp = np.where(has_c, Pm[tr].var(0), -1.0); cand = np.where(has_c)[0]
    top_m = set(cand[np.argsort(-vp[cand])[:N_METH]].tolist())
    rank_e = np.argsort(np.argsort(-var_e)); rank_m = np.full(G, -1); rank_m[cand] = np.argsort(np.argsort(-vp[cand]))
    universe = np.array(sorted(top_e | top_m)); rep.update({'n_universe': int(len(universe)), 'n_universe_expr': len(top_e), 'n_universe_meth_only': int(len(top_m - top_e)), 'n_genes_with_coupled_cpg': int(has_c.sum())})
    # --- assemble gene blocks
    cols, types, grp, names = [], [], [], []
    def add(vec, t, gi):
        cols.append(vec.astype(np.float32)); types.append(t); grp.append(gi)
    gnames = []
    for gi, g in enumerate(universe):
        gnames.append(id2sym.get(genes[g], genes[g])); z = Z[:, g]
        add(z, 'e', gi); add(np.maximum(0, z - q_hi[g]), 'hp', gi); add(np.maximum(0, q_lo[g] - z), 'hn', gi)
        if has_pm[g]: add(Pm[:, g], 'p', gi)
        if has_b[g]: add(Bm[:, g], 'b', gi)
    ng = len(universe)
    # --- miRNA: each miRNA is its own group of [level, upper hinge]
    R = raw['mirna'].astype(np.float32); medr = np.nanmedian(R[tr], 0); medr = np.where(np.isnan(medr), 0, medr); R = np.where(np.isnan(R), medr, R)
    mur, sdr = zscore_fit(R[tr]); Rz = (R - mur) / sdr; rq = np.quantile(Rz[tr], Q_HI, axis=0)
    for j, nm in enumerate(np.asarray(raw['mirna_cols']).astype(str)):
        add(Rz[:, j], 'r', ng + j); add(np.maximum(0, Rz[:, j] - rq[j]), 'rh', ng + j); gnames.append(nm)
    X = np.stack(cols, 1); types = np.array(types); grp = np.array(grp)
    # standardise every column with training mean and SD (hinges too: rare outliers become large, which is what a driver signal looks like)
    cm_, cs_ = X[tr].mean(0), X[tr].std(0); keep = cs_ > 1e-6
    X = ((X - cm_) / np.where(keep, cs_, 1))[:, keep]; types = types[keep]; grp = grp[keep]
    # re-index groups to be contiguous without gaps
    ug, grp = np.unique(grp, return_inverse=True); gnames = [gnames[i] for i in ug]; is_mir = np.array([i >= ng for i in ug])
    # --- programs
    pn, ps = [], []
    for nm, members in hallmark.items():
        idx = [gpos[g] for g in members if g in gpos]
        if len(idx) >= 3: pn.append('EXPR_' + nm); ps.append(Z[:, idx].mean(1))
    for nm, members in hallmark.items():
        idx = [gpos[g] for g in members if g in gpos and has_pm[gpos[g]]]
        if len(idx) >= 3:
            zp = (Pm[:, idx] - Pm[tr][:, idx].mean(0)) / np.where(Pm[tr][:, idx].std(0) < 1e-8, 1, Pm[tr][:, idx].std(0)); pn.append('METH_' + nm); ps.append(zp.mean(1))
    if cimp is not None: pn.append('CIMP'); ps.append(cimp)
    if not ps:  # crash fix 2026-11-05: rosmap (MOGONET features) has no gene set with 3 or more mapped genes; one constant column, no setting changed
        pn.append("NONE"); ps.append(np.zeros(X.shape[0], np.float32))
    S = np.stack(ps, 1).astype(np.float32); sm, ss = S[tr].mean(0), S[tr].std(0); S = (S - sm) / np.where(ss < 1e-8, 1, ss)
    rep.update({'n_features': int(X.shape[1]), 'n_groups': int(len(gnames)), 'n_programs': int(S.shape[1])})
    return {'X': X.astype(np.float32), 'S': S, 'group': grp, 'group_names': np.array(gnames), 'group_is_mirna': is_mir, 'types': types,
            'program_names': np.array(pn), 'report': rep, 'universe_entrez': genes[universe], 'group_ids': np.array([genes[g] for g in universe] + [''] * R.shape[1])[ug], 'has_coupled': has_c[universe],
            'all_genes': genes, 'rank_expr_var': rank_e, 'rank_meth_var': rank_m, 'has_coupled_all': has_c, 'has_promoter_all': has_pm}


def omic_factor(types, f_meth, f_mirna):
    f = np.ones(len(types), np.float32); f[np.isin(types, ['p', 'b'])] = f_meth; f[np.isin(types, ['r', 'rh'])] = f_mirna; return f
