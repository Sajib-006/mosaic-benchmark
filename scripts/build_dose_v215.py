#!/usr/bin/env python3
"""v215: build the development-only d_* tasks and the fresh q_* panel (docs/PLAN_v215_new_method.md, sections 4.1 and 5). Copy of the build_mech_v214.py pattern.
Usage: build_dose_v215.py dev [--counts-only] | fresh [--counts-only] [names...]
`fresh` refuses to run unless docs/FREEZE_v215.md exists and names its commit hash. --counts-only prints label counts, coverage and overlap (no npz, no folds).
Labels come only from the public tables named in the plan; GISTIC: amp = 2 vs rest, del = -2 vs rest; arm calls: loss (-1) vs neutral (0), gains and NA dropped."""
import json, sys, datetime, re
import numpy as np, pandas as pd
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'scripts'))
import check_labels_v214 as C
import build_fresh_v208 as B
import bench_data_v193 as BD
ROOT = BD.ROOT; SETS = B.SETS; XD = ROOT / 'data/raw/bench_v192/xena'; DR = ROOT / 'data/raw/dose_v215'
TODAY = datetime.date.today().isoformat(); MINCLS, MINN, MINCOV = 25, 150, 0.90
ENT = {'CDKN2A': 1029, 'CCND1': 595, 'MDM2': 4193, 'MYC': 4609, 'SOX2': 6657, 'EGFR': 1956, 'E2F3': 1871, 'RB1': 5925, 'FGFR1': 2260}
STUDY = {'HNSC': 'hnsc', 'BLCA': 'blca', 'PRAD': 'prad', 'PAAD': 'paad', 'LGG': 'lgg', 'LIHC': 'lihc', 'CESC': 'cesc', 'SARC': 'sarc', 'PCPG': 'pcpg', 'THCA': 'thca', 'ESCA': 'esca'}
# name: (cancer, kind, spec)
DEV = {'d_hnsc_egfr': ('HNSC', 'gistic', ('EGFR', 'amp')), 'd_blca_e2f3': ('BLCA', 'gistic', ('E2F3', 'amp')), 'd_prad_rb1': ('PRAD', 'gistic', ('RB1', 'del')),
       'd_paad_cdkn2a': ('PAAD', 'gistic', ('CDKN2A', 'del')), 'd_lgg_codel': ('LGG', 'lgg_codel', None), 'd_lihc_8p': ('LIHC', 'arm', '8p')}
FRESH = {'q_hnsc_cdkn2a': ('HNSC', 'gistic', ('CDKN2A', 'del')), 'q_blca_ccnd1': ('BLCA', 'gistic', ('CCND1', 'amp')), 'q_blca_mdm2': ('BLCA', 'gistic', ('MDM2', 'amp')),
         'q_prad_myc': ('PRAD', 'gistic', ('MYC', 'amp')), 'q_cesc_sox2': ('CESC', 'gistic', ('SOX2', 'amp')), 'q_sarc_cdkn2a': ('SARC', 'gistic', ('CDKN2A', 'del')),
         'q_prad_cna': ('PRAD', 'subtype_cna', None), 'q_hnsc_3p': ('HNSC', 'arm', '3p'), 'q_pcpg_1p': ('PCPG', 'arm', '1p'), 'q_paad_18q': ('PAAD', 'arm', '18q'),
         'q_hnsc_hpv': ('HNSC', 'hpv', None), 'q_blca_kmt2d': ('BLCA', 'bank', 'BLCA:mut_KMT2D'), 'q_lihc_ctnnb1': ('LIHC', 'bank', 'LIHC:mut_CTNNB1'), 'q_thca_braf': ('THCA', 'bank', 'THCA:mut_BRAF')}
# reserves, same group, used only when a main task fails (plan 5.3)
RESERVE = {'q_hnsc_sox2': ('HNSC', 'gistic', ('SOX2', 'amp')), 'q_blca_rb1': ('BLCA', 'gistic', ('RB1', 'del')), 'q_blca_fgfr1': ('BLCA', 'gistic', ('FGFR1', 'amp')),
           'q_sarc_rb1': ('SARC', 'gistic', ('RB1', 'del')), 'q_hnsc_myc': ('HNSC', 'gistic', ('MYC', 'amp')), 'q_esca_cdkn2a': ('ESCA', 'gistic', ('CDKN2A', 'del')),
           'q_hnsc_cna': ('HNSC', 'subtype_cna', None)}
_gcache, _arm = {}, None


def taylor():
    global _arm
    if _arm is None:
        t = pd.read_csv(DR / 'taylor_arm_calls.txt', sep='\t', lineterminator='\r' if b'\r' in open(DR / 'taylor_arm_calls.txt', 'rb').read(2000) else None)
        t.columns = [re.sub(r'.*\((\d+[pq])\)', r'\1', c.strip()) for c in t.columns]
        t = t.rename(columns={'13': '13q', '14': '14q', '15': '15q', '21': '21q', '22': '22q'}); t['Sample'] = t['Sample'].str.strip()
        t = t[t.Sample.str[13:15] == '01']; t.index = t.Sample.str[:12]; _arm = t[~t.index.duplicated()]
    return _arm


def gistic(cancer):
    if cancer in _gcache: return _gcache[cancer]
    st = STUDY[cancer]; sid = f'{st}_tcga_pan_can_atlas_2018'; inv = {v: k for k, v in ENT.items()}
    url = f'/molecular-profiles/{sid}_gistic/discrete-copy-number/fetch?discreteCopyNumberEventType=ALL&projection=SUMMARY'
    r = C.post(url, {'sampleListId': f'{sid}_cna', 'entrezGeneIds': list(ENT.values())}) or C.post(url, {'sampleListId': f'{sid}_all', 'entrezGeneIds': list(ENT.values())})
    df = pd.DataFrame(r); DR.mkdir(parents=True, exist_ok=True); df.to_csv(DR / f'gistic_{st}_{TODAY}.csv', index=False)
    _gcache[cancer] = C.prim(df.pivot_table(index='sampleId', columns='entrezGeneId', values='alteration', aggfunc='first').rename(columns=inv).copy()); return _gcache[cancer]


def make_label(cancer, kind, spec):
    if kind == 'gistic':
        g, ev = spec; v = gistic(cancer)[g]; return v.map(lambda x: ev if x == (2 if ev == 'amp' else -2) else 'not')
    if kind == 'arm':
        a = taylor()[spec]; return a.map(lambda x: 'loss' if x == -1 else 'neutral' if x == 0 else np.nan)
    if kind == 'lgg_codel':
        d = pd.DataFrame(C.get('/studies/lgg_tcga_pan_can_atlas_2018/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY&pageSize=10000000'))
        s = d[d.clinicalAttributeId == 'SUBTYPE'].set_index('patientId').value; return s.map(lambda x: 'codel' if x == 'LGG_IDHmut-codel' else 'noncodel')
    if kind == 'hpv':
        d = pd.DataFrame(C.get('/studies/hnsc_tcga_pan_can_atlas_2018/clinical-data?clinicalDataType=PATIENT&projection=SUMMARY&pageSize=10000000'))
        s = d[d.clinicalAttributeId == 'SUBTYPE'].set_index('patientId').value; return s[s.isin(['HNSC_HPV-', 'HNSC_HPV+'])]
    if kind == 'subtype_cna':
        sub = pd.read_csv(XD / 'TCGASubtype.20170308.tsv.gz', sep='\t').set_index('sampleID'); return C.prim(sub['Subtype_CNA'].copy())
    if kind == 'bank':
        L = pd.read_csv(ROOT / 'data/taskbank_v199/labels.csv'); return L[L.task == spec].set_index('patient').label.astype(str)
    raise ValueError(kind)


def clean(s):
    s = s.dropna().astype(str); return s[~s.str.contains(r'^\[|^NA$|^nan$|Not Available|Unknown|Discrepancy|^$|^GX$|^Unclassified', case=False, regex=True)]


def used_labels():
    """Every label already used (old 10, v214 15, d_* if built, bank tasks of F by label only) for the Cramer's V rule."""
    out = {}
    for n in ['brca_tcga', 'prad', 'hnsc', 'lgg', 'kipan', 'ucec', 'stad', 'coadread']:
        z = np.load(SETS / f'{n}.npz', allow_pickle=True); out[n] = (n.upper(), pd.Series(z['y'].astype(str), index=z['ids'].astype(str)))
    lab = pd.read_csv(ROOT / 'data/mech_v214/labels.csv')
    for t, g in lab.groupby('task'): out[t] = (t.split('_')[1].upper(), g.set_index('patient').label.astype(str))
    for f in sorted(SETS.glob('d_*.npz')):
        z = np.load(f, allow_pickle=True); out[f.stem] = (f.stem.split('_')[1].upper(), pd.Series(z['y'].astype(str), index=z['ids'].astype(str)))
    bank = pd.read_csv(ROOT / 'data/taskbank_v199/labels.csv')
    for t in ['THCA:histological_type', 'THCA:Subtype_CNA', 'LIHC:histological_grade', 'LIHC:Subtype_CNA', 'SARC:histological_type', 'SARC:mut_TP53', 'PAAD:histological_grade', 'PAAD:mut_TP53',
              'BLCA:mut_TP53', 'CESC:histological_grade', 'CESC:mut_PIK3CA']:
        out['F:' + t] = (t.split(':')[0], bank[bank.task == t].set_index('patient').label.astype(str))
    return out


def cramer(a, b):
    from scipy.stats import chi2_contingency
    i = a.index.intersection(b.index)
    if len(i) < 50: return len(i), np.nan
    t = pd.crosstab(a[i], b[i]); k = min(t.shape) - 1
    return len(i), (round(float(np.sqrt(chi2_contingency(t)[0] / (t.values.sum() * k))), 3) if k > 0 else np.nan)


def pick_arm_tasks(cancer_of, have):
    """Arm rule (plan 5.2): most frequent arm loss whose arm holds no gene of another label of that cancer in this project."""
    bm = pd.read_csv(DR / 'biomart_grch37_genes.tsv', sep='\t'); bm.columns = ['entrez', 'sym', 'chr', 'start', 'end']
    cb = pd.read_csv(DR / 'cytoBand.txt.gz', sep='\t', header=None, names=['chr', 's', 'e', 'name', 'stain']); cb['chr'] = cb.chr.str.replace('chr', '')
    pend = cb[cb.name.str.startswith('p')].groupby('chr').e.max()
    def arm_of(sym):
        r = bm[bm.sym == sym].dropna(subset=['chr']); r = r[r.chr.isin([str(i) for i in range(1, 23)])]; r = r.iloc[0]; return f'{r.chr}' + ('p' if (r.start + r.end) / 2 <= pend[str(r.chr)] else 'q')
    other = {'HNSC': ['CDKN2A', 'CCND1', 'EGFR', 'SOX2', 'MYC'], 'PCPG': [], 'PAAD': ['CDKN2A', 'TP53']}
    t = taylor(); res = {}
    for c in ['HNSC', 'PCPG', 'PAAD']:
        pts = [p for p in cancer_of.index[cancer_of == c] if p in have and p in t.index]; bad = {arm_of(g) for g in other[c]}
        fr = {a: float((t.loc[pts, a] == -1).mean()) for a in t.columns[3:] if a.endswith(('p', 'q')) and a not in bad and not (t.loc[pts, a].isna().mean() > 0.2)}
        top = sorted(fr.items(), key=lambda kv: -kv[1])[:4]; res[c] = {'excluded_arms': sorted(bad), 'top4': top}
    return res


def main():
    mode = sys.argv[1]; counts_only = '--counts-only' in sys.argv; only = [a for a in sys.argv[2:] if not a.startswith('--') and a != 'arm_pick']
    if mode == 'fresh':
        fz = ROOT / 'docs/FREEZE_v215.md'
        if not fz.exists() or not re.search(r'[0-9a-f]{7,40}', fz.read_text()): print('REFUSED: docs/FREEZE_v215.md missing or has no commit hash'); sys.exit(2)
    TASKS = DEV if mode == 'dev' else {**FRESH, **RESERVE}
    rna, mir = B.omics(); print('omics loaded', rna.shape, mir.shape, flush=True)
    if not counts_only and not B.reproduce(rna, mir): print('REPRODUCTION CHECK FAILED: stop'); sys.exit(1)
    cancer_of, _ = C.have3(); cache = {}; info = {}; labs = {}; used = used_labels(); rows = []
    cj = SETS / f'counts_{mode}_v215.json'
    if only and cj.exists(): info = json.loads(cj.read_text())
    for name, (cancer, kind, spec) in TASKS.items():
        if only and name not in only: continue
        try: s = clean(make_label(cancer, kind, spec))
        except Exception as e: print(name, 'LABEL ERROR', e, flush=True); info[name] = {'error': str(e)}; continue
        s = s[s.index.isin(set(cancer_of.index[cancer_of == cancer]))]; lab0 = len(s); study = STUDY[cancer]
        if study not in cache: cache[study] = B.meth_from_cache(study)
        M = cache[study]; have = set(rna.index) & set(mir.index) & set(M.index); cov = sum(p in have for p in s.index) / max(lab0, 1)
        s = s[[p in have for p in s.index]]; vc = s.value_counts(); dropped = vc[vc < MINCLS].to_dict(); s = s[s.isin(vc[vc >= MINCLS].index)]
        ids = sorted(s.index); k = s.nunique(); labs[name] = s
        vs = {u: cramer(s, v) for u, (c, v) in used.items() if c == cancer}
        vs.update({u: cramer(s, v) for u, v in labs.items() if TASKS[u][0] == cancer and u != name and u.startswith(name[0])})
        vmax = max([v[1] for v in vs.values() if not np.isnan(v[1])] or [0]); info[name] = {'cancer': cancer, 'n': len(ids), 'k': int(k), 'classes': s.loc[ids].value_counts().to_dict(), 'dropped_classes_lt25': dropped,
                                                                                         'coverage_all3': round(cov, 3), 'max_cramer_v_vs_used': vmax, 'v_detail': {u: v for u, v in vs.items() if not np.isnan(v[1]) and v[1] >= 0.3}}
        ok = cov >= MINCOV and len(ids) >= MINN and k >= 2 and (vmax < 0.5 or mode == 'dev')
        info[name]['passes_rules'] = bool(ok); print(name, json.dumps(info[name], default=int), flush=True)
        if counts_only or not ok: continue
        b = B.blocks(ids, rna, mir, M); y = s.loc[ids].to_numpy().astype(str)
        np.savez_compressed(SETS / f'{name}.npz', ids=np.asarray(ids), y=y, **{f'{o}_X': v.to_numpy(np.float32) for o, v in b.items()}, **{f'{o}_cols': np.asarray(v.columns.astype(str)) for o, v in b.items()})
        BD.folds(name, y); info[name]['features'] = {o: int(v.shape[1]) for o, v in b.items()}
    if mode == 'fresh' or 'arm_pick' in sys.argv:
        have_all = set(rna.index) & set(mir.index); info['_arm_rule'] = pick_arm_tasks(cancer_of, have_all); print('arm rule', info['_arm_rule'])
    suffix = '_counts' if counts_only else ''
    (SETS / f'counts_{mode}_v215{suffix}.json').write_text(json.dumps(info, indent=2, default=int)); (ROOT / 'docs/dose_v215').mkdir(parents=True, exist_ok=True)
    (ROOT / f'docs/dose_v215/counts_{mode}_v215{suffix}.json').write_text(json.dumps(info, indent=2, default=int))


if __name__ == '__main__':
    main()
