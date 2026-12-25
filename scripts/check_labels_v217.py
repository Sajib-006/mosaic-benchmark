#!/usr/bin/env python3
"""v217: label-only check for the expanded mechanism panel (docs/PREREG_v217_mechanism_panel.md, section 1 and 6 step 2).
Reads labels and which omics are measured (same have3() as v214). It compares labels with labels only (Cramer's V). No omic value is read
against any label, no model is run, no fold file and no score is opened.
Outputs (Deepmed2): artifacts/bench_v217/label_check_v217.json  (per candidate: source, counts, coverage, tier, size flags)
                    artifacts/bench_v217/overlap_v217.json      (V of each candidate against every earlier set and against other candidates, same cancer)
                    data/mech_v217/cand_labels.csv.gz           (cleaned candidate labels: task, patient, label; before the omics intersection)
                    data/raw/mech_v217/*                        (raw API responses with the date)
"""
import sys, json, datetime, itertools
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import chi2_contingency
ROOT = Path('/mnt/disk/sajibacharjeedip/projects/MOSAIC'); sys.path.insert(0, str(ROOT / 'scripts'))
import check_labels_v214 as C
XD = ROOT / 'data/raw/bench_v192/xena'; SETS = ROOT / 'data/raw/bench_v192/sets'
OUT = ROOT / 'artifacts/bench_v217'; OUT.mkdir(parents=True, exist_ok=True)
RAW = ROOT / 'data/raw/mech_v217'; RAW.mkdir(parents=True, exist_ok=True); LABD = ROOT / 'data/mech_v217'; LABD.mkdir(parents=True, exist_ok=True)
TODAY = datetime.date.today().isoformat(); MINCLS, MINN = 25, 150
ENT = {'CDKN2A': 1029, 'SOX2': 6657, 'CCND1': 595, 'MYC': 4609, 'RB1': 5925, 'MDM2': 4193, 'FGFR1': 2260, 'EGFR': 1956, 'CDK4': 1019, 'ERBB2': 2064}
STUDY = {'HNSC': 'hnsc', 'BLCA': 'blca', 'PRAD': 'prad', 'CESC': 'cesc', 'SARC': 'sarc', 'LGG': 'lgg', 'ESCA': 'esca', 'LIHC': 'lihc', 'BRCA': 'brca', 'STAD': 'stad', 'UCEC': 'ucec', 'LUSC': 'lusc'}

# (set name, cancer, class, kind, sources). kind: main or reserve; order in this list is the document order within a class.
# sources: tried in order, first one that returns any label is used (the prereg-named source comes first).
G = lambda c, g, k: [('gistic', c, g, k)]
CANDS = [
    # driver, main rows D1..D10
    ('r_hnsc_cdkn2a', 'HNSC', 'driver', 'main', G('HNSC', 'CDKN2A', 'del')), ('r_hnsc_sox2', 'HNSC', 'driver', 'main', G('HNSC', 'SOX2', 'amp')),
    ('r_blca_ccnd1', 'BLCA', 'driver', 'main', G('BLCA', 'CCND1', 'amp')), ('r_prad_myc', 'PRAD', 'driver', 'main', G('PRAD', 'MYC', 'amp')),
    ('r_cesc_sox2', 'CESC', 'driver', 'main', G('CESC', 'SOX2', 'amp')), ('r_sarc_cdkn2a', 'SARC', 'driver', 'main', G('SARC', 'CDKN2A', 'del')),
    ('r_lgg_cdkn2a', 'LGG', 'driver', 'main', G('LGG', 'CDKN2A', 'del')), ('r_esca_cdkn2a', 'ESCA', 'driver', 'main', G('ESCA', 'CDKN2A', 'del')),
    ('r_sarc_rb1', 'SARC', 'driver', 'main', G('SARC', 'RB1', 'del')), ('r_esca_myc', 'ESCA', 'driver', 'main', G('ESCA', 'MYC', 'amp')),
    # driver reserves (tier A first in the document, then tier B)
    ('r_blca_mdm2', 'BLCA', 'driver', 'reserve', G('BLCA', 'MDM2', 'amp')), ('r_hnsc_myc', 'HNSC', 'driver', 'reserve', G('HNSC', 'MYC', 'amp')),
    ('r_blca_rb1', 'BLCA', 'driver', 'reserve', G('BLCA', 'RB1', 'del')), ('r_blca_fgfr1', 'BLCA', 'driver', 'reserve', G('BLCA', 'FGFR1', 'amp')),
    ('r_hnsc_fgfr1', 'HNSC', 'driver', 'reserve', G('HNSC', 'FGFR1', 'amp')), ('r_lgg_egfr', 'LGG', 'driver', 'reserve', G('LGG', 'EGFR', 'amp')),
    ('r_sarc_cdk4', 'SARC', 'driver', 'reserve', G('SARC', 'CDK4', 'amp')), ('r_lihc_ccnd1', 'LIHC', 'driver', 'reserve', G('LIHC', 'CCND1', 'amp')),
    ('r_thca_tert', 'THCA', 'driver', 'reserve', [('cbio', 'thca_tcga_pub', 'TERT_PROMOTER_MUTATION')]),
    ('r_brca_erbb2', 'BRCA', 'driver', 'reserve', G('BRCA', 'ERBB2', 'amp')), ('r_stad_erbb2', 'STAD', 'driver', 'reserve', G('STAD', 'ERBB2', 'amp')),
    ('r_ucec_myc', 'UCEC', 'driver', 'reserve', G('UCEC', 'MYC', 'amp')), ('r_lusc_sox2', 'LUSC', 'driver', 'reserve', G('LUSC', 'SOX2', 'amp')),
    ('r_lusc_cdkn2a', 'LUSC', 'driver', 'reserve', G('LUSC', 'CDKN2A', 'del')),
    # epigenetic E1..E11
    ('r_cesc_meth', 'CESC', 'epigenetic', 'main', [('cbio', 'cesc_tcga_pub', 'METHYLATION_CLUSTER'), ('sub', 'Subtype_DNAmeth')]),
    ('r_blca_meth', 'BLCA', 'epigenetic', 'main', [('cbio', 'blca_tcga_pub_2017', 'METHYLATION_CLUSTER'), ('sub', 'Subtype_DNAmeth')]),
    ('r_esca_meth', 'ESCA', 'epigenetic', 'main', [('cbio', 'esca_tcga_pub', 'METHYLATION_CLUSTER'), ('sub', 'Subtype_DNAmeth')]),
    ('r_sarc_meth', 'SARC', 'epigenetic', 'main', [('cbio', 'sarc_tcga_pub', 'METHYLATION_CLUSTER'), ('sub', 'Subtype_DNAmeth')]),
    ('r_paad_meth', 'PAAD', 'epigenetic', 'main', [('cbio', 'paad_tcga_pub', 'METHYLATION_CLUSTER'), ('sub', 'Subtype_DNAmeth')]),
    ('r_lgg_meth', 'LGG', 'epigenetic', 'main', [('sub', 'Subtype_DNAmeth')]),
    ('r_luad_meth', 'LUAD', 'epigenetic', 'main', [('cbio', 'luad_tcga_pub', 'METHYLATION_CLUSTER'), ('sub', 'Subtype_DNAmeth')]),
    ('r_lusc_meth', 'LUSC', 'epigenetic', 'main', [('cbio', 'lusc_tcga_pub', 'METHYLATION_CLUSTER'), ('sub', 'Subtype_DNAmeth')]),
    ('r_brca_meth', 'BRCA', 'epigenetic', 'main', [('cbio', 'brca_tcga_pub', 'METHYLATION_CLUSTER'), ('sub', 'Subtype_DNAmeth')]),
    ('r_ucec_meth', 'UCEC', 'epigenetic', 'main', [('cbio', 'ucec_tcga_pub', 'METHYLATION_CLUSTER')]),
    ('r_stad_cimp', 'STAD', 'epigenetic', 'main', [('cbio', 'stad_tcga_pub', 'CIMP_CATEGORY')]),
    # expression program X1..X12 and reserves
    ('r_lihc_mrna', 'LIHC', 'expression', 'main', [('bank', 'LIHC:Subtype_mRNA')]), ('r_cesc_hist', 'CESC', 'expression', 'main', [('cbio', 'cesc_tcga_pan_can_atlas_2018', 'SUBTYPE')]),
    ('r_lgg_hist', 'LGG', 'expression', 'main', [('cdr', 'histological_type')]), ('r_lgg_mrna', 'LGG', 'expression', 'main', [('sub', 'Subtype_mRNA')]),
    ('r_blca_mrna', 'BLCA', 'expression', 'main', [('cbio', 'blca_tcga_pub_2017', 'MRNA_CLUSTER'), ('sub', 'Subtype_mRNA')]),
    ('r_paad_mrna', 'PAAD', 'expression', 'main', [('cbio', 'paad_tcga_pub', 'MRNA_EXPRESSION_CLUSTER'), ('sub', 'Subtype_mRNA')]),
    ('r_kirp_mrna', 'KIRP', 'expression', 'main', [('sub', 'Subtype_mRNA')]), ('r_luad_mrna', 'LUAD', 'expression', 'main', [('sub', 'Subtype_mRNA')]),
    ('r_ucec_hist', 'UCEC', 'expression', 'main', [('cdr', 'histological_type')]), ('r_stad_lauren', 'STAD', 'expression', 'main', [('cbio', 'stad_tcga_pub', 'LAUREN_CLASS')]),
    ('r_lusc_mrna', 'LUSC', 'expression', 'main', [('sub', 'Subtype_mRNA')]), ('r_brca_lobular', 'BRCA', 'expression', 'main', [('cdr', 'histological_type')]),
    ('r_paad_hist', 'PAAD', 'expression', 'reserve', [('cdr', 'histological_type')]), ('r_thca_braf', 'THCA', 'expression', 'reserve', [('cbio', 'thca_tcga_pub', 'BRAFV600E_RAS')]),
]
# label restriction by name (the label definition in the prereg names the classes)
KEEP = {'r_ucec_hist': ['Endometrioid endometrial adenocarcinoma', 'Serous endometrial adenocarcinoma'],
        'r_brca_lobular': ['Infiltrating Ductal Carcinoma', 'Infiltrating Lobular Carcinoma'], 'r_lgg_hist': ['Astrocytoma', 'Oligodendroglioma', 'Oligoastrocytoma']}
CLEAN = r'^\[|^NA$|^nan$|Not Available|Unknown|Discrepancy|^$|^GX$|^Unclassified'


def gistic_all():
    need = {}
    for n, c, cl, k, srcs in CANDS:
        for s in srcs:
            if s[0] == 'gistic': need.setdefault(s[1], set()).add(s[2])
    out = {}
    for cancer, genes in need.items():
        st = STUDY[cancer]; sid = f'{st}_tcga_pan_can_atlas_2018'; inv = {ENT[g]: g for g in genes}
        url = f'/molecular-profiles/{sid}_gistic/discrete-copy-number/fetch?discreteCopyNumberEventType=ALL&projection=SUMMARY'
        r = C.post(url, {'sampleListId': f'{sid}_cna', 'entrezGeneIds': list(inv)}) or C.post(url, {'sampleListId': f'{sid}_all', 'entrezGeneIds': list(inv)})
        df = pd.DataFrame(r); df.to_csv(RAW / f'gistic_{st}_{TODAY}.csv', index=False); print(cancer, 'gistic rows', len(df), flush=True)
        if len(df): out[cancer] = C.prim(df.pivot_table(index='sampleId', columns='entrezGeneId', values='alteration', aggfunc='first').rename(columns=inv).copy())
    return out


_clin = {}
def clinattr(sid, att):
    for typ, idcol in [('SAMPLE', 'sampleId'), ('PATIENT', 'patientId')]:
        if (sid, typ) not in _clin:
            d = pd.DataFrame(C.get(f'/studies/{sid}/clinical-data?clinicalDataType={typ}&projection=SUMMARY&pageSize=10000000')); _clin[(sid, typ)] = d
            if len(d): d.to_csv(RAW / f'clinical_{sid}_{typ}_{TODAY}.csv', index=False)
        d = _clin[(sid, typ)]
        if not len(d): continue
        x = d[d.clinicalAttributeId == att]
        if len(x):
            s = x.set_index(idcol).value
            return C.prim(s.copy()) if typ == 'SAMPLE' else s[~s.index.duplicated()]
    return pd.Series(dtype=str)


def label_for(name, cancer, srcs, GI, sub, cdr, bank):
    for s in srcs:
        k = s[0]
        if k == 'gistic':
            M = GI.get(s[1]); v = None if M is None or s[2] not in M.columns else M[s[2]]
            if v is None: continue
            lab = v.map(lambda x: s[3] if x == (2 if s[3] == 'amp' else -2) else 'not'); src = f'cBioPortal {STUDY[s[1]]}_tcga_pan_can_atlas_2018 gistic {s[2]}'
        elif k == 'cbio': lab = clinattr(s[1], s[2]); src = f'cBioPortal {s[1]} {s[2]}'
        elif k == 'sub': lab = C.prim(sub[s[1]].copy()); src = f'TCGASubtype Xena {s[1]}'
        elif k == 'cdr': lab = cdr[s[1]]; src = f'TCGA CDR Xena {s[1]}'
        elif k == 'bank': lab = bank(s[1]); src = f'task bank v199 {s[1]}'
        lab = lab.dropna().astype(str)
        if len(lab): return lab, src
    return pd.Series(dtype=str), 'no source returned any label'


def cv(a, b):
    i = a.index.intersection(b.index)
    if len(i) < 50: return len(i), None, None
    t = pd.crosstab(a[i], b[i]); k = min(t.shape) - 1
    if k <= 0: return len(i), None, None
    n = t.values.sum(); v1 = float(np.sqrt(chi2_contingency(t)[0] / (n * k))); v0 = float(np.sqrt(chi2_contingency(t, correction=False)[0] / (n * k)))
    return len(i), round(v1, 3), round(v0, 3)


def main():
    cancer_of, keep = C.have3(); GI = gistic_all()
    cdrall = pd.read_csv(XD / 'Survival_SupplementalTable_S1_20171025_xena_sp', sep='\t'); cdrall = cdrall[~cdrall._PATIENT.duplicated()].set_index('_PATIENT')
    sub = pd.read_csv(XD / 'TCGASubtype.20170308.tsv.gz', sep='\t').set_index('sampleID')
    bankdf = pd.read_csv(ROOT / 'data/taskbank_v199/labels.csv'); bank = lambda t: bankdf[bankdf.task == t].set_index('patient').label.astype(str)
    rows, labs = [], {}
    for name, cancer, cls, kind, srcs in CANDS:
        cdr = cdrall[cdrall['cancer type abbreviation'] == cancer]
        s, src = label_for(name, cancer, srcs, GI, sub, cdr, bank)
        s = s[~s.str.contains(CLEAN, case=False, regex=True)]
        if name in KEEP: s = s[s.isin(KEEP[name])]
        if name == 'r_paad_hist': s = s.map(lambda v: 'ductal' if v.startswith('Pancreas-Adenocarcinoma Ductal Type') else 'other')
        if name == 'r_cesc_hist': s = s[s.isin(['CESC_SquamousCarcinoma', 'CESC_AdenoCarcinoma'])]
        pts = set(cancer_of.index[cancer_of == cancer]); s = s[s.index.isin(pts)]; lab0 = len(s)
        s3 = s[s.index.isin(keep)]; vc = s3.value_counts(); dropped = vc[vc < MINCLS].to_dict(); fin = s3[s3.isin(vc[vc >= MINCLS].index)]
        cov = round(len(s3) / max(lab0, 1), 3); k = int(fin.nunique()); n = int(len(fin))
        tier = 'A' if cov >= 0.90 else ('B' if cov >= 0.65 else 'none')
        r = {'task': name, 'cancer': cancer, 'class': cls, 'kind': kind, 'source': src, 'labelled': lab0, 'n_all3': int(len(s3)), 'coverage': cov, 'tier': tier,
             'classes_all3': {str(a): int(b) for a, b in vc.items()}, 'dropped_lt25': {str(a): int(b) for a, b in dropped.items()}, 'n_final': n, 'k_final': k,
             'size_ok': bool(n >= MINN and k >= 2), 'classes_final': {str(a): int(b) for a, b in fin.value_counts().items()}}
        rows.append(r); labs[name] = (s, fin); print(name, src, '| n', n, 'k', k, 'cov', cov, 'tier', tier, r['classes_final'], flush=True)
    pd.concat([pd.DataFrame({'task': n, 'patient': s.index, 'label': s.values, 'source': next(r['source'] for r in rows if r['task'] == n), 'download_date': TODAY}) for n, (s, f) in labs.items()]).to_csv(LABD / 'cand_labels.csv.gz', index=False)
    (OUT / 'label_check_v217.json').write_text(json.dumps(rows, indent=1, default=str))
    # overlap: candidate (final labels) vs every earlier set (final labels as stored) and vs other candidates of the same cancer
    earlier = ['brca_tcga', 'lgg', 'kipan', 'ucec', 'stad', 'coadread', 'prad', 'hnsc', 'f_thca_hist', 'f_thca_cna', 'f_lihc_grade', 'f_lihc_cna', 'f_sarc_hist', 'f_sarc_tp53', 'f_paad_grade',
               'f_paad_tp53', 'f_blca_tp53', 'f_cesc_grade', 'f_cesc_pik3ca', 'm_hnsc_ccnd1', 'm_blca_cdkn2a', 'm_prad_pten', 'm_lihc_myc', 'm_lgg_tert', 'm_lgg_idh', 'm_pcpg_meth', 'm_thca_meth',
               'm_lihc_meth', 'm_hnsc_meth', 'm_blca_pap', 'm_prad_gleason', 'm_kirp_type', 'm_hnsc_grade', 'm_thca_mrna', 'd_hnsc_egfr', 'd_blca_e2f3', 'd_prad_rb1', 'd_paad_cdkn2a', 'd_lgg_codel', 'd_lihc_8p']
    E = {}
    for e in earlier:
        z = np.load(SETS / f'{e}.npz', allow_pickle=True); E[e] = pd.Series(z['y'].astype(str), index=z['ids'].astype(str))
    ov = []
    for r in rows:
        a = labs[r['task']][1]
        if not len(a) or not r['size_ok']: continue
        for e, ys in E.items():
            n, v1, v0 = cv(a, ys)
            if n >= 50: ov.append({'a': r['task'], 'b': e, 'n_shared': n, 'V': v1, 'V_nocorr': v0})
        for r2 in rows:
            if r2['task'] <= r['task'] or r2['cancer'] != r['cancer'] or not r2['size_ok']: continue
            n, v1, v0 = cv(a, labs[r2['task']][1])
            if n >= 50: ov.append({'a': r['task'], 'b': r2['task'], 'n_shared': n, 'V': v1, 'V_nocorr': v0})
    (OUT / 'overlap_v217.json').write_text(json.dumps(ov, indent=1)); print('overlap pairs', len(ov), flush=True)
    (ROOT / 'docs/mech_v217').mkdir(parents=True, exist_ok=True)
    for f in ['label_check_v217.json', 'overlap_v217.json']: (ROOT / 'docs/mech_v217' / f).write_text((OUT / f).read_text())


if __name__ == '__main__':
    main()
