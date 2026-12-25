#!/usr/bin/env python3
"""v214: read-only label availability check for the biology-routed model choice panel (docs/PLAN_v214_biology_routing.md).
Counts labelled primary-tumour patients that have all three omics (mRNA, miRNA, 450K methylation) measured in the pretraining
store (data/pretrain_v198), per candidate task. Reads labels and which omics are measured only. No model, no fold file, no score.
Sources: TCGA CDR clinical table (Xena copy on disk), TCGASubtype (Xena copy on disk), cBioPortal REST API for PanCanAtlas
GISTIC discrete copy number, clinical attributes, and structural variants.
Output: artifacts/bench_v214/label_check.json and a printed table."""
import json, sys, time, urllib.request
from pathlib import Path
import numpy as np, pandas as pd

ROOT = Path(str(__import__('pathlib').Path(__file__).resolve().parents[1])); D = ROOT / 'data/raw/bench_v192/xena'; ST = ROOT / 'data/pretrain_v198'
OUT = ROOT / 'artifacts/bench_v214'; OUT.mkdir(parents=True, exist_ok=True); API = 'https://www.cbioportal.org/api'


def have3():
    ids = np.load(ST / 'ids.npy').astype(str); can = np.load(ST / 'cancer.npy').astype(str); ok = np.ones(len(ids), bool)
    for o in ('mrna', 'mirna', 'meth'):
        X = np.load(ST / f'{o}_X.npy', mmap_mode='r'); ok &= ~np.isnan(np.asarray(X[:, :200])).all(1)
    return pd.Series(can, index=ids), set(ids[ok])


def post(path, body):
    for t in range(4):
        try:
            r = urllib.request.Request(API + path, data=json.dumps(body).encode(), headers={'Content-Type': 'application/json', 'Accept': 'application/json'})
            return json.loads(urllib.request.urlopen(r, timeout=120).read())
        except Exception as e:
            print('  retry', path, e, flush=True); time.sleep(3 * (t + 1))
    return []


def get(path):
    for t in range(4):
        try:
            return json.loads(urllib.request.urlopen(urllib.request.Request(API + path, headers={'Accept': 'application/json'}), timeout=180).read())
        except Exception as e:
            print('  retry', path, e, flush=True); time.sleep(3 * (t + 1))
    return []


def prim(s):
    """sample-level series -> patient-level, primary tumour (-01) only."""
    s = s[s.index.str[13:15] == '01']; s.index = s.index.str[:12]; return s[~s.index.duplicated()]


def summarise(name, s, keep, cancer_of, cancer):
    s = s.dropna().astype(str); s = s[~s.str.contains(r'^\[|^NA$|^nan$|Not Available|Unknown|Discrepancy|^$', case=False, regex=True)]
    pts = set(cancer_of.index[cancer_of == cancer]); s = s[s.index.isin(pts)]; lab0 = len(s); s3 = s[s.index.isin(keep)]
    vc = s3.value_counts().to_dict(); return {'task': name, 'labelled': lab0, 'n_all3': len(s3), 'coverage': round(len(s3) / max(lab0, 1), 3), 'classes': vc}


def main():
    cancer_of, keep = have3(); rows = []
    cdr = pd.read_csv(D / 'Survival_SupplementalTable_S1_20171025_xena_sp', sep='\t'); cdr = cdr[~cdr._PATIENT.duplicated()].set_index('_PATIENT')
    for c in ['BRCA', 'UCEC', 'KIRC', 'KIRP', 'STAD', 'HNSC', 'BLCA', 'COAD', 'READ', 'LGG', 'PRAD', 'ESCA', 'CESC', 'LUAD', 'TGCT']:
        for col in ['histological_type', 'histological_grade']: rows.append(summarise(f'{c}:{col}', cdr[col], keep, cancer_of, c))
    sub = pd.read_csv(D / 'TCGASubtype.20170308.tsv.gz', sep='\t').set_index('sampleID')
    for c in ['BRCA', 'UCEC', 'KIRC', 'KIRP', 'STAD', 'HNSC', 'BLCA', 'COAD', 'READ', 'LGG', 'PRAD', 'ESCA']:
        for col in [x for x in sub.columns if x.startswith('Subtype_')]: rows.append(summarise(f'{c}:{col}', prim(sub[col].copy()), keep, cancer_of, c))
    # GISTIC discrete copy number (PanCanAtlas): -2 deep deletion, 2 high-level amplification
    genes = {'ERBB2': 2064, 'CCND1': 595, 'EGFR': 1956, 'MYC': 4609, 'CDKN2A': 1029, 'PTEN': 5728, 'MDM2': 4193, 'CDK4': 1019, 'FGFR1': 2260, 'MET': 4233, 'KRAS': 3845, 'E2F3': 1871, 'SOX2': 6657, 'RB1': 5925}
    studies = {'BRCA': 'brca', 'STAD': 'stad', 'HNSC': 'hnsc', 'BLCA': 'blca', 'PRAD': 'prad', 'UCEC': 'ucec', 'LGG': 'lgg', 'COAD': 'coadread', 'READ': 'coadread',
               'ESCA': 'esca', 'LIHC': 'lihc', 'KIRC': 'kirc', 'KIRP': 'kirp', 'CESC': 'cesc', 'THCA': 'thca', 'SARC': 'sarc', 'PAAD': 'paad'}
    inv = {g: k for k, g in genes.items()}; cna = {}
    for st in sorted(set(studies.values())):
        sid = f'{st}_tcga_pan_can_atlas_2018'
        r = post(f'/molecular-profiles/{sid}_gistic/discrete-copy-number/fetch?discreteCopyNumberEventType=ALL&projection=SUMMARY', {'sampleListId': f'{sid}_cna', 'entrezGeneIds': list(genes.values())})
        if not r: r = post(f'/molecular-profiles/{sid}_gistic/discrete-copy-number/fetch?discreteCopyNumberEventType=ALL&projection=SUMMARY', {'sampleListId': f'{sid}_all', 'entrezGeneIds': list(genes.values())})
        df = pd.DataFrame(r); print(st, 'cna rows', len(df), flush=True)
        if len(df): cna[st] = df.pivot_table(index='sampleId', columns='entrezGeneId', values='alteration', aggfunc='first').rename(columns=inv)
    for c, st in studies.items():
        if st not in cna: continue
        M = prim(cna[st].copy())
        for g in M.columns:
            v = M[g]; rows.append(summarise(f'{c}:amp_{g}', v.map(lambda x: 'amp' if x == 2 else 'not'), keep, cancer_of, c))
            rows.append(summarise(f'{c}:deepdel_{g}', v.map(lambda x: 'deepdel' if x == -2 else 'not'), keep, cancer_of, c))
    # clinical attributes of PanCanAtlas and legacy studies: subtype, MSI scores
    for st, cs in [('brca', ['BRCA']), ('stad', ['STAD']), ('hnsc', ['HNSC']), ('lgg', ['LGG']), ('ucec', ['UCEC']), ('coadread', ['COAD', 'READ']), ('esca', ['ESCA']), ('kirc', ['KIRC']),
                   ('kirp', ['KIRP']), ('blca', ['BLCA']), ('prad', ['PRAD']), ('lihc', ['LIHC']), ('cesc', ['CESC']), ('thca', ['THCA']), ('sarc', ['SARC']), ('paad', ['PAAD'])]:
        sid = f'{st}_tcga_pan_can_atlas_2018'
        for typ, idcol in [('PATIENT', 'patientId'), ('SAMPLE', 'sampleId')]:
            d = pd.DataFrame(get(f'/studies/{sid}/clinical-data?clinicalDataType={typ}&projection=SUMMARY&pageSize=10000000'))
            if not len(d): continue
            for att in ['SUBTYPE', 'MSI_SCORE_MANTIS', 'MSI_SENSOR_SCORE', 'GRADE', 'TUMOR_TYPE', 'REASON_GLEASON', 'ANEUPLOIDY_SCORE']:
                x = d[d.clinicalAttributeId == att]
                if not len(x): continue
                s = x.set_index(idcol).value
                if typ == 'SAMPLE': s = prim(s.copy())
                if att.startswith('MSI'):
                    s = pd.to_numeric(s, errors='coerce'); thr = 0.4 if 'MANTIS' in att else 10; s = s.map(lambda v: np.nan if pd.isna(v) else ('MSI-H' if v > thr else 'MSS'))
                for c in cs: rows.append(summarise(f'{c}:{st}_pancan:{att}', s, keep, cancer_of, c))
    # legacy TCGA marker-paper studies with published labels
    for sid, atts, cs in [('stad_tcga_pub', ['LAUREN_CLASS', 'MOLECULAR_SUBTYPE', 'EBV_PRESENT'], ['STAD']), ('coadread_tcga_pub', ['METHYLATION_SUBTYPE', 'MSI_STATUS', 'HYPERMUTATED', 'CIMP_STATUS'], ['COAD', 'READ']),
                          ('thca_tcga_pub', ['DRIVER_MUTATION', 'BRAFV600E_RAS', 'RET_FUSION', 'FUSION', 'DIFFERENTIATION_SCORE'], ['THCA']),
                          ('prad_tcga_pub', ['GLEASON_SCORE', 'SUBTYPE', 'ETS_FUSION', 'PTEN_STATUS'], ['PRAD']), ('ucec_tcga_pub', ['HISTOLOGY', 'GRADE', 'MSI_STATUS'], ['UCEC']),
                          ('hnsc_tcga_pub', ['HPV_STATUS', 'HPV_STATUS_ISH'], ['HNSC']), ('lgg_tcga_pub', ['IDH_1P19Q_SUBTYPE', 'MGMT_PROMOTER_STATUS', 'TERT_PROMOTER_STATUS', 'ATRX_STATUS'], ['LGG']),
                          ('kirc_tcga_pub', ['GRADE'], ['KIRC']), ('blca_tcga_pub_2017', ['HISTOLOGICAL_SUBTYPE', 'MRNA_CLUSTER', 'GRADE'], ['BLCA']), ('brca_tcga_pub2015', ['ER_STATUS_BY_IHC', 'HER2_FISH_STATUS', 'IHC_HER2', 'HISTOLOGICAL_DIAGNOSIS'], ['BRCA'])]:
        found = []
        for typ, idcol in [('PATIENT', 'patientId'), ('SAMPLE', 'sampleId')]:
            d = pd.DataFrame(get(f'/studies/{sid}/clinical-data?clinicalDataType={typ}&projection=SUMMARY&pageSize=10000000'))
            if not len(d): continue
            found.append(sorted(d.clinicalAttributeId.unique().tolist()))
            for att in atts:
                x = d[d.clinicalAttributeId == att]
                if not len(x): continue
                s = x.set_index(idcol).value
                if typ == 'SAMPLE': s = prim(s.copy())
                for c in cs: rows.append(summarise(f'{c}:{sid}:{att}', s, keep, cancer_of, c))
        rows.append({'task': f'ATTRIBUTES {sid}', 'attributes': found})
    # structural variants (fusions), PanCanAtlas
    for st, gl in [('thca', {'RET': 5979, 'NTRK3': 4916, 'BRAF': 673}), ('prad', {'ERG': 2078}), ('brca', {'ERBB2': 2064})]:
        sid = f'{st}_tcga_pan_can_atlas_2018'; r = post('/structural-variant/fetch', {'molecularProfileIds': [f'{sid}_structural_variants'], 'entrezGeneIds': list(gl.values())})
        rows.append({'task': f'SV {sid}', 'n_records': len(r), 'genes': pd.DataFrame(r)['site1HugoSymbol'].value_counts().head(10).to_dict() if len(r) else {}})
    (OUT / 'label_check.json').write_text(json.dumps(rows, indent=1, default=str))
    for r in rows:
        if 'n_all3' in r and r['n_all3'] >= 100: print(r['task'], r['n_all3'], r['coverage'], dict(list(r['classes'].items())[:8]), flush=True)
        elif 'n_all3' not in r: print(r, flush=True)


if __name__ == '__main__':
    main()
