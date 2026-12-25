#!/usr/bin/env python3
"""v214: build the 15 tier-1 mechanism-panel tasks (docs/PLAN_v214_biology_routing.md, section 2.3 and 3.1). Copy of the build_fresh_v208.py pattern.
Labels come only from the public tables named in the plan. Only labels and feature counts are printed; no model is run.
Step 1 (must pass, else stop): rebuild prad and hnsc and compare with the stored npz. Step 2: labels -> data/mech_v214/labels.csv.
Step 3: per task, intersect with the three omics, drop classes < 25, require n >= 150, k >= 2, coverage >= 0.90, write sets/m_*.npz and the fold file."""
import json, sys, datetime
import numpy as np, pandas as pd
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'scripts'))
import check_labels_v214 as C
import build_fresh_v208 as B
import bench_data_v193 as BD
ROOT = BD.ROOT; SETS = B.SETS; RAW = ROOT / 'data/raw/mech_v214'; OUT = ROOT / 'data/mech_v214'; XD = ROOT / 'data/raw/bench_v192/xena'
RAW.mkdir(parents=True, exist_ok=True); OUT.mkdir(parents=True, exist_ok=True); TODAY = datetime.date.today().isoformat()
MINCLS, MINN, MINCOV = 25, 150, 0.90
# name: (cancer, cache study, class, label source description)
TASKS = {'m_hnsc_ccnd1': ('HNSC', 'hnsc'), 'm_blca_cdkn2a': ('BLCA', 'blca'), 'm_prad_pten': ('PRAD', 'prad'), 'm_lihc_myc': ('LIHC', 'lihc'), 'm_lgg_tert': ('LGG', 'lgg'),
         'm_lgg_idh': ('LGG', 'lgg'), 'm_pcpg_meth': ('PCPG', 'pcpg'), 'm_thca_meth': ('THCA', 'thca'), 'm_lihc_meth': ('LIHC', 'lihc'), 'm_hnsc_meth': ('HNSC', 'hnsc'),
         'm_blca_pap': ('BLCA', 'blca'), 'm_prad_gleason': ('PRAD', 'prad'), 'm_kirp_type': ('KIRP', 'kirp'), 'm_hnsc_grade': ('HNSC', 'hnsc'), 'm_thca_mrna': ('THCA', 'thca')}


def gistic():
    genes = {'CCND1': 595, 'CDKN2A': 1029, 'PTEN': 5728, 'MYC': 4609}; inv = {g: k for k, g in genes.items()}; out = {}
    for st in ['hnsc', 'blca', 'prad', 'lihc']:
        sid = f'{st}_tcga_pan_can_atlas_2018'; url = f'/molecular-profiles/{sid}_gistic/discrete-copy-number/fetch?discreteCopyNumberEventType=ALL&projection=SUMMARY'
        r = C.post(url, {'sampleListId': f'{sid}_cna', 'entrezGeneIds': list(genes.values())}) or C.post(url, {'sampleListId': f'{sid}_all', 'entrezGeneIds': list(genes.values())})
        df = pd.DataFrame(r); df.to_csv(RAW / f'gistic_{st}_{TODAY}.csv', index=False); print(st, 'gistic rows', len(df), flush=True)
        out[st] = C.prim(df.pivot_table(index='sampleId', columns='entrezGeneId', values='alteration', aggfunc='first').rename(columns=inv).copy())
    return out


def clin(sid, att, typ):
    d = pd.DataFrame(C.get(f'/studies/{sid}/clinical-data?clinicalDataType={typ}&projection=SUMMARY&pageSize=10000000')); d.to_csv(RAW / f'clinical_{sid}_{typ}_{TODAY}.csv', index=False)
    x = d[d.clinicalAttributeId == att] if len(d) else d
    if not len(x) and typ == 'PATIENT': return clin(sid, att, 'SAMPLE')   # v214 build fix: kirp_tcga TUMOR_TYPE is a sample-level field
    s = x.set_index('patientId' if typ == 'PATIENT' else 'sampleId').value
    return s if typ == 'PATIENT' else C.prim(s.copy())


def make_labels():
    G = gistic(); L = {}; src = {}
    L['m_hnsc_ccnd1'] = G['hnsc']['CCND1'].map(lambda x: 'amp' if x == 2 else 'not'); src['m_hnsc_ccnd1'] = ('cBioPortal hnsc_tcga_pan_can_atlas_2018_gistic', 'CCND1')
    L['m_blca_cdkn2a'] = G['blca']['CDKN2A'].map(lambda x: 'del' if x == -2 else 'not'); src['m_blca_cdkn2a'] = ('cBioPortal blca_tcga_pan_can_atlas_2018_gistic', 'CDKN2A')
    L['m_prad_pten'] = G['prad']['PTEN'].map(lambda x: 'del' if x == -2 else 'not'); src['m_prad_pten'] = ('cBioPortal prad_tcga_pan_can_atlas_2018_gistic', 'PTEN')
    L['m_lihc_myc'] = G['lihc']['MYC'].map(lambda x: 'amp' if x == 2 else 'not'); src['m_lihc_myc'] = ('cBioPortal lihc_tcga_pan_can_atlas_2018_gistic', 'MYC')
    g = pd.read_csv(ROOT / 'data/raw/bioval_v213/gbmlgg_sample.txt', sep='\t', comment='#').set_index('PATIENT_ID'); g = g[~g.index.duplicated()]
    L['m_lgg_tert'] = g.TERT_PROMOTER_STATUS.dropna(); src['m_lgg_tert'] = ('Ceccarelli 2016 table gbmlgg_sample.txt', 'TERT_PROMOTER_STATUS')
    L['m_lgg_idh'] = g.IDH_STATUS.dropna(); src['m_lgg_idh'] = ('Ceccarelli 2016 table gbmlgg_sample.txt', 'IDH_STATUS')
    bank = pd.read_csv(ROOT / 'data/taskbank_v199/labels.csv')
    for n, t in [('m_pcpg_meth', 'PCPG:Subtype_DNAmeth'), ('m_thca_meth', 'THCA:Subtype_DNAmeth'), ('m_lihc_meth', 'LIHC:Subtype_DNAmeth'), ('m_thca_mrna', 'THCA:Subtype_mRNA')]:
        L[n] = bank[bank.task == t].set_index('patient').label.astype(str); src[n] = ('TCGASubtype via task bank v199', t)
    sub = pd.read_csv(XD / 'TCGASubtype.20170308.tsv.gz', sep='\t').set_index('sampleID'); L['m_hnsc_meth'] = C.prim(sub['Subtype_DNAmeth'].copy()); src['m_hnsc_meth'] = ('TCGASubtype Xena copy', 'Subtype_DNAmeth')
    cdr = pd.read_csv(XD / 'Survival_SupplementalTable_S1_20171025_xena_sp', sep='\t'); cdr = cdr[~cdr._PATIENT.duplicated()].set_index('_PATIENT')
    L['m_hnsc_grade'] = cdr['histological_grade'].astype(str).where(cdr['histological_grade'].notna()); src['m_hnsc_grade'] = ('TCGA CDR table Xena copy', 'histological_grade')
    L['m_blca_pap'] = clin('blca_tcga', 'HISTOLOGICAL_SUBTYPE', 'PATIENT'); src['m_blca_pap'] = ('cBioPortal blca_tcga', 'HISTOLOGICAL_SUBTYPE')
    gl = clin('prad_tcga', 'GLEASON_SCORE', 'PATIENT'); L['m_prad_gleason'] = pd.to_numeric(gl, errors='coerce').map(lambda v: np.nan if pd.isna(v) else ('GS6' if v == 6 else 'GS7' if v == 7 else 'GS8+' if v >= 8 else np.nan)); src['m_prad_gleason'] = ('cBioPortal prad_tcga', 'GLEASON_SCORE')
    L['m_kirp_type'] = clin('kirp_tcga', 'TUMOR_TYPE', 'PATIENT'); src['m_kirp_type'] = ('cBioPortal kirp_tcga', 'TUMOR_TYPE')
    rows = []
    for n, s in L.items():
        s = s.dropna().astype(str); s = s[~s.str.contains(r'^\[|^NA$|^nan$|Not Available|Unknown|Discrepancy|^$|^GX$|^Unclassified', case=False, regex=True)]
        if n == 'm_kirp_type': s = s[s.isin(['Type 1', 'Type 2'])]
        if n == 'm_blca_pap': s = s[s.isin(['Papillary', 'Non-Papillary'])]
        L[n] = s
        rows.append(pd.DataFrame({'task': n, 'patient': s.index, 'label': s.values, 'source': src[n][0], 'field': src[n][1], 'download_date': TODAY}))
    pd.concat(rows).to_csv(OUT / ('labels.csv' if len(sys.argv) < 2 else 'labels_rerun.csv'), index=False); return L


def main():
    rna, mir = B.omics(); print('omics loaded', rna.shape, mir.shape, flush=True)
    if not B.reproduce(rna, mir): print('REPRODUCTION CHECK FAILED: stop'); sys.exit(1)
    print('reproduction check passed', flush=True)
    cancer_of, _ = C.have3(); L = make_labels(); cache = {}; only = sys.argv[1:]
    cj = SETS / 'counts_mech_v214.json'; info = json.loads(cj.read_text()) if (only and cj.exists()) else {}
    for name, (cancer, study) in TASKS.items():
        if only and name not in only: continue
        s = L[name]; s = s[s.index.isin(set(cancer_of.index[cancer_of == cancer]))]; lab0 = len(s)
        if study not in cache: cache[study] = B.meth_from_cache(study)
        M = cache[study]; have = set(rna.index) & set(mir.index) & set(M.index); cov = sum(p in have for p in s.index) / max(lab0, 1)
        s = s[[p in have for p in s.index]]; vc = s.value_counts(); dropped = vc[vc < MINCLS].to_dict(); s = s[s.isin(vc[vc >= MINCLS].index)]
        ids = sorted(s.index); k = s.nunique()
        if cov < MINCOV or len(ids) < MINN or k < 2: print(f'  SKIP {name}: coverage {cov:.2f}, n {len(ids)}, k {k}', flush=True); info[name] = {'skipped': True, 'coverage': cov, 'n': len(ids), 'k': k}; continue
        b = B.blocks(ids, rna, mir, M); y = s.loc[ids].to_numpy().astype(str)
        np.savez_compressed(SETS / f'{name}.npz', ids=np.asarray(ids), y=y, **{f'{o}_X': v.to_numpy(np.float32) for o, v in b.items()}, **{f'{o}_cols': np.asarray(v.columns.astype(str)) for o, v in b.items()})
        BD.folds(name, y)
        info[name] = {'n': len(ids), 'k': int(k), 'classes': s.loc[ids].value_counts().to_dict(), 'dropped_classes_lt25': dropped, 'coverage_all3': round(cov, 3), 'features': {o: int(v.shape[1]) for o, v in b.items()}}
        print(name, json.dumps(info[name], default=int), flush=True)
    (SETS / 'counts_mech_v214.json').write_text(json.dumps(info, indent=2, default=int)); (ROOT / 'docs/mech_v214').mkdir(parents=True, exist_ok=True); (ROOT / 'docs/mech_v214/counts_mech_v214.json').write_text(json.dumps(info, indent=2, default=int))


if __name__ == '__main__':
    main()
