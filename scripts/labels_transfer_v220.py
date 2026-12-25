#!/usr/bin/env python3
"""v220 step 1: label-only build (docs/PREREG_v220_transfer.md 2.4). Uses only public metadata and label tables: GDC API (case lists,
tumour grade, MSI status of WXS files, file manifests), cBioPortal API (copy number calls, Dou subtype, MSI, histology), GEO series matrix
HEADERS, the ACRG supplement sheet, CGGA clinical files. No omic value is read. Writes OUT/labels/<task>.tsv, OUT/manifest/<cohort>.tsv,
OUT/labels/counts_v220.json and OUT/labels/SHA256SUMS. Prints counts only.
Usage: python3 labels_transfer_v220.py OUT_DIR [ACRG_XLSX]"""
import sys, json, gzip, io, hashlib, collections, urllib.request, urllib.parse, re, csv, zipfile, os, time
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); import tasks_v220 as TK

OUT = Path(sys.argv[1]); LAB = OUT / 'labels'; MAN = OUT / 'manifest'; LAB.mkdir(parents=True, exist_ok=True); MAN.mkdir(parents=True, exist_ok=True)
G = 'https://api.gdc.cancer.gov'; CB = 'https://www.cbioportal.org/api'


def jget(u, tries=4):
    for i in range(tries):
        try: return json.load(urllib.request.urlopen(u, timeout=120))
        except Exception as e:
            if i == tries - 1: raise
            time.sleep(3 * (i + 1))


def jpost(u, body, tries=4):
    for i in range(tries):
        try:
            r = urllib.request.Request(u, data=json.dumps(body).encode(), headers={'Content-Type': 'application/json'})
            return json.load(urllib.request.urlopen(r, timeout=300))
        except Exception as e:
            if i == tries - 1: raise
            time.sleep(3 * (i + 1))


def F(*c):
    return {'op': 'and', 'content': [{'op': 'in' if isinstance(v, list) else '=', 'content': {'field': k, 'value': v}} for k, v in c]}


def gdc_all(ep, filters, fields, size=2000):
    out, frm = [], 0
    while True:
        h = jpost(G + ep, {'filters': filters, 'fields': fields, 'size': size, 'from': frm})['data']
        out += h['hits']; frm += size
        if frm >= h['pagination']['total']: return out


# ---------------- GDC cases and manifests (CPTAC-3) ----------------
HN_SITES = ['larynx', 'other and unspecified parts of tongue', 'floor of mouth', 'other and ill-defined sites in lip, oral cavity and pharynx', 'lip', 'oropharynx',
            'gum', 'other and ill-defined sites', 'other and unspecified parts of mouth', 'base of tongue', 'tonsil']
cases = gdc_all('/cases', F(('project.project_id', 'CPTAC-3')), 'submitter_id,primary_site,disease_type,diagnoses.tumor_grade,diagnoses.primary_diagnosis')
cohort_of = {}
for c in cases:
    ps, dt = (c.get('primary_site') or '').lower(), (c.get('disease_type') or '').lower()
    if ps == 'uterus, nos': k = 'cptac3_ucec'
    elif ps == 'stomach': k = 'cptac3_stad'
    elif ps == 'pancreas': k = 'cptac3_paad'
    elif ps in HN_SITES and dt == 'squamous cell neoplasms': k = 'cptac3_hnsc'
    else: continue
    cohort_of[c['submitter_id']] = k
grade = {}
for c in cases:
    d = c.get('diagnoses') or []
    if c['submitter_id'] in cohort_of and d: grade[c['submitter_id']] = d[0].get('tumor_grade')
print('cases per cohort', collections.Counter(cohort_of.values()), flush=True)

FILEF = 'file_id,file_name,file_size,md5sum,platform,data_type,analysis.workflow_type,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type,cases.samples.tissue_type,cases.samples.portions.analytes.aliquots.submitter_id'
OMIC = {'mrna': ('Gene Expression Quantification', 'STAR - Counts'), 'meth': ('Methylation Beta Value', 'SeSAMe Methylation Beta Estimation'),
        'mirna': ('Isoform Expression Quantification', 'BCGSC miRNA Profiling')}


def file_table(project, omics, tumor_types=('Primary Tumor',)):
    """-> {patient: {sample: {omic: [(aliquot, fileinfo)]}}} for tumour samples."""
    res = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(list)))
    for om in omics:
        dt, wf = OMIC[om]
        fl = gdc_all('/files', F(('cases.project.project_id', project), ('data_type', dt), ('access', 'open'), ('analysis.workflow_type', wf)), FILEF, 2000)
        for f in fl:
            c = f['cases'][0]; pid = c['submitter_id']
            for s in c.get('samples', []):
                if s.get('sample_type') not in tumor_types: continue
                al = sorted(a['submitter_id'] for p in s.get('portions', []) for an in p.get('analytes', []) for a in an.get('aliquots', []))
                info = {'file_id': f['file_id'], 'file_name': f['file_name'], 'size': f['file_size'], 'md5': f['md5sum'], 'platform': f.get('platform', '')}
                res[pid][s['submitter_id']][om].append((al[0] if al else '', info))
    return res


def choose(tab, pids, omics):
    """Rule 2.4.1: first sample (sorted id) that has every omic; per omic the first file by sorted aliquot id."""
    rows = []
    for pid in sorted(pids):
        for sid in sorted(tab.get(pid, {})):
            if all(tab[pid][sid].get(o) for o in omics):
                for o in omics:
                    al, info = sorted(tab[pid][sid][o], key=lambda x: (x[0], x[1]['file_id']))[0]
                    rows.append({'patient': pid, 'sample': sid, 'omic': o, 'aliquot': al, **info})
                break
    return pd.DataFrame(rows)


tab3 = file_table('CPTAC-3', ['mrna', 'meth', 'mirna'])
manifest = {}
for k in ['cptac3_ucec', 'cptac3_stad', 'cptac3_hnsc', 'cptac3_paad']:
    pids = [p for p, c in cohort_of.items() if c == k]
    m = choose(tab3, pids, ['mrna', 'meth', 'mirna']); manifest[k] = m
    m.to_csv(MAN / f'{k}.tsv', sep='\t', index=False); print(k, 'cases', len(pids), 'with all three omics', m.patient.nunique(), 'bytes', int(m['size'].sum()), 'meth platforms', dict(collections.Counter(m[m.omic == 'meth'].platform)), flush=True)

# MSI from WXS files
wxs = gdc_all('/files', F(('cases.project.project_id', 'CPTAC-3'), ('experimental_strategy', 'WXS'), ('data_type', 'Aligned Reads')),
              'msi_status,cases.submitter_id,cases.samples.tissue_type,cases.samples.sample_type', 2000)
msi_files = collections.defaultdict(list)
for f in wxs:
    c = f['cases'][0]
    if any(s.get('tissue_type') == 'Tumor' for s in c.get('samples', [])) and f.get('msi_status'): msi_files[c['submitter_id']].append(f['msi_status'])
gdc_msi = {}
for p, v in msi_files.items():
    s = set(v)
    if s == {'MSI'}: gdc_msi[p] = 'MSI'
    elif s == {'MSS'}: gdc_msi[p] = 'MSS'
print('GDC MSI values', collections.Counter(x for v in msi_files.values() for x in v), flush=True)


# ---------------- cBioPortal ----------------
def cb_clin(study, level, attr):
    d = jget(f'{CB}/studies/{study}/clinical-data?clinicalDataType={level}&projection=SUMMARY&pageSize=100000')
    return {r['patientId'] if level == 'PATIENT' else r['sampleId']: r['value'] for r in d if r['clinicalAttributeId'] == attr}


def cb_samples(listid): return jget(f'{CB}/sample-lists/{listid}/sample-ids')


def cb_cna(study, genes):
    ids = cb_samples(f'{study}_cna'); out = {}
    for g, eid in genes.items():
        d = jpost(f'{CB}/molecular-profiles/{study}_cna/molecular-data/fetch', {'sampleListId': f'{study}_cna', 'entrezGeneIds': [eid]})
        out[g] = {r['sampleId']: r['value'] for r in d}
    pat = {s: s.rsplit('-', 1)[0] if re.search(r'-\d\d$', s) else s for s in ids}
    return ids, out, pat


raw = {}   # task -> DataFrame(patient, sample, label)  (before rules 5, 6)
dou = cb_clin('ucec_cptac_2020', 'SAMPLE', 'GENOMICS_SUBTYPE')
print('Dou subtype', collections.Counter(dou.values()))
# Dou sample ids are patient ids (C3L-xxxxx)
raw['x_ucec_sub'] = {p: v for p, v in dou.items()}
raw['x_stad_msi'] = {p: v for p, v in gdc_msi.items() if cohort_of.get(p) == 'cptac3_stad'}
raw['s5_ucec_msi'] = {p: v for p, v in gdc_msi.items() if cohort_of.get(p) == 'cptac3_ucec'}
agree = [(dou[p], gdc_msi[p]) for p in dou if p in gdc_msi]
print('Dou vs GDC MSI (label to label)', collections.Counter(agree), flush=True)
for t, k in [('x_ucec_grade', 'cptac3_ucec'), ('x_stad_grade', 'cptac3_stad'), ('x_hnsc_grade', 'cptac3_hnsc'), ('x_paad_grade', 'cptac3_paad')]:
    raw[t] = {p: grade.get(p) for p in manifest[k].patient.unique() if grade.get(p) in ('G1', 'G2', 'G3')}
    # grade is read for the whole cohort, then restricted to patients with all three omics below
hn_ids, hn_cna, hn_pat = cb_cna('ohnca_cptac_gdc', {'CDKN2A': 1029, 'SOX2': 6657, 'CCND1': 595})
pa_ids, pa_cna, pa_pat = cb_cna('pancreas_cptac_gdc', {'CDKN2A': 1029})
def cna_labels(cna, pat, gene, kind):
    out = {}
    for s in sorted(cna[gene]):
        v = cna[gene][s]; out.setdefault(pat[s], 'del' if (kind == 'del' and v == -2) else ('amp' if (kind == 'amp' and v == 2) else 'not'))
    # patients in the _cna list without a call stay out (rule 4)
    return out
raw['x_hnsc_cdkn2a'] = cna_labels(hn_cna, hn_pat, 'CDKN2A', 'del'); raw['x_hnsc_sox2'] = cna_labels(hn_cna, hn_pat, 'SOX2', 'amp'); raw['x_hnsc_ccnd1'] = cna_labels(hn_cna, hn_pat, 'CCND1', 'amp')
raw['x_paad_cdkn2a'] = cna_labels(pa_cna, pa_pat, 'CDKN2A', 'del')
prof = {s: jget(f'{CB}/molecular-profiles/{s}_cna') for s in ('ohnca_cptac_gdc', 'pancreas_cptac_gdc')}
(LAB / 'cna_profile_text_v220.json').write_text(json.dumps({k: {'name': v.get('name'), 'description': v.get('description')} for k, v in prof.items()}, indent=1))

# ---------------- T1 labels ----------------
col = {}   # cohort -> list of ids that must exist outside (T1 sample universe)
# CPTAC-2 colon
c2_ids = set(cb_samples('coad_cptac_2019_rna_seq_mrna')); msi2 = cb_clin('coad_cptac_2019', 'SAMPLE', 'MSI_STATUS')
raw['y_coad_cptac2'] = {p: ('MSI' if v == 'MSI-H' else 'MSS') for p, v in msi2.items() if p in c2_ids and v in ('MSI-H', 'MSS')}
tab2 = file_table('CPTAC-2', ['mrna'], tumor_types=('Primary Tumor', 'Tumor'))
if not tab2:   # sample_type naming differs: take any tumour tissue
    pass
m2 = choose(tab2, sorted(set(raw['y_coad_cptac2'])), ['mrna']); manifest['cptac2_colon'] = m2; m2.to_csv(MAN / 'cptac2_colon.tsv', sep='\t', index=False)
print('cptac2 colon labelled', len(raw['y_coad_cptac2']), 'with GDC mRNA', m2.patient.nunique(), flush=True)

def geo_header(acc):
    d = acc[:-3] + 'nnn'; u = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{d}/{acc}/matrix/{acc}_series_matrix.txt.gz'
    rows = []
    with gzip.GzipFile(fileobj=urllib.request.urlopen(u, timeout=300)) as f:
        for ln in io.TextIOWrapper(f, encoding='utf-8', errors='replace'):
            if ln.startswith('!series_matrix_table_begin'): break
            if ln.startswith('!Sample_'): rows.append(next(csv.reader([ln.rstrip('\n')], delimiter='\t')))
    return rows

h = geo_header('GSE39582'); gsm = [r for r in h if r[0] == '!Sample_geo_accession'][0][1:]; src = [r for r in h if r[0] == '!Sample_source_name_ch1'][0][1:]
ch = collections.defaultdict(list)
for r in h:
    if r[0] == '!Sample_characteristics_ch1':
        k = r[1].split(':')[0].strip() if len(r) > 1 else ''
        ch[k] = [x.split(':', 1)[1].strip() if ':' in x else '' for x in r[1:]]
d39 = {}
for i, g in enumerate(gsm):
    if 'denocarcinoma' not in src[i]: continue
    mmr, cin = ch['mmr.status'][i], ch['cin.status'][i]
    if mmr == 'dMMR': d39[g] = 'MSI'
    elif mmr == 'pMMR' and cin == '+': d39[g] = 'CIN'
    elif mmr == 'pMMR' and cin == '-': d39[g] = 'GS'
raw['y_coad_cit'] = d39
print('GSE39582 tumours', sum('denocarcinoma' in s for s in src), flush=True)

xl = sys.argv[2] if len(sys.argv) > 2 else None
if xl is None:
    p = OUT / 'acrg_MOESM30.xlsx'
    if not p.exists(): p.write_bytes(urllib.request.urlopen('https://static-content.springer.com/esm/art%3A10.1038%2Fnm.3850/MediaObjects/41591_2015_BFnm3850_MOESM30_ESM.xlsx', timeout=120).read())
    xl = str(p)
h = geo_header('GSE62254'); gsm = [r for r in h if r[0] == '!Sample_geo_accession'][0][1:]
pat_of = {}
for r in h:
    if r[0] == '!Sample_characteristics_ch1' and r[1].strip('"').startswith('patient:'):
        for g, x in zip(gsm, r[1:]): pat_of[int(x.split(':')[1])] = g
a1 = pd.read_excel(xl, 'Figure 1a', header=0); b1 = pd.read_excel(xl, 'Figure 1b top', header=0)
raw['y_stad_lauren_acrg'] = {pat_of[int(r['sample'])]: {1: 'Intestinal', 2: 'Diffuse'}.get(r['Lauren histology']) for _, r in a1.iterrows() if int(r['sample']) in pat_of and r['Lauren histology'] in (1, 2)}
raw['y_stad_grade_acrg'] = {pat_of[int(r['sample'])]: ('G2' if r['Differentiation'] == 2 else 'G3') for _, r in a1.iterrows() if int(r['sample']) in pat_of and r['Differentiation'] in (0, 1, 2)}
raw['y_stad_acrg'] = {pat_of[int(r['sample'])]: ('MSI' if r['MSI-h assay status'] == 1 else ('EBV' if r['EBV'] == 1 else 'other')) for _, r in b1.iterrows() if int(r['sample']) in pat_of}

mb_ids = set(cb_samples('brca_metabric_mrna')); det = cb_clin('brca_metabric', 'SAMPLE', 'CANCER_TYPE_DETAILED')
raw['y_brca_lob_metabric'] = {s: {'Breast Invasive Ductal Carcinoma': 'Infiltrating Ductal Carcinoma', 'Breast Invasive Lobular Carcinoma': 'Infiltrating Lobular Carcinoma'}[v]
                              for s, v in det.items() if s in mb_ids and v in ('Breast Invasive Ductal Carcinoma', 'Breast Invasive Lobular Carcinoma')}

cg = {}
for n in (693, 325):
    u = f'http://www.cgga.org.cn/download?file=download/20200506/CGGA.mRNAseq_{n}_clinical.20200506.txt.zip&type=mRNAseq_{n}_clinical&time=20200506'
    z = zipfile.ZipFile(io.BytesIO(urllib.request.urlopen(u, timeout=120).read())); nm = [x for x in z.namelist() if x.endswith('.txt') and '__MACOSX' not in x][0]
    rows = list(csv.DictReader(io.StringIO(z.read(nm).decode().replace('\r', '\n')), delimiter='\t'))
    for r in rows:
        if r.get('CGGA_ID') and r['PRS_type'] == 'Primary' and r['Grade'] in ('WHO II', 'WHO III'): cg.setdefault(r['CGGA_ID'], dict(r, source=n))
raw['y_lgg_cgga_grade'] = {k: {'WHO II': 'G2', 'WHO III': 'G3'}[r['Grade']] for k, r in cg.items()}
raw['y_lgg_idh_cgga'] = {k: {'Mutant': 'Mutant', 'Wildtype': 'WT'}[r['IDH_mutation_status']] for k, r in cg.items() if r['IDH_mutation_status'] in ('Mutant', 'Wildtype')}
raw['y_lgg_codel_cgga'] = {k: {'Codel': 'codel', 'Non-codel': 'noncodel'}[r['1p19q_codeletion_status']] for k, r in cg.items() if r['1p19q_codeletion_status'] in ('Codel', 'Non-codel')}
pd.DataFrame([{'cgga_id': k, 'source': r['source']} for k, r in cg.items()]).to_csv(MAN / 'cgga_ids.tsv', sep='\t', index=False)

# ---------------- rules 4 to 6, counts, files ----------------
counts = {}; ok = {}
T3COH = {t: v['cohort'] for t, v in TK.T.items()}
def universe(task):
    if task == 's5_ucec_msi': return set(manifest['cptac3_ucec'].patient)
    coh = TK.T[task]['cohort']
    return set(manifest[coh].patient) if coh in manifest and coh.startswith('cptac3') else None
for task, lab in raw.items():
    spec = TK.T.get(task); u = universe(task); n0 = len(lab)
    if u is not None: lab = {p: v for p, v in lab.items() if p in u}
    nuni = len(lab)
    acc = spec['lab'] if spec else {'MSI': 'MSI', 'MSS': 'MSS'}
    before = collections.Counter(lab.values()); lab = {p: acc[v] for p, v in lab.items() if v in acc}      # rule 5
    mid = collections.Counter(lab.values()); small = [c for c, n in mid.items() if n < 10]                      # rule 6
    lab = {p: v for p, v in lab.items() if v not in small}; fin = collections.Counter(lab.values())
    status = 'ok' if len(fin) >= 2 and len(lab) >= 60 else 'DROPPED (rule 2.4.6)'
    counts[task] = {'raw_labelled': n0, 'in_universe': nuni, 'before_rule5': dict(before), 'after_rule5': dict(mid), 'dropped_small': small, 'final': dict(fin), 'n': len(lab), 'status': status}
    pd.DataFrame(sorted(lab.items()), columns=['patient', 'label']).to_csv(LAB / f'{task}.tsv', sep='\t', index=False)
    print(f'{task:22s} {status:22s} n={len(lab):4d} {dict(fin)} dropped {small}', flush=True)
counts['_gdc_msi_vs_dou'] = {f'{a}|{b}': n for (a, b), n in collections.Counter(agree).items()}
counts['_manifest'] = {k: {'patients': int(m.patient.nunique()), 'bytes': int(m['size'].sum()) if len(m) else 0} for k, m in manifest.items()}
(LAB / 'counts_v220.json').write_text(json.dumps(counts, indent=1))
(LAB / 'SHA256SUMS').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  labels/{p.name}\n' for p in sorted(LAB.glob('*')) if p.name != 'SHA256SUMS'))
print('wrote', LAB, flush=True)
