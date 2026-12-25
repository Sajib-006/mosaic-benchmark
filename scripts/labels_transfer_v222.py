#!/usr/bin/env python3
"""v222 analysis 4, step 3b (E52): outside label-only build (docs/PREREG_v222_standard.md 5.2). Public metadata only: GDC API (case lists, tumour grade, file manifests, masked
somatic mutation files of stomach, melanoma and AML), cBioPortal API (mutation and copy number calls). No omic value is read and no model exists. Writes
OUT/labels/<task>.tsv (patient, label; patients with all three omics only), OUT/manifest/<cohort>.tsv, OUT/labels/counts_v222.json and OUT/labels/SHA256SUMS. Prints counts only.
Cohorts that fail the TCGA complete-case rule (counts_tcga_v222.json) are skipped.
Usage: python3 labels_transfer_v222.py OUT_DIR COUNTS_TCGA_JSON"""
import sys, json, hashlib, collections, urllib.request, io, gzip, time, datetime
from pathlib import Path
import pandas as pd
sys.path.insert(0, str(Path(__file__).parent)); import tasks_v222 as TK

OUT = Path(sys.argv[1]); LAB = OUT / 'labels'; MAN = OUT / 'manifest'; RAWM = OUT / 'maf'; [d.mkdir(parents=True, exist_ok=True) for d in (LAB, MAN, RAWM)]
TC = json.loads(Path(sys.argv[2]).read_text())
G = 'https://api.gdc.cancer.gov'; CB = 'https://www.cbioportal.org/api'
NONSIL = {'Missense_Mutation', 'Nonsense_Mutation', 'Frame_Shift_Ins', 'Frame_Shift_Del', 'In_Frame_Ins', 'In_Frame_Del', 'Splice_Site', 'Translation_Start_Site', 'Nonstop_Mutation'}
MINCLS_OUT, MINN_OUT = 15, 60
HN_SITES = ['larynx', 'other and unspecified parts of tongue', 'floor of mouth', 'other and ill-defined sites in lip, oral cavity and pharynx', 'lip', 'oropharynx',
            'gum', 'other and ill-defined sites', 'other and unspecified parts of mouth', 'base of tongue', 'tonsil']


def jget(u, tries=4):
    for i in range(tries):
        try: return json.load(urllib.request.urlopen(u, timeout=180))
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


def F(*c): return {'op': 'and', 'content': [{'op': 'in' if isinstance(v, list) else '=', 'content': {'field': k, 'value': v}} for k, v in c]}


def gdc_all(ep, filters, fields, size=2000):
    out, frm = [], 0
    while True:
        h = jpost(G + ep, {'filters': filters, 'fields': fields, 'size': size, 'from': frm})['data']
        out += h['hits']; frm += size
        if frm >= h['pagination']['total']: return out


# ---------- cases and cohort assignment ----------
cases = gdc_all('/cases', F(('project.project_id', 'CPTAC-3')), 'submitter_id,primary_site,disease_type,diagnoses.tumor_grade,diagnoses.primary_diagnosis')
cohort_of, grade = {}, {}
for c in cases:
    ps, dt = (c.get('primary_site') or '').lower(), (c.get('disease_type') or '')
    d = (c.get('diagnoses') or [{}])[0]; pdx = d.get('primary_diagnosis')
    for k, sp in TK.COHORT.items():
        site_ok = (ps in HN_SITES) if sp['site'] == 'HN' else (ps == sp['site'].lower())
        if site_ok and (sp['dtype'] is None or dt == sp['dtype']) and (sp['dx'] is None or pdx in sp['dx']):
            cohort_of[c['submitter_id']] = k; grade[c['submitter_id']] = d.get('tumor_grade'); break
alive = [k for k in TK.COHORT if TC[k]['cohort_ok']]
print('cases per cohort', dict(collections.Counter(cohort_of.values())), '| alive after TCGA rule', alive, flush=True)

# ---------- manifests (rule A3: first sorted sample that has all three omics, per omic first file by sorted aliquot) ----------
FILEF = 'file_id,file_name,file_size,md5sum,platform,data_type,analysis.workflow_type,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type,cases.samples.portions.analytes.aliquots.submitter_id'
OMIC = {'mrna': ('Gene Expression Quantification', 'STAR - Counts'), 'meth': ('Methylation Beta Value', 'SeSAMe Methylation Beta Estimation'), 'mirna': ('Isoform Expression Quantification', 'BCGSC miRNA Profiling')}
res = collections.defaultdict(lambda: collections.defaultdict(lambda: collections.defaultdict(list)))
for om, (dt, wf) in OMIC.items():
    for f in gdc_all('/files', F(('cases.project.project_id', 'CPTAC-3'), ('data_type', dt), ('access', 'open'), ('analysis.workflow_type', wf)), FILEF, 2000):
        c = f['cases'][0]; pid = c['submitter_id']
        for s in c.get('samples', []):
            al = sorted(a['submitter_id'] for p in s.get('portions', []) for an in p.get('analytes', []) for a in an.get('aliquots', []))
            info = {'file_id': f['file_id'], 'file_name': f['file_name'], 'size': f['file_size'], 'md5': f['md5sum'], 'platform': f.get('platform', ''), 'stype': s.get('sample_type')}
            res[pid][s['submitter_id']][om].append((al[0] if al else '', info))
manifest = {}
for k in alive:
    st = TK.COHORT[k]['st']; rows = []
    for pid in sorted(p for p, c in cohort_of.items() if c == k):
        for sid in sorted(res.get(pid, {})):
            sm = res[pid][sid]
            if all(any(i['stype'] in st for _, i in sm.get(o, [])) for o in OMIC):
                for o in OMIC:
                    al, info = sorted([x for x in sm[o] if x[1]['stype'] in st], key=lambda x: (x[0], x[1]['file_id']))[0]
                    rows.append({'patient': pid, 'sample': sid, 'omic': o, 'aliquot': al, **{a: b for a, b in info.items() if a != 'stype'}})
                break
    m = pd.DataFrame(rows); manifest[k] = m; m.to_csv(MAN / f'{k}.tsv', sep='\t', index=False)
    print(k, 'cases', sum(1 for c in cohort_of.values() if c == k), 'with all three omics', m.patient.nunique(), 'bytes', int(m['size'].sum()), 'meth platforms', dict(collections.Counter(m[m.omic == 'meth'].platform)), flush=True)
msample = {k: dict(m[m.omic == 'mrna'][['patient', 'sample']].values) for k, m in manifest.items()}

# ---------- outside labels ----------
raw = {}   # task -> {patient: label}, before count rules


def pick(cands, want):
    return want if want in cands else sorted(cands)[0]


def cb_calls(k, sid, genes_mut, genes_cna):
    """-> {(kind, gene): {patient: label}} for manifest patients, label from the manifest sample if the study has it, else the first sorted sample."""
    smp = jget(f'{CB}/studies/{sid}/samples?pageSize=10000'); pat_of = {s['sampleId']: s['patientId'] for s in smp}
    out = {}; seq = jget(f'{CB}/sample-lists/{sid}_sequenced/sample-ids')
    seq_by = collections.defaultdict(list)
    for s in seq: seq_by[pat_of.get(s, s)].append(s)
    if genes_mut:
        ent = {g['hugoGeneSymbol']: g['entrezGeneId'] for g in jpost(f'{CB}/genes/fetch?geneIdType=HUGO_GENE_SYMBOL', list(genes_mut))}
        mu = jpost(f'{CB}/molecular-profiles/{sid}_mutations/mutations/fetch?projection=SUMMARY', {'sampleListId': f'{sid}_sequenced', 'entrezGeneIds': list(ent.values())})
        hit = collections.defaultdict(set); inv = {v: k_ for k_, v in ent.items()}
        for r in mu:
            if r['mutationType'] in NONSIL: hit[(inv[r['entrezGeneId']], r['sampleId'])].add(1)
        for g in genes_mut:
            d = {}
            for p in manifest[k].patient.unique():
                if p in seq_by: s = pick(seq_by[p], msample[k][p]); d[p] = 'mut' if (g, s) in hit else 'wt'
            out[('mut', g)] = d
    if genes_cna:
        cna_ids = jget(f'{CB}/sample-lists/{sid}_cna/sample-ids'); cb = collections.defaultdict(list)
        for s in cna_ids: cb[pat_of.get(s, s)].append(s)
        for g, kind in genes_cna:
            v = {r['sampleId']: r['value'] for r in jpost(f'{CB}/molecular-profiles/{sid}_cna/molecular-data/fetch', {'sampleListId': f'{sid}_cna', 'entrezGeneIds': [TK.ENTREZ[g]]})}
            d = {}
            for p in manifest[k].patient.unique():
                if p in cb:
                    s = pick([x for x in cb[p] if x in v] or cb[p], msample[k][p]); x = v.get(s)
                    if x is not None: d[p] = kind if x == (2 if kind == 'amp' else -2) else 'not'
            out[(kind, g)] = d
    return out


def maf_calls(k, genes):
    """GDC open masked somatic mutation files (aliquot ensemble, WXS). A patient without such a file has no mutation profile and is dropped."""
    pats = set(manifest[k].patient)
    fl = gdc_all('/files', F(('cases.project.project_id', 'CPTAC-3'), ('data_type', 'Masked Somatic Mutation'), ('access', 'open'), ('analysis.workflow_type', 'Aliquot Ensemble Somatic Variant Merging and Masking')),
                 'file_id,file_name,file_size,md5sum,cases.submitter_id,cases.samples.submitter_id,cases.samples.sample_type', 2000)
    by = collections.defaultdict(list)
    for f in fl:
        c = f['cases'][0]
        if c['submitter_id'] in pats:
            sm = sorted(s['submitter_id'] for s in c.get('samples', []) if s.get('sample_type') in TK.COHORT[k]['st'])
            if sm: by[c['submitter_id']].append((sm[0], f['file_id'], f['md5sum']))
    out = {('mut', g): {} for g in genes}
    for p, L in by.items():
        want = [x for x in L if x[0] == msample[k][p]] or sorted(L); sid, fid, md5 = sorted(want)[0]
        dest = RAWM / f'{fid}.maf.gz'
        if not dest.exists():
            for t in range(5):
                try: dest.write_bytes(urllib.request.urlopen(f'{G}/data/{fid}', timeout=300).read()); break
                except Exception: time.sleep(4 * (t + 1))
        assert hashlib.md5(dest.read_bytes()).hexdigest() == md5, fid
        d = pd.read_csv(dest, sep='\t', comment='#', usecols=['Hugo_Symbol', 'Variant_Classification'], compression='gzip', low_memory=False)
        mset = set(d[d.Variant_Classification.isin(NONSIL)].Hugo_Symbol)
        for g in genes: out[('mut', g)][p] = 'mut' if g in mset else 'wt'
    print('  maf', k, 'patients with a mutation file', len(by), 'of', len(pats), flush=True)
    return out


for k in alive:
    cand = TK.CAND[k]; spec = TK.COHORT[k]
    gm = [g for kd, g in cand if kd == 'mut']; gc = [(g, kd) for kd, g in cand if kd in ('amp', 'del')]
    calls = cb_calls(k, spec['cb'], gm, gc) if spec['cb'] else maf_calls(k, gm)
    for kd, g in cand:
        t = TK.out_task(k, kd, g)
        if kd == 'grade': raw[t] = {p: grade.get(p) for p in manifest[k].patient.unique() if grade.get(p) in ('G1', 'G2', 'G3', 'G4')}
        else: raw[t] = calls.get((kd, g), {})
# ---------- count rules (outside side) ----------
counts = {}
for k in alive:
    for kd, g in TK.CAND[k]:
        t = TK.out_task(k, kd, g); lab = raw[t]; u = set(manifest[k].patient); lab = {p: v for p, v in lab.items() if p in u}; n0 = len(lab)
        before = collections.Counter(lab.values()); small = [c for c, n in before.items() if n < MINCLS_OUT]
        lab2 = {p: v for p, v in lab.items() if v not in small}; fin = collections.Counter(lab2.values())
        ok = len(fin) >= 2 and len(lab2) >= MINN_OUT
        counts[t] = {'cohort': k, 'kind': kd, 'gene': g, 'tcga_set': TK.tcga_set(k, kd, g), 'labelled_all3': n0, 'classes': dict(before), 'dropped_classes_lt15': small, 'final': dict(fin), 'n': len(lab2), 'outside_ok': bool(ok)}
        pd.DataFrame(sorted(lab.items()), columns=['patient', 'label']).to_csv(LAB / f'{t}.tsv', sep='\t', index=False)   # all labelled patients; class dropping is applied at scoring by the freeze list
        print(f'{t:22s} n={len(lab2):4d} {dict(fin)} dropped {small} {"ok" if ok else "FAIL"}', flush=True)
counts['_manifest'] = {k: {'patients': int(m.patient.nunique()), 'bytes': int(m['size'].sum())} for k, m in manifest.items()}
counts['_cases'] = dict(collections.Counter(cohort_of.values()))
(LAB / 'counts_v222.json').write_text(json.dumps(counts, indent=1))
(LAB / 'SHA256SUMS').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  labels/{p.name}\n' for p in sorted(LAB.glob('*')) if p.name != 'SHA256SUMS'))
print('wrote', LAB, flush=True)
