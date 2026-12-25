#!/usr/bin/env python3
"""v222 analysis 4, step 3a (E51): TCGA-side label build and counts for the new tasks (docs/PREREG_v222_standard.md 5.2). Labels and which omics are measured
only. No model, no omic value is compared with a label. Run on Deepmed2. Writes data/transfer_v222/tcga_labels/<set>.tsv (patient, label; complete-case patients only),
docs/transfer_v222/counts_tcga_v222.json and SHA256SUMS. Prints counts only.
Label sources (same code paths as earlier tasks): mutation = mc3_nonsilentGene (Xena), copy number = PanCanAtlas GISTIC discrete via cBioPortal (-2 del, 2 amp, else not),
grade = TCGA-CDR histological_grade (G1 to G4). Complete case = patient with mRNA, miRNA and 450K methylation (build_fresh_v208.omics / meth_from_cache)."""
import sys, json, hashlib, collections, datetime
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
import tasks_v222 as TK, build_fresh_v208 as B, check_labels_v214 as C
ROOT = B.ROOT; XD = ROOT / 'data/raw/bench_v192/xena'; LAB = ROOT / 'data/transfer_v222/tcga_labels'; LAB.mkdir(parents=True, exist_ok=True); DOC = ROOT / 'docs/transfer_v222'; DOC.mkdir(parents=True, exist_ok=True)
RAW = ROOT / 'data/raw/transfer_v222'; RAW.mkdir(parents=True, exist_ok=True); TODAY = datetime.date.today().isoformat(); MINCLS, MINN = 25, 150

rna, mir = B.omics(); print('omics loaded', rna.shape, mir.shape, flush=True)
cdr = pd.read_csv(XD / 'Survival_SupplementalTable_S1_20171025_xena_sp', sep='\t'); cdr = cdr[~cdr._PATIENT.duplicated()].set_index('_PATIENT')
mut = pd.read_csv(XD / 'mc3_nonsilentGene.xena.gz', sep='\t', index_col=0).T; mut = mut[mut.index.str[13:15] == '01']; mut.index = mut.index.str[:12]; mut = mut[~mut.index.duplicated()]
counts = {}; keep_tasks = []
for cohort, spec in TK.COHORT.items():
    cancer, study = spec['cancer'], spec['study']; pts = set(cdr.index[cdr['cancer type abbreviation'] == cancer])
    M = B.meth_from_cache(study); have = sorted(set(rna.index) & set(mir.index) & set(M.index) & pts); ncc = len(have)
    info = {'cancer': cancer, 'cdr_patients': len(pts), 'complete_case': ncc, 'cohort_ok': ncc >= MINN, 'tasks': {}}
    print(cohort, cancer, 'CDR patients', len(pts), 'complete case (mRNA, miRNA, 450K)', ncc, 'OK' if ncc >= MINN else 'COHORT DROPPED (TCGA complete case < 150)', flush=True)
    counts[cohort] = info
    if ncc < MINN: continue
    gis = {}
    need = sorted({g for k, g in TK.CAND[cohort] if k in ('amp', 'del')})
    if need:
        sid = f'{study}_tcga_pan_can_atlas_2018'; inv = {TK.ENTREZ[g]: g for g in need}
        url = f'/molecular-profiles/{sid}_gistic/discrete-copy-number/fetch?discreteCopyNumberEventType=ALL&projection=SUMMARY'
        r = C.post(url, {'sampleListId': f'{sid}_cna', 'entrezGeneIds': list(inv)}) or C.post(url, {'sampleListId': f'{sid}_all', 'entrezGeneIds': list(inv)})
        df = pd.DataFrame(r); df.to_csv(RAW / f'gistic_{study}_{TODAY}.csv', index=False)
        if len(df): gis = C.prim(df.pivot_table(index='sampleId', columns='entrezGeneId', values='alteration', aggfunc='first').rename(columns=inv).copy())
        print('   gistic rows', len(df), flush=True)
    for kind, gene in TK.CAND[cohort]:
        tid = TK.tcga_set(cohort, kind, gene)
        if kind == 'mut':
            s = mut[gene].reindex(have).dropna().map({1: 'mut', 0: 'wt', 1.0: 'mut', 0.0: 'wt'}) if gene in mut.columns else pd.Series(dtype=str)
        elif kind in ('amp', 'del'):
            if not len(gis) or gene not in gis.columns: s = pd.Series(dtype=str)
            else:
                v = gis[gene].reindex(have).dropna(); s = v.map(lambda x: kind if x == (2 if kind == 'amp' else -2) else 'not')
        else:
            s = cdr.loc[[p for p in have if p in cdr.index], 'histological_grade'].astype(str); s = s[s.isin(['G1', 'G2', 'G3', 'G4'])]
        s = s.astype(str); vc = s.value_counts(); small = vc[vc < MINCLS].to_dict(); fin = s[s.isin(vc[vc >= MINCLS].index)]; k = int(fin.nunique()); n = int(len(fin))
        ok = n >= MINN and k >= 2
        info['tasks'][tid] = {'kind': kind, 'gene': gene, 'labelled_complete_case': int(len(s)), 'classes': {a: int(b) for a, b in vc.items()}, 'dropped_classes_lt25': {a: int(b) for a, b in small.items()}, 'n': n, 'k': k, 'tcga_ok': bool(ok)}
        print(f'   {tid:22s} n={n:4d} k={k} {dict(fin.value_counts())} dropped {small} {"ok" if ok else "FAIL"}', flush=True)
        if ok: pd.DataFrame({'patient': fin.index, 'label': fin.values}).to_csv(LAB / f'{tid}.tsv', sep='\t', index=False)
(DOC / 'counts_tcga_v222.json').write_text(json.dumps(counts, indent=1))
(LAB / 'SHA256SUMS').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  tcga_labels/{p.name}\n' for p in sorted(LAB.glob('*.tsv'))))
print('wrote', DOC / 'counts_tcga_v222.json', flush=True)
