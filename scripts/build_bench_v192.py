#!/usr/bin/env python3
"""v192: build the 7 TCGA benchmark sets (docs/PLAN_v192_benchmark_setup.md) with mRNA, gene-level DNA methylation and
miRNA on the same primary-tumour patients. Prints class counts only. BRCA and ROSMAP come from the MOGONET release."""
from pathlib import Path
import json
import numpy as np
import pandas as pd

D = Path(str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'data/raw/bench_v192')); OUT = D / 'sets'; OUT.mkdir(exist_ok=True); MIN = 10


def xena(f):
    X = pd.read_csv(f, sep='\t', index_col=0).T
    X = X[X.index.str[13:15] == '01']; X.index = X.index.str[:12]; X = X[~X.index.duplicated()]
    return X.astype(np.float32)


def meth(s):
    df = pd.read_csv(D / f'meth/{s}_hm450.txt', sep='\t', low_memory=False)
    key = 'Hugo_Symbol' if 'Hugo_Symbol' in df.columns else df.columns[0]
    df = df.drop(columns=[c for c in ['Entrez_Gene_Id', 'Cytoband'] if c in df.columns]).dropna(subset=[key])
    X = df.groupby(key).mean(numeric_only=True).T; X = X[X.index.str[13:15] == '01']; X.index = X.index.str[:12]
    return X[~X.index.duplicated()].astype(np.float32)


def main():
    rna = xena(D / 'xena/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz'); mir = xena(D / 'xena/pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena.gz')
    if np.nanmax(rna.to_numpy()) > 100: rna = np.log2(rna.clip(lower=0) + 1)
    if np.nanmax(mir.to_numpy()) > 100: mir = np.log2(mir.clip(lower=0) + 1)
    sub = pd.read_csv(D / 'xena/TCGASubtype.20170308.tsv.gz', sep='\t'); sub = sub[sub.sampleID.str[13:15] == '01']; sub.index = sub.sampleID.str[:12]
    ph = pd.read_csv(D / 'xena/TCGA_phenotype_denseDataOnlyDownload.tsv.gz', sep='\t'); ph = ph[ph['sample'].str[13:15] == '01']; ph.index = ph['sample'].str[:12]
    cdr = pd.read_csv(D / 'xena/Survival_SupplementalTable_S1_20171025_xena_sp', sep='\t'); cdr.index = cdr._PATIENT; cdr = cdr[~cdr.index.duplicated()]
    dis = ph['_primary_disease']; sel = sub.Subtype_Selected.str.split('.', n=1).str[1]
    gi = {'CIN': 'CIN', 'HM-indel': 'MSI', 'GS': 'GS', 'EBV': 'EBV', 'HM-SNV': 'POLE'}
    labels = {
        'kipan': (pd.concat([pd.Series(c.upper(), index=cdr.index[cdr['cancer type abbreviation'] == c.upper()]) for c in ['kich', 'kirc', 'kirp']]), ['kich', 'kirc', 'kirp'], 'histology'),
        'lgg': (cdr.loc[cdr['cancer type abbreviation'] == 'LGG', 'histological_grade'].where(lambda x: x.isin(['G2', 'G3'])).dropna(), ['lgg'], 'pathology grade'),
        'ucec': (sel[sub.Subtype_Selected.str.startswith('UCEC.', na=False) & (sel != 'NA')], ['ucec'], 'genomic (DNA)'),
        'stad': (sel[sub.Subtype_Selected.str.startswith('GI.', na=False) & dis.reindex(sub.index).eq('stomach adenocarcinoma')].map(gi), ['stad'], 'genomic (DNA)'),
        'coadread': (sel[sub.Subtype_Selected.str.startswith('GI.', na=False) & dis.reindex(sub.index).isin(['colon adenocarcinoma', 'rectum adenocarcinoma'])].map(gi), ['coadread'], 'genomic (DNA)'),
        'prad': (sel[sub.Subtype_Selected.str.startswith('PRAD.', na=False)], ['prad'], 'molecular (DNA fusions/mutations)'),
        'hnsc': (sel[sub.Subtype_Selected.str.startswith('HNSC.', na=False)], ['hnsc'], 'expression (RNA-derived)')}
    info = {}
    for name, (y, studies, kind) in labels.items():
        M = pd.concat([meth(s) for s in studies]); M = M[~M.index.duplicated()]
        y = y.dropna(); y = y[~y.index.duplicated()]
        ids = sorted(set(y.index) & set(rna.index) & set(M.index) & set(mir.index))
        cnt = y.loc[ids].value_counts(); keep = cnt[cnt >= MIN].index; ids = [i for i in ids if y[i] in keep]
        blocks = {'mrna': rna.loc[ids], 'meth': M.loc[ids], 'mirna': mir.loc[ids]}
        blocks = {k: v.loc[:, v.notna().mean(0) >= 0.9] for k, v in blocks.items()}
        np.savez_compressed(OUT / f'{name}.npz', ids=np.asarray(ids), y=y.loc[ids].to_numpy().astype(str),
                            **{f'{k}_X': v.to_numpy(np.float32) for k, v in blocks.items()}, **{f'{k}_cols': np.asarray(v.columns.astype(str)) for k, v in blocks.items()})
        info[name] = {'label_source': kind, 'n': len(ids), 'classes': y.loc[ids].value_counts().to_dict(), 'dropped_classes_lt10': cnt[cnt < MIN].to_dict(),
                      'features': {k: int(v.shape[1]) for k, v in blocks.items()}}
        print(name, info[name], flush=True)
    (OUT / 'counts.json').write_text(json.dumps(info, indent=2, default=int))


if __name__ == '__main__':
    main()
