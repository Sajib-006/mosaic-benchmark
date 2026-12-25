#!/usr/bin/env python3
"""v197: build `brca_tcga` (docs/PREDICTION_v197_real_label_noise.md). Same sources and filters as build_bench_v192.py;
PAM50 label from TCGASubtype. Also writes the IHC evidence (ER by IHC; HER2 by FISH, else IHC) and the conflict flag
from docs/LABEL_EXPECTATIONS_v173.md into sets/brca_tcga_ihc.csv. The evidence is never used for training or tuning."""
import json, sys
import numpy as np, pandas as pd
sys.path.insert(0, str(__import__('pathlib').Path(__file__).resolve().parents[1] / 'scripts'))
from build_bench_v192 import D, OUT, MIN, xena, meth

CLIN = D.parent / 'orthogonal_labels_v125/brca_tcga_data_clinical_patient.txt'


def ihc():
    c = pd.read_csv(CLIN, sep='\t', comment='#').set_index('PATIENT_ID'); pn = lambda s: s.where(s.isin(['Positive', 'Negative']))
    er = pn(c.ER_STATUS_BY_IHC); her2 = pn(c.HER2_FISH_STATUS).fillna(pn(c.IHC_HER2))
    return pd.DataFrame({'er': er, 'her2': her2})


def conflict(lab, er, her2):
    if lab == 'LumA': return np.nan if er not in ('Positive', 'Negative') and her2 != 'Positive' else float(er == 'Negative' or her2 == 'Positive')
    if lab == 'LumB': return np.nan if er not in ('Positive', 'Negative') else float(er == 'Negative')
    if lab == 'Her2':
        if her2 == 'Negative' and er == 'Positive': return 1.0
        return np.nan if her2 not in ('Positive', 'Negative') or er not in ('Positive', 'Negative') else 0.0
    if lab == 'Basal': return np.nan if er not in ('Positive', 'Negative') and her2 != 'Positive' else float(er == 'Positive' or her2 == 'Positive')
    return np.nan


def main():
    rna = xena(D / 'xena/EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz'); mir = xena(D / 'xena/pancanMiRs_EBadjOnProtocolPlatformWithoutRepsWithUnCorrectMiRs_08_04_16.xena.gz')
    if np.nanmax(rna.to_numpy()) > 100: rna = np.log2(rna.clip(lower=0) + 1)
    if np.nanmax(mir.to_numpy()) > 100: mir = np.log2(mir.clip(lower=0) + 1)
    sub = pd.read_csv(D / 'xena/TCGASubtype.20170308.tsv.gz', sep='\t'); sub = sub[sub.sampleID.str[13:15] == '01']; sub.index = sub.sampleID.str[:12]
    y = sub.Subtype_Selected[sub.Subtype_Selected.str.startswith('BRCA.', na=False)].str.split('.', n=1).str[1].dropna(); y = y[~y.index.duplicated()]
    M = meth('brca')
    ids = sorted(set(y.index) & set(rna.index) & set(M.index) & set(mir.index))
    cnt = y.loc[ids].value_counts(); keep = cnt[cnt >= MIN].index; ids = [i for i in ids if y[i] in keep]
    blocks = {'mrna': rna.loc[ids], 'meth': M.loc[ids], 'mirna': mir.loc[ids]}
    blocks = {k: v.loc[:, v.notna().mean(0) >= 0.9] for k, v in blocks.items()}
    np.savez_compressed(OUT / 'brca_tcga.npz', ids=np.asarray(ids), y=y.loc[ids].to_numpy().astype(str),
                        **{f'{k}_X': v.to_numpy(np.float32) for k, v in blocks.items()}, **{f'{k}_cols': np.asarray(v.columns.astype(str)) for k, v in blocks.items()})
    ev = ihc().reindex(ids); ev['label'] = y.loc[ids].values
    ev['conflict'] = [conflict(l, e, h) for l, e, h in zip(ev.label, ev.er, ev.her2)]; ev.index.name = 'id'; ev.to_csv(OUT / 'brca_tcga_ihc.csv')
    info = {'label_source': 'PAM50 (expression)', 'n': len(ids), 'classes': y.loc[ids].value_counts().to_dict(), 'features': {k: int(v.shape[1]) for k, v in blocks.items()},
            'ihc_known_with_rule': int(ev.conflict.notna().sum()), 'conflicts': int((ev.conflict == 1).sum()), 'conflicts_by_label': ev[ev.conflict == 1].label.value_counts().to_dict()}
    print(json.dumps(info, indent=1, default=int)); (OUT / 'brca_tcga_counts.json').write_text(json.dumps(info, indent=2, default=int))


if __name__ == '__main__':
    main()
