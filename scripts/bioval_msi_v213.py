import pandas as pd, numpy as np, json
from scipy.stats import mannwhitneyu, spearmanr
from sklearn.metrics import roc_auc_score
R=__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__)))+'/'; D=R+'data/raw/ucec_cptac_independent/'; OUT=R+'artifacts/bench_v213/bioval/'
m=pd.read_excel(D+'UCEC_confirmatory_meta_table_v3.0.xlsx')
print(m.Group.value_counts().to_dict(), m.Case_excluded.value_counts().to_dict(), m.discovery_study.value_counts().to_dict())
print(pd.crosstab(m.Genomic_subtype.fillna('NA'),m.MSI_status.fillna('NA')))
m=m[(m.Group=='Tumor')&(m.Case_excluded=='No')].drop_duplicates('Case_id').set_index('Case_id')
me=pd.read_csv(D+'UCEC_confirmatory_methylation_gene_level_beta_value_tumor_v3.0.cct',sep='\t',index_col=0,na_values=['NA','   NA',' NA'],low_memory=False)
rn=pd.read_csv(D+'UCEC_confirmatory_RNAseq_gene_RSEM_removed_circRNA_UQ_log2(x+1)_tumor_normal_v3.0.cct',sep='\t',index_col=0,na_values=['NA','   NA',' NA'],low_memory=False)
print(me.shape,rn.shape,list(rn.columns[:4]))
for g in ['MLH1','EPM2AIP1']: print(g,g in me.index,g in rn.index)
tum=[c for c in rn.columns if c in m.index]  # tumour columns carry case ids
print('tumor rna cols',len(tum),'meth cols',len([c for c in me.columns if c in m.index]))
ids=[c for c in tum if c in me.columns and m.loc[c,'MSI_status'] in ('MSI-H','MSS')]; lab=m.loc[ids]
# primary label: DNA-based Genomic_subtype (MSI-H vs rest, POLE kept as other), cross-check with MSI_status
msi=(lab.MSI_status=='MSI-H').values; res={'n':len(ids),'n_MSI':int(msi.sum()),'n_other':int((~msi).sum())}
def cmp(x,name):
    x=x.values.astype(float); ok=~np.isnan(x); a,b=x[ok&msi],x[ok&~msi]
    return {'MSI_mean':float(a.mean()),'other_mean':float(b.mean()),'p':float(mannwhitneyu(a,b).pvalue),'AUC_MSI':float(roc_auc_score(msi[ok],x[ok])),'n_na':int((~ok).sum())}
res['MLH1_expr_log2']=cmp(rn.loc['MLH1',ids],'e'); res['MLH1_meth_beta']=cmp(me.loc['MLH1',ids],'m')
res['EPM2AIP1_meth_beta']=cmp(me.loc['EPM2AIP1',ids],'m')
b=me.loc['MLH1',ids].values.astype(float); res['share_beta_gt_0.3']={'MSI':float(np.nanmean(b[msi]>0.3)),'other':float(np.nanmean(b[~msi]>0.3))}
ok=~np.isnan(b); res['spearman_meth_expr']=float(spearmanr(b[ok],rn.loc['MLH1',ids].values.astype(float)[ok])[0])
# non-MSI MSI-H by MSI_status cross-check

# within MSI-H: MLH1 meth high vs low expr
json.dump(res,open(OUT+'ucec_cptac_msi_check.json','w'),indent=1); print(json.dumps(res,indent=1))
