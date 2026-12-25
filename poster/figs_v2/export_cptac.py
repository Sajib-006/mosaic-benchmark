import pandas as pd, numpy as np
R=str(__import__('pathlib').Path(__file__).resolve().parents[2] / ''); D=R+'data/raw/ucec_cptac_independent/'; OUT=R+'artifacts/bench_v212/figs_v2/'
m=pd.read_excel(D+'UCEC_confirmatory_meta_table_v3.0.xlsx'); m=m[(m.Group=='Tumor')&(m.Case_excluded=='No')].drop_duplicates('Case_id').set_index('Case_id')
na=['NA','   NA',' NA']
me=pd.read_csv(D+'UCEC_confirmatory_methylation_gene_level_beta_value_tumor_v3.0.cct',sep='\t',index_col=0,na_values=na,low_memory=False)
rn=pd.read_csv(D+'UCEC_confirmatory_RNAseq_gene_RSEM_removed_circRNA_UQ_log2(x+1)_tumor_normal_v3.0.cct',sep='\t',index_col=0,na_values=na,low_memory=False)
ids=[c for c in rn.columns if c in m.index and c in me.columns and m.loc[c,'MSI_status'] in ('MSI-H','MSS')]
pd.DataFrame({'id':ids,'class':np.where(m.loc[ids,'MSI_status']=='MSI-H','MSI','MSS'),'mlh1_beta':me.loc['MLH1',ids].values.astype(float),'mlh1_expr':rn.loc['MLH1',ids].values.astype(float)}).to_csv(OUT+'cptac_mlh1.csv',index=False)
