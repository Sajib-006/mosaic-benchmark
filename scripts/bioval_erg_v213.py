import pandas as pd, numpy as np, json
from sklearn.metrics import roc_auc_score
from scipy.stats import mannwhitneyu
R=__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__)))+'/'; D=R+'data/raw/bioval_v213/'; OUT=R+'artifacts/bench_v213/bioval/'
c=pd.read_csv(D+'prad_data_clinical_sample.txt',sep='\t',comment='#').set_index('SAMPLE_ID')
print(c.SAMPLE_CLASS.value_counts().to_dict()); print(c.ERG_FUSION_ACGH.value_counts().to_dict()); print(c.ERG_FUSION_GEX.value_counts().to_dict())
x=pd.read_csv(D+'prad_data_mrna_agilent_microarray.txt',sep='\t',na_values=['NA','NaN'])
print(x.columns[:3].tolist()); key=x.columns[0]
row=x[x[key]==2078]
if len(row)==0 and 'Hugo_Symbol' in x.columns: row=x[x.Hugo_Symbol=='ERG']
e=row.iloc[0].drop([k for k in ['Hugo_Symbol','Entrez_Gene_Id'] if k in row.columns]).astype(float)
t=c[c.SAMPLE_CLASS=='Tumor']; res={}
ee=e.reindex(t.index).astype(float); res['n_tumor_with_expr']=int(ee.notna().sum())
# bimodality: 2-means on ERG expression
from sklearn.cluster import KMeans
v=ee.dropna(); km=KMeans(2,n_init=10,random_state=0).fit(v.values.reshape(-1,1)); hi=km.labels_==int(np.argmax(km.cluster_centers_.ravel()))
res['ERG_high_share_kmeans2']=float(hi.mean()); res['n_high']=int(hi.sum()); res['centers']=[float(z) for z in sorted(km.cluster_centers_.ravel())]
from scipy.stats import skew; res['skew']=float(skew(v.values))
res['ERG_high_share_top_cut']=float((v>v.mean()+v.std()).mean())
for col,pos in [('ERG_FUSION_ACGH','Positive'),('ERG_FUSION_GEX','Positive')]:
    l=t[col]; ok=l.isin(['Positive','Negative','Flat'])&ee.notna(); y=(l[ok]==pos).values
    r={'n':int(ok.sum()),'n_pos':int(y.sum()),'AUC':float(roc_auc_score(y,ee[ok].values)),'p':float(mannwhitneyu(ee[ok][y],ee[ok][~y]).pvalue)}
    hh=pd.Series(hi,index=v.index).reindex(ee[ok].index).fillna(False).values
    r['ERGhigh_calls_pos_share']=float(hh[y].mean()); r['ERGhigh_calls_neg_share']=float(hh[~y].mean())
    res[col]=r
json.dump(res,open(OUT+'prad_msk_erg_check.json','w'),indent=1); print(json.dumps(res,indent=1))
