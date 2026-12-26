import numpy as np, pandas as pd, json
from scipy.stats import fisher_exact, mannwhitneyu
R=__import__('os').path.dirname(__import__('os').path.dirname(__import__('os').path.abspath(__file__)))+'/'; OUT=R+'artifacts/bench_v213/bioval/'
ids=np.load(R+'artifacts/bench_v212/biomarkers/_cache/lgg.npz',allow_pickle=True)['ids'].astype(str)
s=pd.read_csv(R+'artifacts/bench_v212/biomarkers/lgg_samples_scores.csv'); s['pid']=[i[:12] for i in ids]
p=pd.read_csv(R+'data/raw/bioval_v213/lgg_data_clinical_patient.txt',sep='\t',comment='#')[['PATIENT_ID','SUBTYPE']].rename(columns={'PATIENT_ID':'pid'})
g=pd.read_csv(R+'data/raw/bioval_v213/gbmlgg_sample.txt',sep='\t',comment='#')[['PATIENT_ID','IDH_STATUS','IDH_CODEL_SUBTYPE','IDH_SPECIFIC_DNA_METHYLATION_CLUSTER','PAN_GLIOMA_DNA_METHYLATION_CLUSTER']].rename(columns={'PATIENT_ID':'pid'}).drop_duplicates('pid')
d=s.merge(p,on='pid',how='left').merge(g,on='pid',how='left')
d['grp']=np.where(d.cimp_high==1,'G-CIMP-like','CIMP-low'); res={'n_rows':len(d)}
def tab(col,mutvals,name):
    e=d[d[col].notna()].copy(); e['mut']=e[col].isin(mutvals)
    t=pd.crosstab(e.grp,e.mut).reindex(index=['G-CIMP-like','CIMP-low'],columns=[True,False],fill_value=0)
    a,b,c,dd=t.loc['G-CIMP-like',True],t.loc['G-CIMP-like',False],t.loc['CIMP-low',True],t.loc['CIMP-low',False]
    r={'n':int(len(e)),'table_rows_grp_cols_IDHmut_IDHwt':{'G-CIMP-like':[int(a),int(b)],'CIMP-low':[int(c),int(dd)]},
       'G-CIMP-like_share_IDHmut':a/(a+b),'CIMP-low_share_IDHwt':dd/(c+dd),'agreement':(a+dd)/(a+b+c+dd),'fisher_p':fisher_exact([[a,b],[c,dd]])[1],'odds':fisher_exact([[a,b],[c,dd]])[0]}
    res[name]=r; return e
e=tab('SUBTYPE',['LGG_IDHmut-codel','LGG_IDHmut-non-codel'],'A1_pancan_subtype')
tab('IDH_STATUS',['Mutant'],'A1_ceccarelli_IDH_STATUS')
# 1p/19q
e2=d[d.SUBTYPE.notna()]; cod=e2.SUBTYPE=='LGG_IDHmut-codel'
res['A2_codel']={'n_codel':int(cod.sum()),'in_Gcimp_like':int((cod&(e2.grp=='G-CIMP-like')).sum()),'share_in_Gcimp_like':float((cod&(e2.grp=='G-CIMP-like')).sum()/cod.sum()),
  'codel_by_group':{k:int((cod&(e2.grp==k)).sum()) for k in ['G-CIMP-like','CIMP-low']}}
res['subtype_by_group']=pd.crosstab(e2.grp,e2.SUBTYPE).to_dict()
# A3 grade programs inside IDH-mutant
m=e2[e2.SUBTYPE.isin(['LGG_IDHmut-codel','LGG_IDHmut-non-codel'])]; res['A3']={'n_mut':int(len(m))}
for nm,sub in [('IDHmut_all',m),('IDHmut_noncodel',m[m.SUBTYPE=='LGG_IDHmut-non-codel']),('IDHwt',e2[e2.SUBTYPE=='LGG_IDHwt'])]:
    a=sub[sub.grade=='G3']; b=sub[sub.grade=='G2']; res['A3'][nm]={'n_G3':len(a),'n_G2':len(b)}
    for pr in ['E2F_TARGETS','G2M','IMMUNE_SCORE','IFNG_RESPONSE']:
        res['A3'][nm][pr]={'G3_minus_G2':float(a[pr].mean()-b[pr].mean()),'p':float(mannwhitneyu(a[pr],b[pr]).pvalue)} if len(a)>5 and len(b)>5 else None
json.dump(res,open(OUT+'lgg_idh_check.json','w'),indent=1,default=float); d.to_csv(OUT+'lgg_samples_with_labels.csv',index=False); print(json.dumps(res,indent=1,default=float))
