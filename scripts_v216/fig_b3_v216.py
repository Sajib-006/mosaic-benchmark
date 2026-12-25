import sys, pandas as pd, numpy as np, json
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'font.family':'Arial','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':8,'pdf.fonttype':42})
A,F=sys.argv[1],sys.argv[2]
C1,C2='#d95f02','#1b9e77'
fo=pd.read_csv(f'{A}/b3b_folds.csv'); t=pd.read_csv(f'{A}/b3a_or_table.csv'); b=pd.read_csv(f'{A}/b3a_error_by_purity_bin.csv')
fig,ax=plt.subplots(1,3,figsize=(7.2,3.0),gridspec_kw={'width_ratios':[1,1.2,1]})
a=ax[0]; names={'ucec_MSI':'UCEC MSI','stad_EBV':'STAD EBV','coadread_MSI':'COADREAD MSI'}
summ=[]
for i,(k,g) in enumerate(fo.groupby('task')):
    for x,c,col in [(i-.18,'AUC_unadjusted',C2),(i+.18,'AUC_adjusted',C1)]:
        a.scatter(np.random.default_rng(i).normal(x,.03,len(g)),g[c],s=5,color=col,alpha=.4,linewidths=0)
        a.plot([x-.12,x+.12],[g[c].mean()]*2,color='k',lw=1.2)
    summ.append(dict(task=k,AUC_unadjusted=g.AUC_unadjusted.mean(),AUC_adjusted=g.AUC_adjusted.mean(),n_folds=len(g)))
a.set_xticks(range(3)); a.set_xticklabels(['COADREAD\nMSI','STAD\nEBV','UCEC\nMSI'],fontsize=7); a.set_ylabel('Methylation-only AUC'); a.set_title('a  Purity adjustment')
a.scatter([],[],color=C2,s=8,label='Unadjusted'); a.scatter([],[],color=C1,s=8,label='Adjusted'); a.legend(frameon=False,fontsize=7,loc='lower left',bbox_to_anchor=(0,0.0)); a.set_ylim(0.84,1.01)
pd.DataFrame(summ).to_csv(f'{F}/fig_b3_panel_a.csv',index=False)
le=t[(t.method=='pred_LE')&(t.cancer!='POOLED')&(t.n_patients>=100)].sort_values('OR').reset_index(drop=True)
pool=t[(t.method=='pred_LE')&(t.cancer=='POOLED')].iloc[0]
a=ax[1]
for i,r in le.iterrows(): a.plot([r.lo,r.hi],[i,i],color='gray',lw=1); a.scatter(r.OR,i,s=12,color=C1 if r.OR>1 else C2,zorder=3)
a.scatter(pool.OR,-1.5,s=22,marker='D',color='k'); a.plot([pool.lo,pool.hi],[-1.5,-1.5],color='k',lw=1.5)
a.axvline(1,color='k',lw=.6,ls=':'); a.axvline(1.3,color=C1,lw=.6,ls='--')
a.set_yticks(list(range(len(le)))+[-1.5]); a.set_yticklabels(list(le.cancer)+['Pooled'],fontsize=6.5); a.set_xlabel('Odds of error per 0.2 purity drop'); a.set_title('b  Late fusion errors'); a.set_xscale('log')
a.set_xticks([.5,1,1.3,2]); a.set_xticklabels(['0.5','1','1.3','2'])
t[(t.method=='pred_LE')].to_csv(f'{F}/fig_b3_panel_b.csv',index=False)
a=ax[2]; x=np.arange(len(b)); a.bar(x,b.err_LE,.6,color=C2)
a.set_xticks(x); a.set_xticklabels(b.bin,fontsize=6); a.set_xlabel('Tumor purity'); a.set_ylabel('Error rate'); a.set_title('c  Error by purity')
b.to_csv(f'{F}/fig_b3_panel_c.csv',index=False)
plt.tight_layout(); fig.savefig(f'{F}/fig_b3_purity.pdf'); fig.savefig(f'{F}/fig_b3_purity.png',dpi=300)
print(le[['cancer','OR']].to_string(), (le.OR>1).sum(), len(le))
