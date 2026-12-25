import sys, pandas as pd, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import spearmanr
plt.rcParams.update({'font.family':'Arial','font.size':8,'axes.spines.top':False,'axes.spines.right':False,'axes.titlesize':8,'pdf.fonttype':42})
A,F=sys.argv[1],sys.argv[2]; C1,C2='#d95f02','#1b9e77'
c=pd.read_csv(f'{A}/b1/b1a_chain.csv'); fig,ax=plt.subplots(1,4,figsize=(7.2,2.4))
for a,(x,y,xl,yl,t) in zip(ax[:3],[('meth_beta','mrna','Promoter methylation (beta)','MLH1 mRNA (log2)','a  Methylation to mRNA'),('mrna','protein','MLH1 mRNA (log2)','MLH1 protein (log2 ratio)','b  mRNA to protein'),('meth_beta','protein','Promoter methylation (beta)','MLH1 protein (log2 ratio)','c  Methylation to protein')]):
    k=c.dropna(subset=[x,y])
    a.scatter(k[x][~k.MSI],k[y][~k.MSI],s=5,color=C2,label='MSS',linewidths=0); a.scatter(k[x][k.MSI],k[y][k.MSI],s=5,color=C1,label='MSI-H',linewidths=0)
    a.set_xlabel(xl,fontsize=7); a.set_ylabel(yl,fontsize=7); a.set_title(t); a.text(.97,.03 if y=='protein' and x=='mrna' else .97,f'rho {spearmanr(k[x],k[y])[0]:.2f}',transform=a.transAxes,ha='right',va='bottom' if x=='mrna' else 'top',fontsize=7)
ax[0].legend(frameon=False,fontsize=6,loc='lower left')
s=pd.read_csv(f'{A}/b1/b1bc_samples.csv'); s=s[s.mmr.isin(['dMMR','pMMR'])&s.cimp.isin(['+','-'])]
a=ax[3]; pos=0; ticks=[]; lab=[]
for m in ['dMMR','pMMR']:
    for ci,col in [('-',C2),('+',C1)]:
        v=s.MLH1_mrna[(s.mmr==m)&(s.cimp==ci)]
        a.boxplot(v,positions=[pos],widths=.6,showfliers=False,medianprops=dict(color='k'),boxprops=dict(color=col),whiskerprops=dict(color=col),capprops=dict(color=col))
        a.scatter(np.random.default_rng(int(pos*10)).normal(pos,.08,len(v)),v,s=3,color=col,alpha=.5,linewidths=0); ticks.append(pos); lab.append(f'{m}\nCIMP{ci}\n(n={len(v)})'); pos+=1
    pos+=.4
a.set_xticks(ticks); a.set_xticklabels(lab,fontsize=5.5); a.set_ylabel('MLH1 mRNA (log2)',fontsize=7); a.set_title('d  GSE39582 colon')
plt.tight_layout(); fig.savefig(f'{F}/fig_b1_chain.pdf'); fig.savefig(f'{F}/fig_b1_chain.png',dpi=300)
c.to_csv(f'{F}/fig_b1_chain_panel_abc.csv',index=False); s.to_csv(f'{F}/fig_b1_chain_panel_d.csv',index=False)
