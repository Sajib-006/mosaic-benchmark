#!/usr/bin/env python3
"""v219 power check for the Part 1 primary (docs/PREREG_v219.md section 1.6). Stored v217 and earlier scores only. Run from the repo root."""
import numpy as np, itertools, json
R=['LE','ENET','XGB','MRNA','L2C']
# v217 new tasks (RESULT_v217 table): scores LE ENET XGB MRNA L2C
V217={'r_hnsc_cdkn2a':('driver',0,[.821,.887,.879,.870,.792]),'r_hnsc_sox2':('driver',0,[.706,.760,.695,.757,.721]),'r_blca_ccnd1':('driver',0,[.745,.848,.865,.813,.725]),
'r_prad_myc':('driver',0,[.679,.658,.586,.685,.683]),'r_cesc_sox2':('driver',0,[.620,.637,.621,.668,.616]),'r_sarc_cdkn2a':('driver',0,[.711,.800,.689,.741,.703]),
'r_lgg_cdkn2a':('driver',0,[.844,.849,.834,.856,.820]),'r_esca_cdkn2a':('driver',0,[.821,.880,.900,.828,.777]),'r_sarc_rb1':('driver',0,[.652,.686,.570,.644,.643]),
'r_esca_myc':('driver',0,[.575,.610,.539,.643,.547]),'r_sarc_meth':('epi',1,[.861,.858,.863,.834,.896]),'r_luad_meth':('epi',1,[.695,.827,.790,.576,.849]),
'r_ucec_meth':('epi',1,[.743,.759,.795,.649,.799]),'r_lihc_mrna':('expr',1,[.910,.931,.917,.946,.938]),'r_cesc_hist':('expr',0,[.896,.884,.893,.891,.875]),
'r_paad_hist':('expr',0,[.690,.674,.697,.652,.692]),'r_stad_lauren':('expr',0,[.847,.829,.831,.824,.828]),'r_brca_lobular':('expr',0,[.872,.884,.901,.857,.872]),
'r_blca_hyper':('epi',1,[.726,.755,.782,.567,.815]),'r_blca_hypo':('epi',1,[.768,.818,.806,.635,.828]),'r_ucec_mrna':('expr',1,[.873,.916,.906,.924,.926]),
'r_ucec_grade':('expr',0,[.581,.541,.591,.563,.558]),'r_stad_grade':('expr',0,[.679,.688,.685,.696,.694])}
cm=json.load(open('docs/mech_v217/class_map_v217.json'))
OLDNC={k:[cm['tasks'][k]['scores'][r] for r in R] for k in ['ucec','stad','coadread','m_lgg_idh']}
def reg(s): s=np.array(s); return s.max()-s
def A(s): r=reg(s); return (r[1]+r[3])/2-r[4]
print('A on old non-circular epi:',{k:round(A(v),4) for k,v in OLDNC.items()})
for k,v in OLDNC.items(): r=reg(v); print(' ',k,'reg ENET %.4f MRNA %.4f L2C %.4f'%(r[1],r[3],r[4]))
comp={k:v for k,v in V217.items() if v[0]!='epi' and v[1]==0}
print('comparators',len(comp)); Ac={k:A(v[2]) for k,v in comp.items()}
for c in ['driver','expr']: print(c, 'A mean %.4f'%np.mean([Ac[k] for k in comp if comp[k][0]==c]), sorted(round(Ac[k],4) for k in comp if comp[k][0]==c))
circ={k:A(v[2]) for k,v in V217.items() if v[0]=='epi'}; print('A circular epi v217',{k:round(v,4) for k,v in circ.items()})
rng=np.random.default_rng(2026)
pool_all=np.array(list(Ac.values())); pool_expr=np.array([Ac[k] for k in comp if comp[k][0]=='expr'])
def ptest(a_epi,pool,B=5000):
    allv=np.concatenate([a_epi,pool]); k=len(a_epi); obs=a_epi.mean()
    from math import comb
    n=len(allv)
    if comb(n,k)<=20000:
        cnt=0;tot=0
        for idx in itertools.combinations(range(n),k): tot+=1; cnt+= allv[list(idx)].mean()>=obs-1e-12
        return cnt/tot
    perm=np.array([allv[rng.choice(n,k,replace=False)].mean() for _ in range(B)]); return (1+(perm>=obs-1e-12).sum())/(B+1)
def within(s_list):
    r=np.array([reg(s) for s in s_list]).mean(0); return r[4]<r[1] and r[4]<r[3]
src={'realistic (old 4 non-circ epi)':list(OLDNC.values()),'optimistic (v217 circular epi)':[v[2] for v in V217.values() if v[0]=='epi']}
for name,S in src.items():
  for k in [1,2,4,6,8]:
    for pname,pool in [('all16',pool_all),('expr6',pool_expr)]:
      hits=0;hits05=0;nsim=300
      for _ in range(nsim):
        idx=rng.integers(0,len(S),k); ss=[np.array(S[i])+rng.normal(0,0.01,5) for i in idx]
        a=np.array([A(s) for s in ss]); p=ptest(a,pool,B=2000); w=within(ss)
        hits+= (p<0.01 and w); hits05+=(p<0.05 and w)
      print(f'{name:32s} k={k} pool={pname}: P(pass at 0.01)={hits/nsim:.2f} P(at 0.05)={hits05/nsim:.2f}',flush=True)
