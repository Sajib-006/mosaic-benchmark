import re, itertools, numpy as np
txt=open('/Users/sajibacharjeedip/Documents/Spring 2/MOSAIC/docs/RESULT_v217_mechanism_panel.md').read()
rows=[]
for l in txt.splitlines():
    if l.startswith('| r_'):
        c=[x.strip() for x in l.strip('|').split('|')]
        rows.append((c[1],[float(x) for x in c[4:9]]))  # LE ENET XGB MRNA L2C
R=['LE','ENET','XGB','MRNA','L2C']; MAP={'driver':1,'epigenetic':4,'expression':3}
byc={k:np.array([s for c,s in rows if c==k]) for k in MAP}
allmean=np.mean([s for _,s in rows],axis=0)
def assignments(cls):
    # all distinct permutations of the class vector
    return np.array(sorted(set(itertools.permutations(cls))))
def sim(nper,sig,shrink,nsim=1000,seed=2026,alpha=0.05):
    rng=np.random.default_rng(seed)
    cls=sum([[k]*n for k,n in nper.items()],[])
    A=assignments(cls); Ai=np.vectorize(MAP.get)(A)
    hit=0; ps=[]
    for _ in range(nsim):
        S=[]
        for k in cls:
            v=byc[k][rng.integers(len(byc[k]))]
            v=(1-shrink)*v+shrink*allmean
            S.append(v+rng.normal(0,sig,5))
        S=np.array(S); reg=S.max(1,keepdims=True)-S
        T=reg[np.arange(len(cls)),[MAP[k] for k in cls]].mean()
        Tn=reg[np.arange(len(cls))[None,:],Ai].mean(1)
        p=(Tn<=T+1e-12).mean()
        ps.append(p); hit+=p<alpha
    return hit/nsim, len(A)
for nper in [{'driver':4,'epigenetic':2,'expression':4},{'driver':3,'epigenetic':2,'expression':3},{'driver':3,'epigenetic':1,'expression':2}]:
    for sig in [0.02,0.03,0.05]:
        for sh in [0,0.5]:
            pw,na=sim(nper,sig,sh)
            print(nper,'sigma',sig,'shrink',sh,'distinct shuffles',na,'power(p<0.05)',round(pw,2))
