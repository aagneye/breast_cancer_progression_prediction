import numpy as np
rng=np.random.default_rng(1)
SD_E,SD_L=np.log(2.04),np.log(1.47)
n=60000
for L1,L2,L3,lo,hi in [(0.00062,0.00060,0.00045,500,2300),(0.00062,0.00058,0.00040,600,2300),(0.00060,0.00060,0.00040,700,2200),(0.00064,0.00060,0.00036,700,2200),(0.00064,0.00062,0.00040,800,2100),(0.00066,0.00064,0.00038,900,2000)]:
    zE=rng.normal(size=n); zL=0.5*zE+np.sqrt(.75)*rng.normal(size=n)
    r1=L1*np.exp(SD_E*zE); r2=L2*np.exp(SD_L*zL); r3=L3*np.exp(SD_L*zL); E=rng.exponential(size=n); H1=r1*365; H2=r2*365
    t=np.where(E<H1,E/r1,np.where(E<H1+H2,365+(E-H1)/r2,730+(E-H1-H2)/r3)); c=rng.uniform(lo,hi,n); T=np.minimum(t,c); e=t<=c
    order=np.argsort(T); rank=np.empty(n); rank[order]=np.arange(n); comp=(n-1-rank)*e
    per=np.digitize(T,[365,730]); sh=[comp[per==q].sum()/comp.sum() for q in range(3)]
    print(L1,L2,L3,lo,hi,'ev',round(e.mean(),3),'ev266',round((e&(T<=266)).mean(),3),'ev365',round((e&(T<=365)).mean(),3),'medcens',np.median(T[~e]).round(),'medev',np.median(T[e]).round(),'shares',np.round(sh,3), 'atrisk365',round((T>365).mean(),3),'atrisk730',round((T>730).mean(),3))
