import numpy as np
rng=np.random.default_rng(1)
SD_E,SD_L=np.log(2.04),np.log(1.47)
n=40000
for LAM1,LAM2,lo,hi in [(0.00085,0.0005,500,2400),(0.00060,0.00060,700,2600),(0.00055,0.00065,800,2600),(0.00050,0.00070,800,2700),(0.00055,0.00075,900,2700),(0.00050,0.00080,900,2700)]:
    zE=rng.normal(size=n); zL=0.5*zE+np.sqrt(.75)*rng.normal(size=n)
    r1=LAM1*np.exp(SD_E*zE); r2=LAM2*np.exp(SD_L*zL); E=rng.exponential(size=n); H1=r1*365
    t=np.where(E<H1,E/r1,365+(E-H1)/r2); c=rng.uniform(lo,hi,n); T=np.minimum(t,c); e=t<=c
    # pair shares via ranks: comparable count for event i = #{T_j > T_i}
    order=np.argsort(T); rank=np.empty(n); rank[order]=np.arange(n); comp=(n-1-rank)*e
    per=np.digitize(T,[365,730]); sh=[comp[per==q].sum()/comp.sum() for q in range(3)]
    print(LAM1,LAM2,lo,hi,'ev',round(e.mean(),3),'ev266',round((e&(T<=266)).mean(),3),'ev365',round((e&(T<=365)).mean(),3),'medcens',np.median(T[~e]).round(),'medev',np.median(T[e]).round(),'shares',np.round(sh,3))
