"""Best-of-K public score when all teams have EQUAL true skill and equicorrelated predictions, same test set.
Usage: s3_max.py seconds event_rate seed out"""
import numpy as np, simlib as L, json, sys, time
secs,er,seed=float(sys.argv[1]),float(sys.argv[2]),int(sys.argv[3]); cal=json.load(open('calib.json'))[str(er)]
rng=np.random.default_rng(seed); M=4262; CR,CT=.65,.80
def many(Z,ev):
    n=len(Z); dt=np.uint8 if n<=256 else np.uint16; tot=np.zeros(Z.shape[1],np.int32); den=0
    for i in np.flatnonzero(ev):
        if i<n-1: tot+=np.add.reduce((Z[i]>Z[i+1:]).view(np.uint8),axis=0,dtype=dt); den+=n-1-i
    return tot/den
def stratum(n,C,rho,keep=None):
    r=L.r_of(C,cal['rs'],cal['Cs']); u,ev=L.draw(rng,n,cal['cmax']); re=max(0,(rho-r*r)/(1-r*r))
    e0=rng.standard_normal(n).astype(np.float32)
    E=rng.standard_normal((n,M if keep is None else keep),dtype=np.float32)
    return many((r*u+np.sqrt(1-r*r)*(np.sqrt(re)*e0+0)).astype(np.float32)[:,None]+np.float32(np.sqrt((1-r*r)*(1-re)))*E,ev)
out={rho:[] for rho in (.8,.9,.95,.99)}; t=time.time()
while time.time()-t<secs:
    for rho in out:
        s=.5*(stratum(201,CR,rho)+stratum(121,CT,rho)); q=s[:100]
        out[rho].append([np.median(s),s.std(),s.max(),q.max(),np.median(q),(s>=.755).sum(),(s>=.815).sum()])
true=.5*(CR+CT); f=open(sys.argv[4],'w')
for rho,v in out.items():
    v=np.array(v); g=v[:,2]-v[:,0]; h=v[:,3]-v[:,4]; se=lambda x:x.std()/len(x)**.5
    line=dict(er=er,rho=rho,reps=len(v),true=true,shared_SD=round(v[:,0].std(),4),idio_SD=round(v[:,1].mean(),4),
      max4262_minus_median=[round(g.mean(),4),round(se(g),4)],q95=round(np.quantile(g,.95),4),maxgap_ever=round(g.max(),4),
      max4262_minus_true=[round((v[:,2]-true).mean(),4),round(se(v[:,2]),4)],max100_minus_median=[round(h.mean(),4),round(se(h),4)],
      max100_minus_true=round((v[:,3]-true).mean(),4),P_gap_ge_085=float((g>=.085).mean()))
    print(json.dumps(line),file=f)
