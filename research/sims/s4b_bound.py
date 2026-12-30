"""Rough upper bound on noise-fitting with k submissions: probes are pure noise (a_probe large), final mix strength scanned.
Both halves probed together; scores rounded to 2 decimals. Used only to judge what the top scores can mean."""
import numpy as np, simlib as L, json, sys, time
cal=json.load(open('calib.json'))['0.5']; seed=int(sys.argv[2]); rng=np.random.default_rng(seed); secs=float(sys.argv[1])
rR,rT=[L.r_of(c,cal['rs'],cal['Cs']) for c in (.65,.80)]; mix=(.15,.25,.35,.45); res={}; t=time.time()
def data(nR,nT):
    o=[]
    for n,r in ((nR,rR),(nT,rT)):
        u,ev=L.draw(rng,n,cal['cmax']); o.append((r*u+np.sqrt(1-r*r)*rng.standard_normal(n),ev,rng.standard_normal((27,n))))
    return o
def sc(d,W,a): return .5*sum(L.cidx_multi((np.sqrt(1-a*a)*z+a*(W@G)).astype(np.float32),ev) for z,ev,G in d)
while time.time()-t<secs:
    P,Q=data(201,121),data(373,225); b0=sc(P,np.zeros((1,27)),0)[0]; q0=sc(Q,np.zeros((1,27)),0)[0]
    for ap in (.6,1.):
        S=np.round(sc(P,np.eye(27),ap),2)
        for k in (15,27):
            w=np.zeros((1,27)); w[0,:k]=S[:k]-S[:k].mean(); nn=np.linalg.norm(w)
            if nn==0: continue
            for m in mix: res.setdefault((ap,k,m),[]).append((sc(P,w/nn,m)[0]-b0,sc(Q,w/nn,m)[0]-q0))
for g,v in res.items():
    v=np.array(v); print('probe,k,mix',g,'reps',len(v),'public gain',v[:,0].mean().round(4),'q99',np.quantile(v[:,0],.99).round(4),'private',v[:,1].mean().round(4),flush=True)
