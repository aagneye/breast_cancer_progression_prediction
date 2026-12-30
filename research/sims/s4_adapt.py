"""How much can 15 or 27 submissions buy by fitting the public LB with pure noise directions (no real skill)?
Submissions 1..k = base + independent noise; the final one averages the noise vectors weighted by their
displayed (2-decimal) score gain. Also a greedy climber that keeps a change only if the displayed score rises."""
import numpy as np, simlib as L, json, sys, time
cal=json.load(open('calib.json'))['0.5']; rng=np.random.default_rng(7); secs=float(sys.argv[1]); f=open('s4.txt','w')
rR,rT=[L.r_of(c,cal['rs'],cal['Cs']) for c in (.65,.80)]
def data(nR,nT):
    o=[]
    for n,r in ((nR,rR),(nT,rT)):
        u,ev=L.draw(rng,n,cal['cmax']); o.append((r*u+np.sqrt(1-r*r)*rng.standard_normal(n),ev,rng.standard_normal((27,n))))
    return o
sc=lambda d,W: .5*sum(L.cidx_multi((np.sqrt(1-a*a)*z+a*(W@G)).astype(np.float32),ev) for z,ev,G in d)
grid=[(k,a,rd) for k in (15,27) for a in (.3,.5) for rd in (True,False)]
res={g:[] for g in grid}; gre={(k,a):[] for k in (15,27) for a in (.3,.5)}; t=time.time()
def norm(W): return W/np.maximum(np.sqrt((W**2).sum(1,keepdims=True)),1e-9)
while time.time()-t<secs:
    P,Q=data(201,121),data(373,225)
    a=0; b0=.5*sum(L.cidx(z,ev) for z,ev,_ in P); q0=.5*sum(L.cidx(z,ev) for z,ev,_ in Q)
    for a in (.3,.5):
        S=sc(P,np.eye(27))
        for k,aa,rd in grid:
            if aa!=a: continue
            s=np.round(S[:k],2) if rd else S[:k]; w=np.zeros((1,27)); w[0,:k]=s-s.mean()
            if not w.any(): res[(k,a,rd)].append([0,0]); continue
            W=norm(w); res[(k,a,rd)].append([sc(P,W)[0]-b0,sc(Q,W)[0]-q0])
        cur=np.zeros(27); best=round(b0,2); step=.3
        for i in range(27):
            c=cur.copy(); c[i]=1; aa=a
            z=sc(P,norm(c[None]))[0]
            if round(z,2)>best: best=round(z,2); cur=c
            if i+1 in (15,27):
                gre[(i+1,a)].append([sc(P,norm(cur[None]))[0]-b0,sc(Q,norm(cur[None]))[0]-q0] if cur.any() else [0,0])
for nm,dct in (('average-the-winners',res),('greedy',gre)):
    for g,v in dct.items():
        v=np.array(v); print(nm,'k,a,rounded=',g,'reps',len(v),'public gain',round(v[:,0].mean(),4),'+-',round(v[:,0].std()/len(v)**.5,4),'q99',round(np.quantile(v[:,0],.99),4),'private change',round(v[:,1].mean(),4),file=f)
