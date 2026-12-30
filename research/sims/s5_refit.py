"""CV noise WITH refitting. Ridge on null-model martingale residuals, 60 gaussian features, n=1146.
A = first 40 features; B = all 60; C = all 60 with much stronger shrinkage. True C of each fitted model is exact (gaussian X)."""
import numpy as np, simlib as L, json, sys, time
secs,seed=float(sys.argv[1]),int(sys.argv[2]); cal=json.load(open('calib.json'))['0.5']; rng=np.random.default_rng(seed)
n=1146; sig=.62; b=np.zeros(60); b[:12]=np.linspace(1,.3,12); b[40:48]=.33; b/=np.linalg.norm(b)
C_of=lambda r: float(np.interp(r,cal['rs'],cal['Cs']))
def fit(X,ev):  # rows sorted by time
    m=len(X); H=np.cumsum(ev/np.arange(m,0,-1)); y=ev-H; y=y-y.mean(); G=X.T@X; g=X.T@y
    wA=np.zeros(60); wA[:40]=np.linalg.solve(G[:40,:40]+200*np.eye(40),g[:40])
    wB=np.linalg.solve(G+200*np.eye(60),g); wC=np.linalg.solve(G+3000*np.eye(60),g); return np.array([wA,wB,wC])
tc=lambda W: np.array([C_of(sig*max(0,w@b)/np.linalg.norm(w)) for w in W])
rows=[]; t=time.time()
while time.time()-t<secs:
    X=rng.standard_normal((n,60)); u=sig*(X@b)+np.sqrt(1-sig*sig)*rng.standard_normal(n)
    T=rng.exponential(size=n)*np.exp(-L.S*u); c=rng.uniform(.3,1,n)*cal['cmax']; ev=T<=c; o=np.argsort(np.minimum(T,c)); X=X[o]; ev=ev[o]
    W=fit(X,ev); full=tc(W); cor=[W[0]@W[1]/np.linalg.norm(W[0])/np.linalg.norm(W[1]),W[2]@W[1]/np.linalg.norm(W[2])/np.linalg.norm(W[1])]
    F=[]
    for r in range(5):
        fo=rng.permutation(n)%5; F.append(np.mean([L.cidx_multi((fit(X[fo!=j],ev[fo!=j])@X[fo==j].T).astype(np.float32),ev[fo==j]) for j in range(5)],0))
    rows.append(np.concatenate([full,cor,np.ravel(F)]))
np.save(f's5_{seed}.npy',np.array(rows))
