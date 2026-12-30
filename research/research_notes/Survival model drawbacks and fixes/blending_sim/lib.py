import numpy as np, warnings
from scipy.stats import norm, rankdata
from scipy.optimize import minimize
from sklearn.kernel_approximation import Nystroem
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.ensemble import ExtraTreesRegressor
import xgboost as xgb
warnings.filterwarnings("ignore")
P=60

def make_world(seed, q_nonlin, sigma_f, decay=0.7):
    rng=np.random.default_rng(seed)
    beta=(np.arange(1,P+1)**-decay)*rng.choice([-1,1],P); beta=beta[rng.permutation(P)]
    prev=rng.uniform(0.05,0.5,36)
    nl=dict(a=rng.normal(0,1,5), idx=rng.permutation(24)[:6], bidx=24+rng.permutation(36)[:3], thr=rng.normal(0,0.5))
    w=dict(beta=beta,prev=prev,nl=nl,q=q_nonlin,sig=sigma_f)
    X=draw_X(w,rng,20000); lin=Xs(w,X)@beta; g=nonlin(w,X)
    w.update(lm=lin.mean(),ls=lin.std(),gm=g.mean(),gs=g.std())
    f=truef(w,X); u=rng.uniform(size=len(f)); T=(-np.log(u)*np.exp(-f))**(1/1.3)
    # censoring: uniform(0,cmax) with cmax tuned to give ~47% censored
    lo,hi=0.1,200.
    for _ in range(40):
        mid=np.sqrt(lo*hi); cens=(rng.uniform(0,mid,len(T))<T).mean()
        if cens>0.47: lo=mid
        else: hi=mid
    w['cmax']=mid
    return w
def draw_X(w,rng,n):
    Z=rng.normal(size=(n,24)); blk=rng.normal(size=(n,6)).repeat(4,1)
    Xc=np.sqrt(0.5)*Z+np.sqrt(0.5)*blk
    Xb=(rng.uniform(size=(n,36))<w['prev']).astype(float)
    return np.hstack([Xc,Xb])
def Xs(w,X):
    S=X.copy(); p=w['prev']; S[:,24:]=(X[:,24:]-p)/np.sqrt(p*(1-p)); return S
def nonlin(w,X):
    a=w['nl']['a']; i=w['nl']['idx']; b=w['nl']['bidx']
    return (a[0]*(X[:,i[0]]>w['nl']['thr'])+a[1]*X[:,i[1]]*X[:,i[2]]+a[2]*np.abs(X[:,i[3]])
            +a[3]*X[:,b[0]]*X[:,i[4]]+a[4]*X[:,b[1]]*X[:,b[2]]*3)
def truef(w,X):
    lin=(Xs(w,X)@w['beta']-w['lm'])/w['ls']; g=(nonlin(w,X)-w['gm'])/w['gs']
    return w['sig']*(np.sqrt(1-w['q'])*lin+np.sqrt(w['q'])*g)
def draw(w,rng,n):
    X=draw_X(w,rng,n); f=truef(w,X)
    T=(-np.log(rng.uniform(size=n))*np.exp(-f))**(1/1.3); Cc=rng.uniform(0,w['cmax'],n)
    t=np.minimum(T,Cc); e=(T<=Cc).astype(int)
    return X,t,e,f

def harrell(t,e,risk):
    o=np.argsort(t); t=t[o]; e=e[o].astype(bool); r=risk[o]
    n=len(t); num=0.; den=0.
    idx=np.where(e)[0]
    R=r[None,:]; 
    # chunked to limit memory
    for ch in np.array_split(idx,max(1,len(idx)//400)):
        if len(ch)==0: continue
        M=np.arange(n)[None,:]>ch[:,None]
        d=r[ch][:,None]-R
        num+=((d>0)&M).sum()+0.5*((d==0)&M).sum(); den+=M.sum()
    return num/den
def nscore(x):
    return norm.ppf((rankdata(x)-0.5)/len(x))

# ---------- members: each returns a function predict(Xnew)->risk (higher = earlier progression)
def std_fit(X):
    m=X.mean(0); s=X.std(0); s[s<1e-9]=1; return m,s
def cox_ridge(X,t,e,alpha,iters=15):
    o=np.argsort(-t,kind="stable"); X=X[o]; ev=e[o].astype(bool); p=X.shape[1]; b=np.zeros(p)
    for _ in range(iters):
        w=np.exp(np.clip(X@b,-15,15)); S0=np.cumsum(w)
        M=(np.cumsum(X*w[:,None],0)/S0[:,None])[ev]
        L=np.cumsum((ev/S0)[::-1])[::-1]
        g=X[ev].sum(0)-M.sum(0)-alpha*b
        H=(X*(w*L)[:,None]).T@X-M.T@M; H[np.diag_indices(p)]+=alpha
        step=np.linalg.solve(H,g); b=b+step
        if np.abs(step).max()<1e-6: break
    return b
def m_cox(X,t,e,seed=0,alpha=150.):
    m,s=std_fit(X); b=cox_ridge((X-m)/s,t,e,alpha)
    return lambda Z: ((Z-m)/s)@b
def m_pair(X,t,e,seed=0,npairs=30000,Creg=0.002,ncomp=150):
    rng=np.random.default_rng(seed); m,s=std_fit(X); Xz=(X-m)/s
    ny=Nystroem(kernel='poly',degree=2,gamma=1.0/X.shape[1],coef0=1,n_components=ncomp,random_state=seed).fit(Xz)
    F=ny.transform(Xz); fm,fs=std_fit(F); F=(F-fm)/fs
    ev=np.where(e==1)[0]; i=rng.choice(ev,npairs*3); j=rng.integers(0,len(t),npairs*3)
    ok=t[i]<t[j]; i=i[ok][:npairs]; j=j[ok][:npairs]
    D=F[i]-F[j]; y=np.ones(len(i)); flip=rng.uniform(size=len(i))<0.5; D[flip]*=-1; y[flip]=0
    lr=LogisticRegression(C=Creg,fit_intercept=False,max_iter=300).fit(D,y); wv=lr.coef_[0]
    return lambda Z: ((ny.transform((Z-m)/s)-fm)/fs)@wv
def rmst_pseudo(t,e,tau):
    n=len(t); o=np.argsort(t,kind="stable"); ts=t[o]; d=e[o].astype(float); nr=n-np.arange(n)
    def rm(F):  # F: (..., n) KM factors per sorted obs -> RMST at tau
        S=np.cumprod(F,-1); tt=np.minimum(ts,tau); dt=np.diff(np.concatenate([[0],tt,[tau]]))
        Sfull=np.concatenate([np.ones(S.shape[:-1]+(1,)),S],-1)
        return (Sfull*dt).sum(-1)
    f_all=1-d/nr; theta=rm(f_all)
    nr1=np.maximum(nr-1,1); f_less=1-d/nr1
    j=np.arange(n)[None,:]; i=np.arange(n)[:,None]
    F=np.where(j<i,f_less[None,:],np.where(j==i,1.0,f_all[None,:]))
    th_i=rm(F); ps=n*theta-(n-1)*th_i
    out=np.empty(n); out[o]=ps; return out
def m_rmst(X,t,e,seed=0,alpha=300.,ntree=200,leaf=10):
    tau=np.quantile(t,0.9); y=rmst_pseudo(t,e,tau); m,s=std_fit(X)
    rg=Ridge(alpha=alpha).fit((X-m)/s,y)
    et=ExtraTreesRegressor(n_estimators=ntree,min_samples_leaf=leaf,max_features=0.33,random_state=seed,n_jobs=1).fit(X,y)
    p1=rg.predict((X-m)/s); p2=et.predict(X); a1,b1=p1.mean(),p1.std(); a2,b2=p2.mean(),p2.std()
    return lambda Z: -(((rg.predict((Z-m)/s)-a1)/b1)+((et.predict(Z)-a2)/b2))/2
def m_aft(X,t,e,seed=0,rounds=250,eta=0.05,depth=2):
    d=xgb.DMatrix(X); d.set_float_info('label_lower_bound',t); d.set_float_info('label_upper_bound',np.where(e==1,t,np.inf))
    prm=dict(objective='survival:aft',aft_loss_distribution='normal',aft_loss_distribution_scale=1.0,max_depth=depth,eta=eta,
             subsample=0.7,colsample_bynode=0.5,min_child_weight=5,reg_lambda=5,nthread=1,seed=seed,verbosity=0)
    bst=xgb.train(prm,d,rounds)
    return lambda Z: -bst.predict(xgb.DMatrix(Z))
MEMBERS=dict(cox=m_cox,pair=m_pair,rmst=m_rmst,aft=m_aft)

# ---------- stackers on OOF normal scores S (n x k); return weights
def neg_pl(b,S,t,e):
    o=np.argsort(-t,kind="stable"); X=S[o]; ev=e[o].astype(bool)
    eta=X@b; w=np.exp(eta-eta.max()); S0=np.cumsum(w); 
    ll=(eta[ev]-eta.max()-np.log(S0[ev])).sum()
    M=(np.cumsum(X*w[:,None],0)/S0[:,None])[ev]; g=X[ev].sum(0)-M.sum(0)
    return -ll,-g
def w_cox(S,t,e,nonneg=True):
    k=S.shape[1]; r=minimize(neg_pl,np.ones(k)*0.1,args=(S,t,e),jac=True,method='L-BFGS-B',bounds=[(0,None)]*k if nonneg else None)
    return r.x
def w_pair(S,t,e,seed=0,npairs=50000):
    rng=np.random.default_rng(seed); ev=np.where(e==1)[0]; i=rng.choice(ev,npairs*3); j=rng.integers(0,len(t),npairs*3)
    ok=t[i]<t[j]; D=S[i[ok][:npairs]]-S[j[ok][:npairs]]
    def f(b):
        z=D@b; return np.logaddexp(0,-z).mean(), -(D*(1/(1+np.exp(z)))[:,None]).mean(0)
    k=S.shape[1]; return minimize(f,np.ones(k)*0.1,jac=True,method='L-BFGS-B',bounds=[(0,None)]*k).x
def simplex_grid(k,step=0.1):
    m=int(round(1/step)); out=[]
    def rec(pre,left):
        if len(pre)==k-1: out.append(pre+[left]); return
        for a in range(left+1): rec(pre+[a],left-a)
    rec([],m); return np.array(out)/m
def w_grid(S,t,e,G):
    cs=[harrell(t,e,S@g) for g in G]; return G[int(np.argmax(cs))]
def w_caruana(S,t,e,steps=25):
    k=S.shape[1]; cnt=np.zeros(k); cur=np.zeros(len(t))
    for it in range(steps):
        cs=[harrell(t,e,(cur+S[:,j])/(it+1)) for j in range(k)]; j=int(np.argmax(cs)); cnt[j]+=1; cur+=S[:,j]
    return cnt/cnt.sum()
