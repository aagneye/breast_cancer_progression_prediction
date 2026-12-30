"""Shared helpers for the leaderboard-noise simulations.
Latent model: log hazard = S*u, u~N(0,1). A model's prediction z = r*u + sqrt(1-r^2)*noise,
so r controls its true C. Exponential event times, uniform(0.3,1)*cmax censoring (staggered entry),
cmax calibrated to the wanted event rate. 'True C' = large-sample limit of Harrell's C under that censoring."""
import os
os.environ.setdefault("OMP_NUM_THREADS","1"); os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
import numpy as np
S=2.0
SIZES=dict(pub_reg=201,priv_reg=373,pub_tri=121,priv_tri=225)
_TRI=np.triu(np.ones((1200,1200),bool),1)
def draw(rng,n,cmax,s=S):
    """returns u, event flag, sorted by observed time ascending"""
    u=rng.standard_normal(n); t=rng.exponential(size=n)*np.exp(-s*u); c=rng.uniform(.3,1,n)*cmax
    ev=t<=c; o=np.argsort(np.minimum(t,c)); return u[o],ev[o]
def cidx(z,ev):
    """Harrell C, z and ev sorted by time, no ties in time; higher z = higher risk"""
    n=len(z); m=_TRI[:n,:n][ev]; ze=z[ev]
    den=np.count_nonzero(m)
    return np.count_nonzero((ze[:,None]>z[None,:])&m)/den
def calibrate(er,s=S,N=2_000_000,seed=1):
    """cmax for event rate er, and tables r -> true C from N random pairs (common random numbers)"""
    rng=np.random.default_rng(seed)
    u=rng.standard_normal((N,2)); t=rng.exponential(size=(N,2))*np.exp(-s*u); v=rng.uniform(.3,1,(N,2))
    lo,hi=1e-4,1e4
    for _ in range(45):
        mid=(lo*hi)**.5
        if (t<=v*mid).mean()<er: lo=mid
        else: hi=mid
    c=v*mid; ev=t<=c; y=np.minimum(t,c); first=np.argmin(y,1); ok=ev[np.arange(N),first]
    sg=np.where(first==0,1.,-1.)[ok]; du=((u[:,0]-u[:,1])[ok])*sg
    # given du, P(z_first>z_other)=Phi(r*du/(sqrt(2(1-r^2)))) -> Rao-Blackwellised over the noise
    from scipy.stats import norm
    rs=np.linspace(0,.98,50); C=np.array([norm.cdf(r*du/np.sqrt(2*(1-r*r))).mean() for r in rs])
    return mid,rs,C
def r_of(C,rs,Cs): return float(np.interp(C,Cs,rs))
def partner(rng,u,z0e,r1,r2,rho,e1):
    """prediction with skill r2 and correlation rho with r1*u+sqrt(1-r1^2)*z0e"""
    re=(rho-r1*r2)/np.sqrt((1-r1*r1)*(1-r2*r2))
    if abs(re)>1: return None
    return r2*u+np.sqrt(1-r2*r2)*(re*z0e+np.sqrt(1-re*re)*e1)
def cidx_multi(Z,ev):
    """Z (models, n) sorted by time; mask built once"""
    n=Z.shape[1]; m=_TRI[:n,:n][ev]; den=np.count_nonzero(m); buf=np.empty(m.shape,bool); out=np.empty(len(Z))
    for k,z in enumerate(Z):
        np.greater(z[ev][:,None],z[None,:],out=buf); np.logical_and(buf,m,out=buf); out[k]=np.count_nonzero(buf)/den
    return out
