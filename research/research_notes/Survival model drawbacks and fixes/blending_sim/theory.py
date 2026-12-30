import numpy as np
from scipy.optimize import curve_fit, least_squares
pi=np.pi
c2r=lambda C: np.sin(pi*(C-0.5))        # bivariate-normal: C = 1/2 + arcsin(r)/pi
r2c=lambda r: 0.5+np.arcsin(r)/pi
# --- 1. blend theory with the measured members
C=np.array([0.641,0.639,0.645,0.648]); r=c2r(C)
print("member r:",np.round(r,4))
for rho in (0.87,0.91,0.95):
    k=4; R=np.full((k,k),rho); np.fill_diagonal(R,1)
    w=np.ones(k)/k
    rb=(w@r)/np.sqrt(w@R@w)
    # optimal weights  w ~ R^-1 r
    wo=np.linalg.solve(R,r); ro=np.sqrt(r@np.linalg.solve(R,r))
    print(f"rho={rho}: equal-blend C={r2c(rb):.4f}  optimal-weight C={r2c(ro):.4f}  opt w={np.round(wo/wo.sum(),2)}  inf-members-limit C={r2c(r.mean()/np.sqrt(rho)):.4f}")
# --- 2. what does a 5th member add?  (mutual corr of existing four = 0.91)
rho=0.91
print("\nGain in blend C from adding a 5th member, equal weights (rows: member C; cols: its corr with the other four)")
cors=[0.95,0.90,0.85,0.80,0.70,0.60,0.50]
print("        "+"  ".join(f"{c:6.2f}" for c in cors))
def blendC(r,R,w=None):
    k=len(r); w=np.ones(k)/k if w is None else w
    return r2c((w@r)/np.sqrt(w@R@w))
R4=np.full((4,4),rho); np.fill_diagonal(R4,1); base=blendC(r,R4)
for C5 in (0.655,0.648,0.640,0.630,0.620,0.600):
    row=[]
    for c in cors:
        R5=np.full((5,5),rho); np.fill_diagonal(R5,1); R5[4,:4]=c; R5[:4,4]=c
        r5=np.append(r,c2r(C5))
        # feasibility: a member with corr c to others cannot have arbitrary r; check PSD of joint with outcome
        J=np.block([[R5,r5[:,None]],[r5[None,:],np.ones((1,1))]])
        ok=np.linalg.eigvalsh(J).min()>-1e-9
        # also optimal 2-way weight between old blend and new member
        best=max(blendC(r5,R5,np.append(np.ones(4)*(1-a)/4,a)) for a in np.linspace(0,0.6,61))
        row.append(f"{blendC(r5,R5)-base:+.4f}/{best-base:+.4f}"+("" if ok else "*"))
    print(f"C5={C5:.3f} "+"  ".join(row))
print("(first number: equal 1/5 weights; second: best weight for the new member; * = combination not jointly possible)")
# --- 3. learning curve
n=np.array([229,458,688,917.]); Cn=np.array([0.618,0.633,0.641,0.647])
# (a) log-linear
A=np.vstack([np.ones(4),np.log2(n)]).T; b=np.linalg.lstsq(A,Cn,rcond=None)[0]
print("\nlog-linear: slope per doubling %.4f ; C(1146)=%.4f ; resid max %.4f"%(b[1],b[0]+b[1]*np.log2(1146),np.abs(A@b-Cn).max()))
# (b) inverse power law C = a - b n^-c
f=lambda n,a,b,c: a-b*n**(-c)
for c0 in (0.3,0.5,1.0):
    try:
        p,_=curve_fit(f,n,Cn,p0=[0.67,0.5,c0],maxfev=20000)
        print("power law p0 c=%.1f -> a(asymptote)=%.4f b=%.3f c=%.3f ; C(1146)=%.4f"%(c0,p[0],p[1],p[2],f(1146,*p)))
    except Exception as e: print("fail",e)
for c in (0.25,0.5,0.75,1.0):
    A=np.vstack([np.ones(4),-n**(-c)]).T; q=np.linalg.lstsq(A,Cn,rcond=None)[0]
    print(" fixed c=%.2f: asymptote=%.4f  C(1146)=%.4f  C(2292)=%.4f  rss=%.2e"%(c,q[0],q[0]-q[1]*1146**(-c),q[0]-q[1]*2292**(-c),((A@q-Cn)**2).sum()))
# (c) Daetwyler-type: r(n) = r_inf * sqrt(n/(n+k))
rn=c2r(Cn)
g=lambda n,rinf,k: rinf*np.sqrt(n/(n+k))
p,cov=curve_fit(g,n,rn,p0=[0.5,300])
print("Daetwyler fit: r_inf=%.4f (C_inf=%.4f)  k=%.0f ; C(1146)=%.4f ; C(917)=%.4f ; resid max (C units) %.4f"%(p[0],r2c(p[0]),p[1],r2c(g(1146,*p)),r2c(g(917,*p)),np.abs(r2c(g(n,*p))-Cn).max()))
print(" C at 2x,4x data:",np.round(r2c(g(np.array([2292,4584.]),*p)),4))
# sensitivity: perturb each point by +-0.005 (roughly the paired SE of a learning-curve point)
rng=np.random.default_rng(0); out=[]
for _ in range(2000):
    Cp=Cn+rng.normal(0,0.004,4)
    try:
        pp,_=curve_fit(g,n,c2r(Cp),p0=[0.5,300],maxfev=5000); 
        if 0<pp[0]<1 and pp[1]>0: out.append([r2c(pp[0]),r2c(g(1146,*pp))-r2c(g(917,*pp))])
    except Exception: pass
out=np.array(out); print(" with noise sd 0.004 on each point: C_inf 10-50-90%%: %s ; gain 917->1146 10-50-90%%: %s (n ok=%d)"%(np.round(np.percentile(out[:,0],[10,50,90]),3),np.round(np.percentile(out[:,1],[10,50,90]),4),len(out)))
