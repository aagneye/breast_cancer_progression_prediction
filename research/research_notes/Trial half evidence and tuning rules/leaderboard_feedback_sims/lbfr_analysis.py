import json, numpy as np
from scipy.stats import norm
from math import sqrt, pi, lgamma, log
rows=[]
for f in ("paired_c.log",):
    for line in open(f):
        if line.startswith("{"): rows.append(json.loads(line))
R={(r["n"],r["rho"],r["gain"]):r for r in rows}
rhos=(0.8,0.9,0.95,0.99)
print("== A. joint public/private, sim")
for d in (0.01,0.02,0.03):
    for rho in rhos:
        a=R.get((121,rho,d)); b=R.get((225,rho,d))
        if a is None: print(d,rho,"n/a"); continue
        print(f"gain {d} rho {rho}: pub>0 {a['p_pos']:.2f} pub>.5SE {a['p_half']:.2f} pub>1SE {a['p_1se']:.2f} pub>2SE {a['p_2se']:.2f} | priv>0 {b['p_pos']:.2f} | both>0 {a['p_pos']*b['p_pos']:.2f} | pub>1SE&priv>0 {a['p_1se']*b['p_pos']:.2f} | wrong-sign both {(1-a['p_pos'])*(1-b['p_pos']):.3f}")
s121={rho:R[(121,rho,0.0)]["sddiff"] for rho in rhos}; s225={rho:R[(225,rho,0.0)]["sddiff"] for rho in rhos}
print("s121",s121,"s225",s225)
print("== normal approx check: P(pub>0)=Phi(d/s)")
for d in (0.01,0.02,0.03):
    print(d,[round(norm.cdf(d/s121[r]),3) for r in rhos],[round(norm.cdf(d/s225[r]),3) for r in rhos])
print("== C. shrinkage kappa, P(theta>0|d), Bayes threshold")
for tau in (0.01,0.02,0.03):
    for rho in rhos:
        s=s121[rho]; k=tau**2/(tau**2+s**2)
        print(f"tau {tau} rho {rho} s {s:.4f} kappa {k:.2f} P(th>0|d=+0.5SE) {norm.cdf(sqrt(k)*0.5):.2f} 1SE {norm.cdf(sqrt(k)):.2f} 1.5SE {norm.cdf(sqrt(k)*1.5):.2f} 2SE {norm.cdf(sqrt(k)*2):.2f} | Bayes thr(mu0=-0.005) {0.005*s*s/tau/tau:.4f} = {0.005*s/tau/tau:.2f} SE ; (mu0=-0.01) {0.01*s/tau/tau:.2f} SE")
print("== D. per-comparison expected true gain / shown gain / P(accept), trial-C units x1000")
def per(mu0,tau,s,t):
    sd=sqrt(tau*tau+s*s); k=tau*tau/sd/sd; z=(t-mu0)/sd
    pa=norm.sf(z); true=mu0*pa+k*sd*norm.pdf(z); shown=mu0*pa+sd*norm.pdf(z)
    return pa,true,shown
for rho in (0.9,0.95,0.8):
    s=s121[rho]
    for tau in (0.01,0.02):
        for mu0 in (0.005,0.0,-0.005,-0.01):
            out=[]
            for m in (-9,0,0.5,1,1.5,2):
                if m==-9: out.append(f"always:{mu0*1000:+.1f}"); continue
                pa,tr,sh=per(mu0,tau,s,m*s); out.append(f"{m}SE: acc {pa:.2f} true {tr*1000:+.2f} shown {sh*1000:+.2f}")
            print(f"rho {rho} tau {tau} mu0 {mu0:+.3f} | "+" | ".join(out))
print("== E. two picks. theta = SD of private score difference (score units)")
def emax_gain(theta,delta):
    if theta<=0: return 0.0
    a=delta/theta; return theta*(norm.pdf(a)-a*norm.sf(a))
for taud in (0.0,0.005,0.01):
    for rho in (0.99,0.95,0.9,0.8):
        sp=0.5*s225[rho]; th=sqrt(sp*sp+taud*taud)
        print(f"tau_d(score) {taud} rho {rho} s_priv(score) {sp:.4f} theta {th:.4f} gain(delta=0) {emax_gain(th,0)*1000:.2f}e-3 ; delta=.002 {emax_gain(th,.002)*1000:.2f} ; .005 {emax_gain(th,.005)*1000:.2f} ; .01 {emax_gain(th,.01)*1000:.2f}")
# tolerance: deficit at which diverse pick (rho 0.8) equals near-copy (rho .99, delta 0)
from scipy.optimize import brentq
for taud_div,taud_copy in ((0.0,0.0),(0.005,0.0),(0.01,0.0),(0.005,0.001),(0.01,0.002)):
    for rho in (0.95,0.9,0.8):
        thc=sqrt((0.5*s225[0.99])**2+taud_copy**2); g0=emax_gain(thc,0)
        thd=sqrt((0.5*s225[rho])**2+taud_div**2)
        dstar=brentq(lambda x: emax_gain(thd,x)-g0,0,0.2)
        print(f"copy(theta {thc:.4f}, gain {g0*1000:.2f}e-3) vs diverse rho {rho} tau_d {taud_div}: theta {thd:.4f} break-even deficit {dstar*1000:.2f}e-3 score")
print("== F. Ladder / bits")
n=121
print("n^-1/3",n**(-1/3),"with log factor k=234:",(log(234*n))**(1/3)*n**(-1/3))
print("bits log2(121!)",lgamma(n+1)/log(2), "log2(225!)",lgamma(226)/log(2))
for K in (5,10,20,40): print("K",K,"sqrt(2 ln(2^K/0.1))",sqrt(2*(K*log(2)+log(10))), "expected max of 2^K iid normals approx sqrt(2 K ln2)",sqrt(2*K*log(2)))
print("null C sd no censoring n=121:",sqrt((2*n+5)/(18*n*(n-1))))
print("== G. grid search vs new knobs (MC)")
rng=np.random.default_rng(1)
N=400000; s=s121[0.9]; sw=s121[0.99]
for tau,tauw in ((0.01,0.003),(0.01,0.006),(0.02,0.006)):
    for m in (1,3,5,9):
        th=rng.normal(0,tau,(N,1))+ (rng.normal(0,tauw,(N,m)) if m>1 else 0)
        common=rng.normal(0,sqrt(max(s*s-sw*sw/2,0)),(N,1)); ind=rng.normal(0,sw/sqrt(2),(N,m))
        d=th+common+ind
        j=d.argmax(1); db=d[np.arange(N),j]; tb=(th if m>1 else np.repeat(th,m,1))[np.arange(N),j]
        for thr in (0.0,1.0):
            acc=db>thr*s
            print(f"tau {tau} tau_w {tauw} m {m} thr {thr}SE: P(acc) {acc.mean():.2f} true/knob {np.where(acc,tb,0).mean()*1000:+.2f} shown/knob {np.where(acc,db,0).mean()*1000:+.2f} true/submission {np.where(acc,tb,0).mean()*1000/m:+.2f}")
