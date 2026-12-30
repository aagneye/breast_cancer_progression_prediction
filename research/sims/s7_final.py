import numpy as np, json
from scipy.stats import norm
rng=np.random.default_rng(3)
for K in (8,27,100,4262,36033):
    m=norm.ppf(rng.random(400000)**(1/K)); print('E max of',K,'normals',m.mean().round(3),'q99',np.quantile(m,.99).round(2))
for er,sd in ((.35,.0126),(.5,.0108),(.65,.009)): print('er',er,'rho .8: P(best of 36033 is >= .085 above median) ~',f'{min(1,36033*norm.sf(.085/sd)):.1g}','correlation needed for E[max of 4262]=.085:',round(1-.2*(.085/3.57/sd)**2,2))
S=json.load(open('s2.json'))
for k,v in S.items():
    if k.startswith('sd_'):
        q=(1-float(k.split('_')[-1]))**.5; print(k,{a:round(b/q,4) for a,b in v.items()})
for rho in (.8,.9,.95):
    q=np.sqrt(1-rho); st=np.hypot(.0575*q,2*np.sqrt(2)*.01/np.sqrt(12))
    for t in (.01,.02): print('trial-only change rho',rho,'prior SD',t,{d:(round(2*d*t*t/(t*t+st*st),4),round(norm.cdf(2*d*t*t/(t*t+st*st)/(t*st/np.hypot(t,st))),2)) for d in (.01,.02,.03)},'(displayed LB change: expected true trial C gain, P(better))')
# implied public trial C for a given composite and registry public C
for comp in (.73,.82): print(comp,{reg:round(2*comp-reg,2) for reg in (.60,.63,.66,.70,.75)})
