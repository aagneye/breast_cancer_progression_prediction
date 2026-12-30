"""Choosing among K candidate submissions. Normal approximation with SDs from s2/s5 (event rate .5)."""
import numpy as np
rng=np.random.default_rng(5); R=40000
cR,cT,cCV,pR,pT=.0437,.0575,.023,.0322,.0415  # SD of a difference = c*sqrt(1-rho): public reg, public tri, 5x5 CV (refit), private reg, private tri
def run(K,rho,tr,tt,g):
    s=np.sqrt((1-rho)/2); N=lambda: rng.standard_normal((R,K))
    a=N(); tR=tr*a; tT=tt*(g*a+np.sqrt(1-g*g)*N())
    cv=tR+s*cCV*N(); sh=rng.uniform(-.005,.005,(R,1))+.72
    pub=np.round(sh+.5*(tR+s*cR*N())+.5*(tT+s*cT*N()),2); priv=.5*(tR+s*pR*N())+.5*(tT+s*pT*N()); tru=.5*(tR+tT)
    X=np.stack([(cv-cv.mean(1,keepdims=True)).ravel(),(pub-pub.mean(1,keepdims=True)).ravel()],1); y=(tru-tru.mean(1,keepdims=True)).ravel()
    b=np.linalg.lstsq(X,y,rcond=None)[0]; tie=1e-7*N(); score=dict(random=N(),CV=cv,LB=pub+tie,blend=b[0]*cv+b[1]*pub)
    ix=np.arange(R); o={}; top={k:np.argsort(-v,1) for k,v in score.items()}
    for k in top: o[k]=tru[ix,top[k][:,0]].mean()
    o['oracle']=tru.max(1).mean()
    two={'2x LB':(top['LB'][:,0],top['LB'][:,1]),'CV+LB':(top['CV'][:,0],np.where(top['LB'][:,0]==top['CV'][:,0],top['LB'][:,1],top['LB'][:,0])),'2x blend':(top['blend'][:,0],top['blend'][:,1]),'2x CV':(top['CV'][:,0],top['CV'][:,1])}
    p={k:np.maximum(priv[ix,i],priv[ix,j]).mean() for k,(i,j) in two.items()}; p['1x blend']=priv[ix,top['blend'][:,0]].mean()
    print(f'K={K} rho={rho} skillSD reg={tr} tri={tt} corr={g} | blend coef per unit: CV {b[0]:.2f}, LB {b[1]:.2f} | true gain of pick:',{k:round(1000*v,1) for k,v in o.items()},'e-3 | realised private, best of two:',{k:round(1000*v,1) for k,v in p.items()},'e-3')
for a in [(30,.9,.006,.015,0),(30,.9,.006,.015,.5),(30,.9,.006,.03,0),(30,.9,.01,.005,.5),(30,.95,.004,.01,.3),(100,.9,.006,.015,.3),(30,.8,.01,.03,.3)]: run(*a)
print('MC SE of gains ~',round(1000*.012/R**.5,3),'e-3')
# weight of LB vs CV on the registry half, one study changed at a time, incl. rounding of two displayed scores
for rho in (.8,.9,.95,.99):
    q=np.sqrt(1-rho); rd=np.sqrt(2)*.01/np.sqrt(12); sp=np.hypot(cR*q,2*rd); w=(cCV*q)**2/((cCV*q)**2+sp**2)
    st=np.hypot(cT*q,2*rd); print('rho',rho,'SE cv diff',round(cCV*q,4),'SE public reg C diff incl rounding',round(sp,4),'-> LB weight registry',round(w,2),'| SE public tri C diff',round(st,4),'= LB units',round(st/2,4),'shrink factor for true-diff SD .01/.02/.03:',[round(t*t/(t*t+st*st),2) for t in (.01,.02,.03)])
