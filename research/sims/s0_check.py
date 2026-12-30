import numpy as np, simlib as L, json, time
from lifelines.utils import concordance_index
rng=np.random.default_rng(0); cal={}
for er in (.35,.5,.65):
    t=time.time(); cm,rs,Cs=L.calibrate(er); cal[er]=dict(cmax=cm,rs=rs.tolist(),Cs=Cs.tolist())
    print(er,'cmax',round(cm,3),'oracle-ish C(r=.98)',round(Cs[-1],3),{c:round(L.r_of(c,rs,Cs),3) for c in (.6,.65,.7,.75,.8)},round(time.time()-t,1),'s')
json.dump(cal,open('calib.json','w'))
# same model r=0.5 under different censoring
print('C-limit of one fixed model by event rate:',{r:[round(float(np.interp(r,cal[e]['rs'],cal[e]['Cs'])),4) for e in cal] for r in (.3,.5,.7,.98)})
# check against lifelines
for k in range(5):
    n=300; cm=cal[.5]['cmax']; u=rng.standard_normal(n); t=rng.exponential(size=n)*np.exp(-2*u); c=rng.uniform(.3,1,n)*cm
    y=np.minimum(t,c); ev=t<=c; z=.5*u+.86*rng.standard_normal(n); o=np.argsort(y)
    print(round(concordance_index(y,-z,ev),10)==round(L.cidx(z[o],ev[o]),10),end=' ')
# check true C against mean of finite-sample C
cm,rs,Cs=cal[.5]['cmax'],cal[.5]['rs'],cal[.5]['Cs']; r=L.r_of(.7,rs,Cs); x=[]
for _ in range(3000):
    u,ev=L.draw(rng,600,cm); x.append(L.cidx(r*u+np.sqrt(1-r*r)*rng.standard_normal(600),ev))
print('\nmean C',np.mean(x),'+-',np.std(x)/3000**.5,'target .70')
