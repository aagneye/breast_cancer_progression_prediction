"""SD of a single model's score: per stratum, public, private, gap."""
import numpy as np, simlib as L, json, sys
from concurrent.futures import ProcessPoolExecutor
cal=json.load(open('calib.json')); R=10000
def run(a):
    er,C,seed=a; k=cal[str(er)]; r=L.r_of(C,k['rs'],k['Cs']); rng=np.random.default_rng(seed); out={}
    for nm,n in L.SIZES.items():
        x=np.empty(R)
        for i in range(R):
            u,ev=L.draw(rng,n,k['cmax']); x[i]=L.cidx(r*u+np.sqrt(1-r*r)*rng.standard_normal(n),ev)
        out[nm]=x
    return er,C,out
if __name__=='__main__':
    jobs=[(er,C,int(er*1000+C*100)) for er in (.35,.5,.65) for C in (.6,.65,.7,.75,.82)]
    res={}
    with ProcessPoolExecutor(6) as ex:
        for er,C,o in ex.map(run,jobs):
            pub=.5*(o['pub_reg']+o['pub_tri']); pri=.5*(o['priv_reg']+o['priv_tri'])
            res[f'{er}_{C}']={**{k:float(v.std()) for k,v in o.items()},'public':float(pub.std()),'private':float(pri.std()),'gap':float((pub-pri).std())}
            print(er,C,{k:round(v,4) for k,v in res[f'{er}_{C}'].items()},flush=True)
    json.dump(res,open('s1.json','w'),indent=1); print('MC rel. error of each SD ~',round(1/(2*R)**.5,4))
    v=lambda e,c,n:res[f'{e}_{c}'][n]**2
    for e in (.35,.5,.65): print('mixed reg C .65 / trial C .82, er',e,'public SD',round(.5*(v(e,.65,'pub_reg')+v(e,.82,'pub_tri'))**.5,4),'private SD',round(.5*(v(e,.65,'priv_reg')+v(e,.82,'priv_tri'))**.5,4))
