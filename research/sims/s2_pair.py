"""Difference between two correlated models on public, private, 5-fold CV, 5x5-fold CV. Predictions are fixed
(no refitting), so the CV columns are a lower bound on real CV noise; see s5 for refitting."""
import numpy as np, simlib as L, json, sys, time
from concurrent.futures import ProcessPoolExecutor
cal=json.load(open('calib.json')); RHO=(.8,.9,.95,.99); DEL=(0.,.005,.01,.02)
def run(a):
    er,C,seed,secs,docv=a; k=cal[str(er)]; r1=L.r_of(C,k['rs'],k['Cs']); rng=np.random.default_rng(seed)
    prm=[(rho,d,L.r_of(C+d,k['rs'],k['Cs'])) for rho in RHO for d in DEL]
    def models(n):
        u,ev=L.draw(rng,n,k['cmax']); e0=rng.standard_normal(n); e1=rng.standard_normal(n)
        Z=[r1*u+np.sqrt(1-r1*r1)*e0]+[L.partner(rng,u,e0,r1,r2,rho,e1) for rho,d,r2 in prm]
        return np.array(Z,dtype=np.float32),ev
    rows={nm:[] for nm in list(L.SIZES)+['cv5','cv25']}; t=time.time()
    while time.time()-t<secs:
        for nm,n in L.SIZES.items(): rows[nm].append(L.cidx_multi(*models(n)))
        if docv:
            Z,ev=models(1146); f=[]
            for rep in range(5):
                fold=rng.permutation(1146)%5; f.append(np.mean([L.cidx_multi(Z[:,fold==j],ev[fold==j]) for j in range(5)],0))
            rows['cv5'].append(f[0]); rows['cv25'].append(np.mean(f,0))
    return er,C,{k:np.array(v) for k,v in rows.items() if v}
if __name__=='__main__':
    secs=float(sys.argv[1]); jobs=[(.35,.65,1,secs,1),(.5,.65,2,secs,1),(.65,.65,3,secs,1),(.5,.72,4,secs,1),(.5,.65,5,secs,1),(.5,.80,6,secs,0)]
    D={}
    with ProcessPoolExecutor(6) as ex:
        for er,C,o in ex.map(run,jobs):
            D.setdefault((er,C),[]).append(o)
    res={}
    for (er,C),L_ in D.items():
        o={k:np.concatenate([x[k] for x in L_]) for k in L_[0]}
        pub=.5*(o['pub_reg']+o['pub_tri']); pri=.5*(o['priv_reg']+o['priv_tri']); o['public']=pub;o['private']=pri
        print(f'\n== event rate {er}, base C {C}, reps {len(pub)}, cv reps {len(o.get("cv5",[]))}')
        print('SD of difference (delta=0):'); 
        for i,rho in enumerate(RHO):
            j=1+i*4; sd={k:float((v[:,j]-v[:,0]).std()) for k,v in o.items()}; res[f'sd_{er}_{C}_{rho}']=sd
            print(' rho',rho,{k:round(v,4) for k,v in sd.items()})
        print('P(better model wins) and rounded-LB outcomes:')
        for i,rho in enumerate(RHO):
            for q,d in enumerate(DEL[1:],1):
                j=1+i*4+q; w={}
                for k in ('public','private','cv5','cv25','pub_reg','pub_tri'):
                    if k in o: x=o[k][:,j]-o[k][:,0]; w[k]=float((x>0).mean()+.5*(x==0).mean())
                rd=np.round(pub[:,j],2)-np.round(pub[:,0],2); w['LB_up']=float((rd>.001).mean()); w['LB_same']=float((abs(rd)<.001).mean()); w['LB_down']=float((rd<-.001).mean())
                res[f'p_{er}_{C}_{rho}_{d}']=w; print(' rho',rho,'d',d,{k:round(v,3) for k,v in w.items()})
    json.dump(res,open('s2.json','w'),indent=1)
