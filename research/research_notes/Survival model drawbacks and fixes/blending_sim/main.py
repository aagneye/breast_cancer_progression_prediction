import sys, time, json, numpy as np
from multiprocessing import Pool
from lib import *
WORLDS=dict(L=(0.15,0.70,0.4), N=(0.40,0.78,0.5))
R,K,B=4,5,20
def agg(preds): return np.mean([nscore(p) for p in preds],0)
def run(arg):
    wn,rep=arg; q,sig,dec=WORLDS[wn]; t0=time.time()
    w=make_world(2000+rep,q,sig,dec); rng=np.random.default_rng(7000+rep)
    Xte,tte,ete,fte=draw(w,rng,3000); X,t,e,_=draw(w,rng,1146); n=len(t)
    C=lambda r: float(harrell(tte,ete,r)); names=list(MEMBERS); o={'world':wn,'rep':rep,'oracle':C(fte)}
    full={m:MEMBERS[m](X,t,e,seed=0)(Xte) for m in names}
    oof={m:np.zeros((R,n)) for m in names}; fp={m:[] for m in names}
    for r in range(R):
        fold=np.zeros(n,int)
        for ev in (0,1):
            ix=rng.permutation(np.where(e==ev)[0]); fold[ix]=np.arange(len(ix))%K
        for k in range(K):
            tr=fold!=k; va=~tr
            for m in names:
                f=MEMBERS[m](X[tr],t[tr],e[tr],seed=100*r+k+1); oof[m][r,va]=nscore(f(X[va])); fp[m].append(f(Xte))
    boot={m:[] for m in ('cox','aft')}
    for b in range(B):
        ix=rng.integers(0,n,n)
        for m in boot: boot[m].append(MEMBERS[m](X[ix],t[ix],e[ix],seed=500+b)(Xte))
    seeds=[m_aft(X,t,e,seed=900+s)(Xte) for s in range(B)]
    # members
    NS={m:nscore(full[m]) for m in names}; BG={m:agg(fp[m]) for m in names}; B5={m:agg(fp[m][:5]) for m in names}
    for m in names:
        o[f'{m}_full']=C(full[m]); o[f'{m}_sub1']=C(fp[m][0]); o[f'{m}_bag5']=C(B5[m]); o[f'{m}_bag20']=C(BG[m]); o[f'{m}_fullbag']=C(NS[m]+nscore(BG[m]))
    for m in boot: o[f'{m}_boot20']=C(agg(boot[m]))
    o['aft_seed20']=C(agg(seeds))
    # blends
    M=np.column_stack([NS[m] for m in names])
    o['blend_full']=C(M.mean(1)); o['blend_rank']=C(np.mean([rankdata(full[m]) for m in names],0))
    o['blend_rawz']=C(np.mean([(full[m]-full[m].mean())/full[m].std() for m in names],0))
    o['blend_sub1']=C(np.mean([nscore(fp[m][0]) for m in names],0))
    o['blend_bag5']=C(np.mean([nscore(B5[m]) for m in names],0)); o['blend_bag20']=C(np.mean([nscore(BG[m]) for m in names],0))
    o['blend_fullbag']=C(np.mean([nscore(NS[m]+nscore(BG[m])) for m in names],0))
    Mb=np.column_stack([nscore(BG[m]) for m in names])
    o['blend_seedaft']=C((NS['cox']+NS['pair']+NS['rmst']+nscore(agg(seeds)))/4)
    cc=np.corrcoef(M.T); o['corr_mean']=float(cc[np.triu_indices(4,1)].mean()); o['corr_min']=float(cc[np.triu_indices(4,1)].min())
    # stacking
    S=np.column_stack([oof[m].mean(0) for m in names]); S1=np.column_stack([oof[m][0] for m in names])
    o['cv_blend']=float(harrell(t,e,S1.mean(1))); 
    for j,m in enumerate(names): o[f'cv_{m}']=float(harrell(t,e,S1[:,j]))
    G=simplex_grid(4,0.1); ws={}
    ws['cox_unc']=w_cox(S,t,e,False); ws['cox_nn']=w_cox(S,t,e,True); ws['cox_nn_1rep']=w_cox(S1,t,e,True)
    ws['pair_nn']=w_pair(S,t,e); ws['grid']=w_grid(S,t,e,G); ws['caruana']=w_caruana(S,t,e)
    bs=np.zeros(4); bs[int(np.argmax([harrell(t,e,S[:,j]) for j in range(4)]))]=1; ws['best_single']=bs
    wn_=ws['cox_nn']/max(ws['cox_nn'].sum(),1e-12); ws['shrunk']=0.5*wn_+0.5*np.ones(4)/4
    ct=[C(M@g) for g in G]; ws['oracle_w']=G[int(np.argmax(ct))]
    for k_,wv in ws.items():
        o[f'stack_{k_}']=C(M@wv); o[f'w_{k_}']=[float(x) for x in (wv/np.abs(wv).sum() if np.abs(wv).sum()>0 else wv)]
        o[f'stackbag_{k_}']=C(Mb@wv)
    o['stack_grid_oofC']=float(harrell(t,e,S@ws['grid'])); o['equal_oofC']=float(harrell(t,e,S.mean(1)))
    o['sec']=time.time()-t0
    return o
if __name__=='__main__':
    nrep=int(sys.argv[1]); nproc=int(sys.argv[2]); out=sys.argv[3]
    tasks=[(wn,r) for r in range(nrep) for wn in WORLDS]
    with Pool(nproc) as p, open(out,'w') as f:
        for o in p.imap_unordered(run,tasks):
            f.write(json.dumps(o)+'\n'); f.flush()
