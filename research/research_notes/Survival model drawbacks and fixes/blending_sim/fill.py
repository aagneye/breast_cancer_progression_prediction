import json, re, sys, numpy as np
rows=[json.loads(l) for l in open('results.jsonl')]
names=['cox','pair','rmst','aft']
W={'L':[r for r in rows if r['world']=='L'],'N':[r for r in rows if r['world']=='N'],'P':rows}
def g(rs,k): return np.array([r[k] for r in rs])
def series(rs,key):
    if key=='gain_mean': return g(rs,'blend_full')-np.mean([g(rs,m+'_full') for m in names],0)
    if key=='gain_best':
        b=max(names,key=lambda m:g(rs,m+'_full').mean()); return g(rs,'blend_full')-g(rs,b+'_full')
    if key=='oofgain': return g(rs,'stack_grid_oofC')-g(rs,'equal_oofC')
    if key=='cvbias': return g(rs,'cv_blend')-g(rs,'blend_full')
    if key=='bagvs80': return g(rs,'blend_bag20')-g(rs,'blend_sub1')
    if key.startswith('stackbag_'): return g(rs,key)-g(rs,'blend_bag20')
    if key.startswith('stack_') or key.startswith('blend_'): return g(rs,key)-g(rs,'blend_full')
    m=key.split('_')[0]; return g(rs,key)-g(rs,m+'_full')
def d(rs,key): x=series(rs,key); return f"{x.mean():+.4f} (SE {x.std(ddof=1)/np.sqrt(len(x)):.4f})"
def v(rs,key): return f"{series(rs,key).mean():+.4f}"
def w(rs,key): return f"{100*(series(rs,key)>0).mean():.0f}%"
def c(rs,key):
    k={'blend':'blend_full','oracle':'oracle','corr_mean':'corr_mean','corr_min':'corr_min'}.get(key,key+'_full'); return f"{g(rs,k).mean():.3f}"
def x(rs,key):
    mm=np.mean([g(rs,m+'_full') for m in names],0).mean()
    if key=='meanmember': return f"{mm:.3f}"
    r=np.sin(np.pi*(mm-0.5)); rho=g(rs,'corr_mean').mean(); rb=r/np.sqrt((1+3*rho)/4); return f"{0.5+np.arcsin(rb)/np.pi:.3f}"
def best(rs): return max(names,key=lambda m:g(rs,m+'_full').mean())
def simtable():
    L,N,P=W['L'],W['N'],W['P']; nm={'cox':'Ridge Cox','pair':'Pairwise kernel ranker','rmst':'RMST pseudo-values (ridge + extra-trees)','aft':'XGBoost AFT, depth 2'}
    s="**Table S1. Levels (mean test C of single full-data fits).**\n\n| World | Datasets | Perfect model | Ridge Cox | Pair ranker | RMST model | AFT trees | Equal blend | Blend minus mean member | Blend minus best member | Mean rank correlation between members (lowest pair) |\n|---|---|---|---|---|---|---|---|---|---|---|\n"
    for k,lab in (('L','L: 15% of signal non-linear'),('N','N: 40% of signal non-linear')):
        rs=W[k]; s+=f"| {lab} | {len(rs)} | {c(rs,'oracle')} | {c(rs,'cox')} | {c(rs,'pair')} | {c(rs,'rmst')} | {c(rs,'aft')} | {c(rs,'blend')} | {d(rs,'gain_mean')} | {d(rs,'gain_best')} ({nm[best(rs)]}) | {c(rs,'corr_mean')} ({c(rs,'corr_min')}) |\n"
    s+="\n**Table S2. Variance reduction: change in test C against the same member fitted once on all 1,146 patients (both worlds pooled, paired differences, SE in brackets).**\n\n| Model | One fit on 80% | 5 fits on 80% subsamples, averaged | 20 fits on 80% subsamples, averaged | Full fit averaged with the 20-fit bag | 20 bootstrap fits, averaged | 20 seeds on the full data, averaged |\n|---|---|---|---|---|---|---|\n"
    for m in names:
        s+=f"| {nm[m]} | {d(P,m+'_sub1')} | {d(P,m+'_bag5')} | {d(P,m+'_bag20')} | {d(P,m+'_fullbag')} | {d(P,m+'_boot20') if m in ('cox','aft') else 'not run'} | {d(P,'aft_seed20') if m=='aft' else 'not run'} |\n"
    s+=f"| **Equal blend of the four** | {d(P,'blend_sub1')} | {d(P,'blend_bag5')} | {d(P,'blend_bag20')} | {d(P,'blend_fullbag')} | not run | {d(P,'blend_seedaft')} (only the AFT member seed-bagged) |\n"
    s+="\n**Table S3. Ways of combining the four full-data members: change in test C against the equal average of normal scores (paired, SE in brackets).** Weights were learned on out-of-fold predictions from 4 x 5-fold CV unless stated.\n\n| Combination | World L | World N | Pooled | Datasets where it beat equal weights (pooled) | SD of a weight across datasets (mean over the four members) |\n|---|---|---|---|---|---|\n"
    lab=[('blend_rank','Average of ranks (equal weights)'),('blend_rawz','Average of z-scored raw outputs (equal weights)'),
         ('stack_cox_nn','Cox partial likelihood on the four scores, weights >= 0'),('stack_cox_unc','Cox partial likelihood, weights unconstrained'),
         ('stack_cox_nn_1rep','Cox partial likelihood, weights >= 0, OOF from a single 5-fold pass'),('stack_pair_nn','Pairwise logistic loss, weights >= 0'),
         ('stack_grid','Direct C maximisation over a weight grid (steps of 0.1)'),('stack_caruana','Caruana greedy selection with replacement, 25 steps'),
         ('stack_best_single','Pick the single member with best OOF C (discrete super learner)'),('stack_shrunk','Half-way between equal and the non-negative Cox weights'),
         ('stack_oracle_w','Best grid weights chosen on the test set itself (not achievable; upper bound)')]
    for k,l in lab:
        if k.startswith('stack_'):
            Wt=np.array([r['w_'+k[6:]] for r in P]); sd=f"{Wt.std(0).mean():.2f}"
        else: sd='n/a'
        s+=f"| {l} | {d(L,k)} | {d(N,k)} | {d(P,k)} | {w(P,k)} | {sd} |\n"
    s+=f"\nApparent gain of the grid-search weights over equal weights on the out-of-fold predictions they were tuned on: {d(P,'oofgain')}. True gain of the same weights on fresh patients: {d(P,'stack_grid')}."
    return s
def rep(mo):
    t=mo.group(1)
    if t=='SIMTABLE': return simtable()
    p=t.split('.')
    if p[1]=='n': return str(len(W[p[0]]))
    f={'d':d,'v':v,'w':w,'c':c,'x':x}[p[1]]; return f(W[p[0]],'.'.join(p[2:]))
src=open(sys.argv[1],encoding='utf-8').read()
out=re.sub(r'@@([A-Za-z0-9_.]+)@@',rep,src)
open(sys.argv[2],'w',encoding='utf-8',newline='\n').write(out)
print('filled; datasets:',len(rows),'remaining tokens:',len(re.findall('@@',out)))
