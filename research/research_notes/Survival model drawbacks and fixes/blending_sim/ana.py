import json, numpy as np, sys
rows=[json.loads(l) for l in open('results.jsonl')]
def tab(rs,label):
    g=lambda k: np.array([r[k] for r in rs]); n=len(rs)
    def d(a,b):
        x=g(a)-(g(b) if isinstance(b,str) else b); return f"{x.mean():+.4f} (SE {x.std(ddof=1)/np.sqrt(n):.4f}, win {100*(x>0).mean():.0f}%)"
    print(f"\n===== world {label}: {n} datasets; oracle C {g('oracle').mean():.4f}; member corr mean {g('corr_mean').mean():.3f} min {g('corr_min').mean():.3f}; sec/dataset {g('sec').mean():.0f}")
    names=['cox','pair','rmst','aft']
    print("member full-fit C:", {m: round(g(m+'_full').mean(),4) for m in names}, " blend_full:", round(g('blend_full').mean(),4))
    mm=np.mean([g(m+'_full') for m in names],0); best=max(names,key=lambda m:g(m+'_full').mean())
    print(" blend - mean member:", d('blend_full',mm), "| blend - best member on average (%s):"%best, d('blend_full',best+'_full'))
    bm=np.max([g(m+'_full') for m in names],0); print(" blend - per-dataset best member (oracle pick):", d('blend_full',bm))
    print("-- per member, paired difference to its own full fit")
    for m in names:
        s=f" {m:5s} sub1(80%): {d(m+'_sub1',m+'_full')} | bag5: {d(m+'_bag5',m+'_full')} | bag20(80% subsamples): {d(m+'_bag20',m+'_full')} | full+bag20: {d(m+'_fullbag',m+'_full')}"
        if m in ('cox','aft'): s+=f" | bootstrap20: {d(m+'_boot20',m+'_full')}"
        if m=='aft': s+=f" | seed20: {d('aft_seed20','aft_full')}"
        print(s)
    for m in names: print(f"   {m}: bag20 vs single 80% fit: {d(m+'_bag20',m+'_sub1')}")
    print("-- blends, paired difference to blend_full (equal weights, normal scores, full fits)")
    for k in ['blend_rank','blend_rawz','blend_sub1','blend_bag5','blend_bag20','blend_fullbag','blend_seedaft']: print(f" {k:14s}: {d(k,'blend_full')}")
    print(" blend_bag20 vs blend_sub1:", d('blend_bag20','blend_sub1'))
    print("-- stacking weights learnt on OOF (4x5-fold), applied to full fits; difference to equal weights")
    for k in ['cox_unc','cox_nn','cox_nn_1rep','pair_nn','grid','caruana','best_single','shrunk','oracle_w']:
        W=np.array([r['w_'+k] for r in rs]); print(f" {k:12s}: {d('stack_'+k,'blend_full')} | on bagged members vs equal bagged: {d('stackbag_'+k,'blend_bag20')} | w mean {np.round(W.mean(0),2)} sd {np.round(W.std(0),2)}")
    print(" apparent OOF gain of grid-search weights over equal:", d('stack_grid_oofC','equal_oofC'), "| true gain:", d('stack_grid','blend_full'))
    print("-- CV estimate vs truth: cv_blend(OOF, 80% fits) - blend_full(test):", d('cv_blend','blend_full'), "| cv_blend - blend_sub1:", d('cv_blend','blend_sub1'))
    x=g('cv_blend')-g('blend_full'); print("   SD of (cv_blend - true):", round(x.std(ddof=1),4))
for wn in ('L','N'): tab([r for r in rows if r['world']==wn],wn)
tab(rows,'pooled')
