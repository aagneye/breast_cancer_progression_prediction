import numpy as np
Z=np.load("lbfr_policy_arrays.npz")
priors={"planned (mean +0.006)":{-0.02:.05,-0.01:.15,0.0:.30,0.01:.25,0.02:.15,0.03:.10},
        "neutral (mean 0)":{-0.02:.10,-0.01:.20,0.0:.40,0.01:.20,0.02:.10},
        "exploratory (mean -0.006)":{-0.03:.10,-0.02:.15,-0.01:.25,0.0:.30,0.01:.15,0.02:.05}}
def scen(rho,d):
    a=Z[f"{rho}_{float(abs(d))}"]; cA,cB,cM=a
    if d<0: cA,cB=cB,cA
    tA,tB,tM=cA.mean(),cB.mean(),cM.mean()
    return cA,cB,cM,0.0,tB-tA,tM-tA
for rho in (0.8,0.9,0.95):
    z=Z[f"{rho}_0.0"]; sB=(z[1]-z[0]).std(); sM=(z[2]-z[0]).std()
    print(f"\n### rho {rho}: SE(B-A)={sB:.4f} SE(blend-A)={sM:.4f}; true blend gain at delta 0/.01/.02/.03 = "+", ".join(f"{scen(rho,d)[5]*1000:+.1f}" for d in (0,0.01,0.02,0.03))+" ; at -.01/-.02/-.03 = "+", ".join(f"{scen(rho,d)[5]*1000:+.1f}" for d in (-0.01,-0.02,-0.03)))
    rules={
     "always B":lambda dB,dM: np.full(dB.shape,2),
     "always blend":lambda dB,dM: np.full(dB.shape,1),
     "B if d>0":lambda dB,dM: np.where(dB>0,2,0),
     "B if d>0.5SE":lambda dB,dM: np.where(dB>0.5*sB,2,0),
     "B if d>1SE":lambda dB,dM: np.where(dB>sB,2,0),
     "B if d>2SE":lambda dB,dM: np.where(dB>2*sB,2,0),
     "3-zone on B only: B if d>1SE, A if d<-1SE, else blend (blend not submitted)":lambda dB,dM: np.where(dB>sB,2,np.where(dB<-sB,0,1)),
     "3-zone on B only, 0.5SE edges":lambda dB,dM: np.where(dB>0.5*sB,2,np.where(dB<-0.5*sB,0,1)),
     "blend if blend>A":lambda dB,dM: np.where(dM>0,1,0),
     "blend if blend>A by 1SE_blend":lambda dB,dM: np.where(dM>sM,1,0),
     "best public of A, blend, B":lambda dB,dM: np.where((dB>0)&(dB>=dM),2,np.where(dM>0,1,0)),
     "B if d>1.5SE; else blend if blend>A; else A":lambda dB,dM: np.where(dB>1.5*sB,2,np.where(dM>0,1,0)),
    }
    for pname,pw in priors.items():
        print(f"-- prior {pname}")
        for rname,rule in rules.items():
            tg=0; sg=0; pc=0
            for d,w in pw.items():
                cA,cB,cM,gA,gB,gM=scen(rho,d)
                dB=cB-cA; dM=cM-cA; ch=rule(dB,dM)
                true=np.where(ch==2,gB,np.where(ch==1,gM,0.0)); shown=np.where(ch==2,dB,np.where(ch==1,dM,0.0))
                tg+=w*true.mean(); sg+=w*shown.mean(); pc+=w*(ch!=0).mean()
            print(f"   {rname:78s} true {tg*1000:+6.2f}  shown {sg*1000:+6.2f}  optimism {(sg-tg)*1000:+6.2f}  P(change) {pc:.2f}")
