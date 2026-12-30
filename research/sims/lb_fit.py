import csv,numpy as np,sys
from scipy.stats import norm,mannwhitneyu
R=list(csv.DictReader(open(sys.argv[1],encoding='utf-8-sig'))); s=np.array([float(r['Score']) for r in R]); c=np.array([int(r['SubmissionCount']) for r in R]); n=len(s)
for th in (.725,.735,.745,.755,.775,.815): print('>=',th,(s>=th).sum(),end='; ')
# gaussian fitted to binned counts .68-.74 by ML on truncated range
from scipy.optimize import minimize
b=np.round(np.arange(.68,.745,.01),2); k=np.array([(np.abs(s-x)<.001).sum() for x in b])
def nll(p):
    pr=norm.cdf(b+.005,p[0],np.exp(p[1]))-norm.cdf(b-.005,p[0],np.exp(p[1])); return -(k*np.log(pr/pr.sum())).sum()
m,ls=minimize(nll,[.705,-4.3],method='Nelder-Mead').x; sd=np.exp(ls); N=k.sum()/(norm.cdf(.745,m,sd)-norm.cdf(.675,m,sd))
print('\nfit mean',round(m,4),'sd',round(sd,4),'N',round(N),'counts',dict(zip(b,k)),'fitted',(N*(norm.cdf(b+.005,m,sd)-norm.cdf(b-.005,m,sd))).round(0))
for th in (.735,.745,.755,.775,.815): print('expected >=',th,f'{N*norm.sf(th,m,sd):.2g}','z',round((th-m)/sd,1),end='; ')
mx=np.sort(rng.normal(m,sd,(2000,int(N))),1)[:,-1] if (rng:=np.random.default_rng(1)) else 0
print('\nexpected best of crowd',mx.mean().round(4),'99.9%',np.quantile(mx,.999).round(4))
hi=s>=.775; act=(c>=10)&~hi
print('top8 counts',sorted(c[hi]),'median',np.median(c[hi]),'| all median',np.median(c),'| active(>=10) others n',act.sum(),'median',np.median(c[act]),'MWU vs active p',round(mannwhitneyu(c[hi],c[act]).pvalue,3),'| teams with >=25 subs',(c>=25).sum(),'their median score',np.median(s[c>=25]),'max',s[c>=25].max(),'| share of teams with >=15 subs that are >=.775:',(hi&(c>=15)).sum(),'/',(c>=15).sum())
