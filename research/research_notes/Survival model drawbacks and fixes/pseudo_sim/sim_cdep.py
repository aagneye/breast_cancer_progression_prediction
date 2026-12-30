"""Lean synthetic check: do pseudo-values built on one pooled Kaplan-Meier lose ranking accuracy when
censoring depends on the covariates, and does stratifying the Kaplan-Meier on a fitted censoring score help?"""
import sys, numpy as np
cdep = float(sys.argv[1]); nrep = int(sys.argv[2])
sys.argv = ['sim.py', '1.0', '1', str(cdep), 'x.npz', '1.4']
import sim
from sim import *
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import Ridge

def fit2(Xtr, Y, Xte, seed):
    Yz = (Y - Y.mean(0)) / Y.std(0)
    r = Ridge(alpha=300.0).fit(Xtr, Yz).predict(Xte).mean(1)
    f = ExtraTreesRegressor(200, min_samples_leaf=12, max_features=0.35, n_jobs=2, random_state=seed).fit(Xtr, Yz).predict(Xte).mean(1)
    return -(nscore(r) + nscore(f)) / 2, -r

rows = []; H3 = (365.0, 730.0, 1095.0)
for seed in range(nrep):
    rng = np.random.default_rng(1000 + seed); W = make_world(rng)
    _, _, ref = lin_pred(make_X(20000, rng, W), W)
    Xtr, t, e, zE, _ = gen(NTR, rng, W, ref); Xte, tt, ee, _, _ = gen(2500, rng, W, ref)
    mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-9; Ztr, Zte = (Xtr - mu) / sd, (Xte - mu) / sd
    sc = {}
    sc['cox'] = Zte @ cox_ridge(Ztr, t, e, 30.0)
    bc = cox_ridge(Ztr, t, ~e, 100.0); cs = Ztr @ bc
    P = pv_rmst_ij(t, e, H3); sc['rmst_pooledKM'], sc['rmst_pooledKM_ridge'] = fit2(Ztr, P, Zte, seed)
    for ns in (3, 5):
        strat = np.digitize(cs, np.quantile(cs, np.arange(1, ns) / ns)); Ps = np.empty_like(P)
        for q in range(ns):
            Ps[strat == q] = pv_rmst_ij(t[strat == q], e[strat == q], H3)
        sc[f'rmst_strat{ns}'], sc[f'rmst_strat{ns}_ridge'] = fit2(Ztr, Ps, Zte, seed)
    strat = np.digitize(zE, np.quantile(zE, [1 / 3, 2 / 3])); Ps = np.empty_like(P)
    for q in range(3):
        Ps[strat == q] = pv_rmst_ij(t[strat == q], e[strat == q], H3)
    sc['rmst_strat3_oracle'], _ = fit2(Ztr, Ps, Zte, seed)
    res, sh = c_parts(tt, ee, sc)
    # how predictable is censoring? C of the fitted censoring score for censoring times on the test set
    cres, _ = c_parts(tt, ~ee, {'c': Zte @ bc})
    rows.append([res[k] for k in sc] + [[cres['c'][0], e.mean(), np.median(t[~e]), sh[0]]])
    names = list(sc)
A = np.array([r[:-1] for r in rows]); ex = np.array([r[-1] for r in rows])
print(f"CDEP={cdep} reps={nrep} censoring-model test C={ex[:,0].mean():.3f} events={ex[:,1].mean():.3f} median censored follow-up={ex[:,2].mean():.0f} yr1 pair share={ex[:,3].mean():.3f}")
j0 = names.index('rmst_pooledKM')
for j, n in enumerate(names):
    d = A[:, j, :] - A[:, j0, :]
    print(f"{n:24s} C_all {A[:,j,0].mean():.4f} yr1 {A[:,j,1].mean():.4f} yr2 {A[:,j,2].mean():.4f} later {A[:,j,3].mean():.4f} | d_all_vs_pooled {d[:,0].mean():+.4f} (se {d[:,0].std(ddof=1)/np.sqrt(nrep):.4f}) d_later {d[:,3].mean():+.4f} (se {d[:,3].std(ddof=1)/np.sqrt(nrep):.4f})")
