"""Lean synthetic check: which horizon set for RMST pseudo-values ranks best (ridge + extra trees, as in our member)."""
import sys, numpy as np
rho = sys.argv[1]; nrep = int(sys.argv[2])
sys.argv = ['sim.py', rho, '1', '0', 'x.npz', '1.4']
import sim
from sim import *
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import Ridge

def fit2(Xtr, Y, Xte, seed, w=None):
    Yz = (Y - Y.mean(0)) / Y.std(0); w = np.ones(Y.shape[1]) / Y.shape[1] if w is None else np.asarray(w) / np.sum(w)
    r = Ridge(alpha=300.0).fit(Xtr, Yz).predict(Xte).reshape(len(Xte), -1) @ w
    f = ExtraTreesRegressor(300, min_samples_leaf=12, max_features=0.35, n_jobs=4, random_state=seed).fit(Xtr, Yz).predict(Xte).reshape(len(Xte), -1) @ w
    return -(nscore(r) + nscore(f)) / 2

SETS = {'cur_365_730_1095': (365, 730, 1095), 'h_730_1095': (730, 1095), 'h_730_1095_1460': (730, 1095, 1460),
        'h_1095_1460_1825': (1095, 1460, 1825), 'h_5_365to1825': (365, 730, 1095, 1460, 1825), 'h_4_730to1825': (730, 1095, 1460, 1825),
        'h_7_180to1825': (180, 365, 545, 730, 1095, 1460, 1825), 'only_730': (730,), 'only_1095': (1095,), 'only_1460': (1460,), 'only_1825': (1825,)}
rows = []
for seed in range(nrep):
    rng = np.random.default_rng(3000 + seed); W = make_world(rng)
    _, _, ref = lin_pred(make_X(20000, rng, W), W)
    Xtr, t, e, _, _ = gen(NTR, rng, W, ref); Xte, tt, ee, _, _ = gen(2500, rng, W, ref)
    mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-9; Ztr, Zte = (Xtr - mu) / sd, (Xte - mu) / sd
    sc = {'cox': Zte @ cox_ridge(Ztr, t, e, 30.0)}
    for nm, hs in SETS.items():
        sc['rmst_' + nm] = fit2(Ztr, pv_rmst_ij(t, e, [float(h) for h in hs]), Zte, seed)
    PS3 = pv_surv_ij(t, e, (365.0, 730.0, 1095.0)); sc['surv_365_730_1095'] = fit2(Ztr, PS3, Zte, seed)
    PS6 = pv_surv_ij(t, e, (180.0, 365.0, 545.0, 730.0, 1095.0, 1460.0)); sc['surv_6t_180to1460'] = fit2(Ztr, PS6, Zte, seed)
    P5 = pv_rmst_ij(t, e, (365.0, 730.0, 1095.0, 1460.0, 1825.0))
    sc['rmst5+surv6_joint'] = fit2(Ztr, np.hstack([P5, PS6]), Zte, seed, w=np.r_[np.ones(5) / 5, np.ones(6) / 6])
    sc['mean(rmst5, surv6)'] = (nscore(sc['rmst_h_5_365to1825']) + nscore(sc['surv_6t_180to1460'])) / 2
    res, sh = c_parts(tt, ee, sc); names = list(sc); rows.append([res[k] for k in sc])
A = np.array(rows); j0 = names.index('rmst_cur_365_730_1095')
print(f"RHO={rho} reps={nrep}")
for j, n in enumerate(names):
    d = A[:, j, :] - A[:, j0, :]
    print(f"{n:26s} C_all {A[:,j,0].mean():.4f} yr1 {A[:,j,1].mean():.4f} yr2 {A[:,j,2].mean():.4f} later {A[:,j,3].mean():.4f} | d_all_vs_cur {d[:,0].mean():+.4f} (se {d[:,0].std(ddof=1)/np.sqrt(nrep):.4f}) d_later {d[:,3].mean():+.4f} (se {d[:,3].std(ddof=1)/np.sqrt(nrep):.4f})")
