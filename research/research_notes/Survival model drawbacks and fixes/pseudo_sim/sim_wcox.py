"""Lean synthetic check: Cox partial likelihood weights every event equally; Harrell's C weights an event by the
number of patients still at risk. Does re-weighting events by risk-set size (Gehan-type weights) raise Harrell's C
when effects fade? Also: stopped Cox + landmark Cox merge, and the oracle best static score."""
import sys, numpy as np
rho = sys.argv[1]; nrep = int(sys.argv[2])
sys.argv = ['sim.py', rho, '1', '0', 'x.npz', '1.4']
import sim
from sim import *

def wcox(X, t, e, alpha, power=1.0, iters=30):
    o = np.argsort(-t, kind="stable"); X = X[o]; e = e[o].astype(bool); n = len(t)
    atrisk = np.arange(1, n + 1) / n                      # share still at risk at each (sorted) time
    we = np.where(e, atrisk ** power, 0.0); we = we * e.sum() / we.sum()
    p = X.shape[1]; b = np.zeros(p)
    for _ in range(iters):
        w = np.exp(np.clip(X @ b, -15, 15)); S0 = np.cumsum(w)
        M = np.cumsum(X * w[:, None], 0) / S0[:, None]
        L = np.cumsum((we / S0)[::-1])[::-1]
        g = (we[:, None] * (X - M)).sum(0) - alpha * b
        Hm = (X * (w * L)[:, None]).T @ X - (M * we[:, None]).T @ M; Hm[np.diag_indices(p)] += alpha
        step = np.linalg.solve(Hm, g); b = b + step
        if np.abs(step).max() < 1e-6: break
    return b

rows = []
for seed in range(nrep):
    rng = np.random.default_rng(2000 + seed); W = make_world(rng)
    _, _, ref = lin_pred(make_X(20000, rng, W), W)
    Xtr, t, e, _, _ = gen(NTR, rng, W, ref); Xte, tt, ee, etaE, etaL = gen(3000, rng, W, ref)
    mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-9; Ztr, Zte = (Xtr - mu) / sd, (Xte - mu) / sd
    comp = (e[:, None] & (t[:, None] < t[None, :])).sum(1).astype(float); per = np.digitize(t, CUTS)
    share = np.array([comp[per == q].sum() for q in range(3)]) / comp.sum()
    evshare = np.array([(e & (per == q)).sum() for q in range(3)]) / e.sum()
    sc = {}
    for w in (1.0, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3):
        sc[f'oracle_w{w}'] = w * etaE + (1 - w) * etaL
    sc['cox'] = Zte @ cox_ridge(Ztr, t, e, 30.0)
    sc['cox_w_atrisk'] = Zte @ wcox(Ztr, t, e, 30.0, 1.0)
    sc['cox_w_atrisk^2'] = Zte @ wcox(Ztr, t, e, 30.0, 2.0)
    sc['cox_w_atrisk^0'] = Zte @ wcox(Ztr, t, e, 30.0, 0.0)
    for hz in (365.0, 730.0, 1095.0):
        sc[f'cox_stop{int(hz)}'] = Zte @ cox_ridge(Ztr, np.minimum(t, hz), e & (t <= hz), 30.0)
    m = t > 365; sc['cox_lm365'] = Zte @ cox_ridge(Ztr[m], t[m] - 365, e[m], 60.0)
    for w in (0.2, 0.3, 0.4):
        sc[f'stop365+lm365_w{w}'] = (1 - w) * nscore(sc['cox_stop365']) + w * nscore(sc['cox_lm365'])
    sc['stop365+lm365_loghaz_pairshare'] = share[0] * sc['cox_stop365'] + (1 - share[0]) * sc['cox_lm365']
    sc['stop365+lm365_loghaz_eventshare'] = evshare[0] * sc['cox_stop365'] + (1 - evshare[0]) * sc['cox_lm365']
    res, sh = c_parts(tt, ee, sc); names = list(sc)
    rows.append(([res[k] for k in sc], np.r_[share, evshare]))
A = np.array([r[0] for r in rows]); S = np.array([r[1] for r in rows]).mean(0)
print(f"RHO={rho} reps={nrep} pair shares yr1/yr2/later {np.round(S[:3],3)}  event shares {np.round(S[3:],3)}")
j0 = names.index('cox')
for j, n in enumerate(names):
    d = A[:, j, :] - A[:, j0, :]
    print(f"{n:34s} C_all {A[:,j,0].mean():.4f} yr1 {A[:,j,1].mean():.4f} yr2 {A[:,j,2].mean():.4f} later {A[:,j,3].mean():.4f} | d_all_vs_cox {d[:,0].mean():+.4f} (se {d[:,0].std(ddof=1)/np.sqrt(nrep):.4f}) d_later {d[:,3].mean():+.4f} (se {d[:,3].std(ddof=1)/np.sqrt(nrep):.4f})")
