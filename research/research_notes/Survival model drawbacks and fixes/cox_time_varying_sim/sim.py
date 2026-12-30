"""Synthetic check: which single score ranks best on Harrell's C when effects fade/rotate after year 1.
No competition data. Two-period piecewise-exponential hazards, ridge Cox variants, several summaries."""
import numpy as np, sys, time
from scipy.optimize import minimize

TAU1 = 1.0; H1, H2 = 0.21, 0.24; P = 60

def gen(n, b1, b2, rng):
    X = rng.standard_normal((n, P))
    r1, r2 = H1 * np.exp(X @ b1), H2 * np.exp(X @ b2)
    E = rng.exponential(size=n)
    T = np.where(E < r1 * TAU1, E / r1, TAU1 + (E - r1 * TAU1) / r2)
    C = np.minimum(rng.exponential(1 / 0.06, n), rng.uniform(1.5, 7.0, n))
    return X, np.minimum(T, C), (T <= C).astype(float)

def nll_grad(b, Xs, es, ws):
    """Breslow partial likelihood; rows sorted by time descending; ws = event weight."""
    eta = Xs @ b; m = eta.max(); r = np.exp(eta - m)
    S0 = np.cumsum(r); S1 = np.cumsum(Xs * r[:, None], 0)
    we = ws * es
    return -(we * (eta - m - np.log(S0))).sum(), -((we[:, None] * (Xs - S1 / S0[:, None])).sum(0))

def prep(X, t, e, w=None):
    o = np.argsort(-t, kind="stable")
    w = np.ones(len(t)) if w is None else w
    return X[o], e[o], w[o]

def fit(X, t, e, lam, w=None):
    Xs, es, ws = prep(X, t, e, w)
    f = lambda b: (lambda v, g: (v + 0.5 * lam * b @ b, g + lam * b))(*nll_grad(b, Xs, es, ws))
    return minimize(f, np.zeros(X.shape[1]), jac=True, method="L-BFGS-B", options=dict(maxiter=300)).x

def fit_fused(X, t, e, lam, lam_d):
    """lp = x'b before TAU1, x'(b+d) after; ridge lam on b, lam_d on d."""
    e1 = e * (t <= TAU1); A = prep(X, np.minimum(t, TAU1 + 1e-9 * (t > TAU1)), e1)
    late = t > TAU1; B = prep(X[late], t[late], e[late]); p = X.shape[1]
    def f(z):
        b, d = z[:p], z[p:]
        v1, g1 = nll_grad(b, *A); v2, g2 = nll_grad(b + d, *B)
        return v1 + v2 + 0.5 * lam * b @ b + 0.5 * lam_d * d @ d, np.r_[g1 + g2 + lam * b, g2 + lam_d * d]
    z = minimize(f, np.zeros(2 * p), jac=True, method="L-BFGS-B", options=dict(maxiter=400)).x
    return z[:p], z[p:]

def harrell(t, e, s):
    o = np.argsort(t); t, e, s = t[o], e[o], s[o]; n = len(t); num = den = 0.0
    for a in range(0, n, 400):
        idx = np.arange(a, min(a + 400, n)); ev = e[idx] > 0
        if not ev.any(): continue
        i = idx[ev]; mask = np.arange(n)[None, :] > i[:, None]
        d = s[i][:, None] - s[None, :]
        num += ((d > 0) & mask).sum() + 0.5 * ((d == 0) & mask).sum(); den += mask.sum()
    return num / den

def harrell_split(t, e, s):
    """C over pairs whose earlier event is before / after TAU1."""
    out = []
    for lo, hi in ((0, TAU1), (TAU1, 1e9)):
        e2 = e * (t > lo) * (t <= hi); out.append(harrell(t, e2, s))
    return out

def km_left(t, e):
    o = np.argsort(t); n = len(t); atrisk = n - np.arange(n)
    S = np.cumprod(1 - e[o] / atrisk); Sl = np.r_[1.0, S[:-1]]; out = np.empty(n); out[o] = Sl; return out

def atrisk_n(t):
    o = np.argsort(t); out = np.empty(len(t)); out[o] = len(t) - np.arange(len(t)); return out

def breslow(X, t, e, lp):
    """event times and baseline hazard increments for a given lp (risk sets = everybody with time >= t_i)."""
    o = np.argsort(-t); S0 = np.cumsum(np.exp(lp[o])); ev = e[o] > 0
    return t[o][ev][::-1], (1 / S0[ev])[::-1]

def summaries(Xtr, ttr, etr, b1, b2, Xte, hor=3.0):
    """Two-period model (b1 before TAU1, b2 after) -> dict of per-patient scores (higher = riskier)."""
    lp1, lp2 = Xtr @ b1, Xtr @ b2
    e1 = etr * (ttr <= TAU1); te1, dh1 = breslow(Xtr, ttr, e1, lp1)
    late = ttr > TAU1; te2, dh2 = breslow(Xtr[late], ttr[late], etr[late], lp2[late])
    q1, q2 = np.exp(Xte @ b1), np.exp(Xte @ b2)
    A1 = dh1.sum(); grid = np.sort(ttr[etr > 0])                      # training event times
    A1g = np.array([dh1[te1 <= g].sum() for g in grid]); A2g = np.array([dh2[te2 <= g].sum() for g in grid])
    n_at = atrisk_n(ttr); W1 = n_at[(etr > 0) & (ttr <= TAU1)].sum(); W2 = n_at[(etr > 0) & (ttr > TAU1)].sum()
    N1, N2 = e1.sum(), (etr * late).sum()
    out = {"lp_early": Xte @ b1, "lp_late": Xte @ b2,
           "beta_avg_harrell_wt": (W1 * (Xte @ b1) + W2 * (Xte @ b2)) / (W1 + W2),
           "beta_avg_event_wt": (N1 * (Xte @ b1) + N2 * (Xte @ b2)) / (N1 + N2),
           "cumhaz_hor3": A1 * q1 + dh2[te2 <= hor].sum() * q2,
           "cumhaz_end": A1 * q1 + dh2.sum() * q2,
           "expected_mortality": A1g.sum() * q1 + A2g.sum() * q2}
    g2 = np.linspace(0, hor, 121); a1 = np.array([dh1[te1 <= g].sum() for g in g2]); a2 = np.array([dh2[te2 <= g].sum() for g in g2])
    S = np.exp(-(np.outer(q1, a1) + np.outer(q2, a2))); out["neg_rmst_hor3"] = -np.trapezoid(S, g2, axis=1)
    g3 = np.linspace(0, ttr.max(), 400); a1 = np.array([dh1[te1 <= g].sum() for g in g3]); a2 = np.array([dh2[te2 <= g].sum() for g in g3])
    Hm = np.outer(q1, a1) + np.outer(q2, a2); hit = Hm >= np.log(2)
    out["neg_median"] = -np.where(hit.any(1), g3[hit.argmax(1)], g3[-1] + 1)
    out["W_late_share_harrell"] = W2 / (W1 + W2); out["N_late_share"] = N2 / (N1 + N2)
    return out

def one_rep(seed, rho, k, lams=(10, 30, 100, 300)):
    rng = np.random.default_rng(seed)
    b1 = np.zeros(P); b1[:20] = rng.standard_normal(20); b1 *= 0.75 / np.linalg.norm(b1)
    v = np.zeros(P); v[10:40] = rng.standard_normal(30); v -= (v @ b1) / (b1 @ b1) * b1; v *= np.linalg.norm(b1) / np.linalg.norm(v)
    b2 = k * (rho * b1 + np.sqrt(1 - rho ** 2) * v)
    Xtr, ttr, etr = gen(1146, b1, b2, rng); Xva, tva, eva = gen(1200, b1, b2, rng); Xte, tte, ete = gen(2400, b1, b2, rng)
    res = {}; C = lambda s: harrell(tte, ete, s); V = lambda s: harrell(tva, eva, s)
    def best(fitfun):                               # penalty picked on a validation sample, same for every method
        cands = [fitfun(l) for l in lams]; return cands[int(np.argmax([V(Xva @ b) for b in cands]))]
    n_at = atrisk_n(ttr); wg = n_at / n_at[etr > 0].mean(); ws = km_left(ttr, etr); ws = ws / ws[etr > 0].mean()
    b_ph = best(lambda l: fit(Xtr, ttr, etr, l)); res["ph_cox_lp"] = C(Xte @ b_ph)
    res["gehan_wt_cox_lp"] = C(Xte @ best(lambda l: fit(Xtr, ttr, etr, l, wg)))
    res["peto_S_wt_cox_lp"] = C(Xte @ best(lambda l: fit(Xtr, ttr, etr, l, ws)))
    e_stop = etr * (ttr <= TAU1); b_e = best(lambda l: fit(Xtr, np.minimum(ttr, TAU1 + 1e-9 * (ttr > TAU1)), e_stop, l))
    res["stopped_cox_1y_lp"] = C(Xte @ b_e)
    e2 = etr * (ttr <= 2.0); res["stopped_cox_2y_lp"] = C(Xte @ best(lambda l: fit(Xtr, np.minimum(ttr, 2.0 + 1e-9 * (ttr > 2.0)), e2, l)))
    late = ttr > TAU1; lva = tva > TAU1
    cands = [fit(Xtr[late], ttr[late], etr[late], l) for l in lams]
    b_l = cands[int(np.argmax([harrell(tva[lva], eva[lva], Xva[lva] @ b) for b in cands]))]
    for nm, val in summaries(Xtr, ttr, etr, b_e, b_l, Xte).items():
        res["sep2|" + nm] = C(val) if isinstance(val, np.ndarray) else val
    # fused: common beta + heavily penalised late deviation
    bestv, keep = -1, None
    for l in lams:
        for mult in (3, 10, 30):
            b, d = fit_fused(Xtr, ttr, etr, l, l * mult)
            S = summaries(Xtr, ttr, etr, b, b + d, Xva); v_ = V(S["beta_avg_harrell_wt"])
            if v_ > bestv: bestv, keep = v_, (b, d)
    b, d = keep
    for nm, val in summaries(Xtr, ttr, etr, b, b + d, Xte).items():
        if isinstance(val, np.ndarray): res["fused|" + nm] = C(val)
    # oracle (true coefficients) summaries: what is the best single score in the limit?
    for nm, val in summaries(Xtr, ttr, etr, b1, b2, Xte).items():
        if isinstance(val, np.ndarray): res["oracle|" + nm] = C(val)
    cs = harrell_split(tte, ete, Xte @ b_ph); res["ph_cox_C_early_pairs"], res["ph_cox_C_late_pairs"] = cs
    res["event_frac"] = etr.mean()
    tt, ee = tte, ete; o = np.argsort(tt); nn = len(tt) - 1 - np.arange(len(tt))
    res["early_pair_share"] = (nn * ee[o] * (tt[o] <= TAU1)).sum() / (nn * ee[o]).sum()
    return res

if __name__ == "__main__":
    reps = int(sys.argv[1]); scen = [(1.0, 1.0), (1.0, 0.55), (0.7, 0.55), (0.3, 0.55), (0.0, 0.8)]
    if len(sys.argv) > 2: scen = [scen[int(sys.argv[2])]]
    for rho, k in scen:
        t0 = time.time(); R = [one_rep(1000 + s, rho, k) for s in range(reps)]
        keys = list(R[0]); M = np.array([[r[q] for q in keys] for r in R]); base = M[:, keys.index("ph_cox_lp")]
        print(f"\n=== cos(beta_early,beta_late)={rho}, late/early magnitude={k}, reps={reps}, {time.time()-t0:.0f}s ===")
        for j, q in enumerate(keys):
            d = M[:, j] - base
            tag = f"  diff vs PH {d.mean():+.4f} (SE {d.std(ddof=1)/np.sqrt(reps):.4f})" if "share" not in q and "frac" not in q and "pairs" not in q else ""
            print(f"{q:34s} {M[:, j].mean():.4f}{tag}")
        sys.stdout.flush()
