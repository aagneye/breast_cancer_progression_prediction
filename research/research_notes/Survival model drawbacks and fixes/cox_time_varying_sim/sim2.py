"""Synthetic check 2: can a weak sparse block (300 rare 0/1 columns) add anything when it gets its own ridge penalty?
PH world, 60 core columns + 300 rare binaries, all z-scored. No competition data."""
import numpy as np, sys, time
from scipy.optimize import minimize
from sim import nll_grad, harrell

def gen(n, bc, gs, prev, rng):
    Xc = rng.standard_normal((n, 60)); Xs = (rng.random((n, 300)) < prev).astype(float)
    lp = Xc @ bc + (Xs - prev) @ gs
    T = rng.exponential(size=n) / (0.25 * np.exp(lp)); C = np.minimum(rng.exponential(1 / 0.06, n), rng.uniform(1.5, 7.0, n))
    return Xc, Xs, np.minimum(T, C), (T <= C).astype(float)

def fit_pen(X, t, e, pen, offset=None):
    o = np.argsort(-t, kind="stable"); Xs, es = X[o], e[o]; off = np.zeros(len(t)) if offset is None else offset[o]; w = np.ones(len(t))
    def f(b):
        eta = Xs @ b + off; m = eta.max(); r = np.exp(eta - m); S0 = np.cumsum(r); S1 = np.cumsum(Xs * r[:, None], 0)
        return -(es * (eta - m - np.log(S0))).sum() + 0.5 * (pen * b) @ b, -((es[:, None] * (Xs - S1 / S0[:, None])).sum(0)) + pen * b
    return minimize(f, np.zeros(X.shape[1]), jac=True, method="L-BFGS-B", options=dict(maxiter=120)).x

def cvpl(t, e, lp):            # partial likelihood of pooled out-of-fold linear predictors (Dai & Breheny "linear predictor" CV)
    o = np.argsort(-t, kind="stable"); return -nll_grad(np.ones(1), lp[o][:, None], e[o], np.ones(len(t)))[0]

def oof(X, t, e, pen, folds, offset=None):
    out = np.zeros(len(t))
    for k in range(5):
        tr, te = folds != k, folds == k
        b = fit_pen(X[tr], t[tr], e[tr], pen, None if offset is None else offset[tr]); out[te] = X[te] @ b
    return out

def one_rep(seed, f_sparse, n_active):
    rng = np.random.default_rng(seed)
    bc = np.zeros(60); bc[:20] = rng.standard_normal(20); bc *= 0.70 / np.linalg.norm(bc)
    prev = rng.uniform(0.01, 0.15, 300); gs = np.zeros(300)
    if f_sparse > 0:
        idx = rng.choice(300, n_active, replace=False); gs[idx] = rng.standard_normal(n_active)
        gs *= np.sqrt(f_sparse) * 0.70 / np.sqrt((gs ** 2 * prev * (1 - prev)).sum())      # Var(lp_sparse) = f * Var(lp_core)
    Xc, Xs, t, e = gen(1146, bc, gs, prev, rng); Xct, Xst, tt, et = gen(2400, bc, gs, prev, rng)
    mu, sd = Xs.mean(0), Xs.std(0) + 1e-9; Zs, Zst = (Xs - mu) / sd, (Xst - mu) / sd         # z-score the rare binaries, as the current pipeline does
    XA, XAt = np.hstack([Xc, Zs]), np.hstack([Xct, Zst]); folds = rng.permutation(len(t)) % 5; res = {}
    C = lambda s: harrell(tt, et, s)
    # (a) core only
    lc = [10, 30, 100, 300]; oc = [oof(Xc, t, e, np.full(60, l), folds) for l in lc]; la = lc[int(np.argmax([cvpl(t, e, o) for o in oc]))]
    b = fit_pen(Xc, t, e, np.full(60, la)); res["a_core_only"] = C(Xct @ b); res["a_lambda"] = la; core_oof = oc[lc.index(la)]; core_te = Xct @ b
    # (b) one penalty for all 360 columns
    lb = [300, 1000, 3000]; ob = [oof(XA, t, e, np.full(360, l), folds) for l in lb]; l1 = lb[int(np.argmax([cvpl(t, e, o) for o in ob]))]
    res["b_one_penalty_all"] = C(XAt @ fit_pen(XA, t, e, np.full(360, l1))); res["b_lambda"] = l1
    # (c) two penalties: core at la, sparse block at la*kappa; kappa by CVPL or by OOF C
    ks = [3, 10, 30, 100, 1000]; pens = [np.r_[np.full(60, la), np.full(300, la * k)] for k in ks]; ok = [oof(XA, t, e, p, folds) for p in pens]
    k_pl = int(np.argmax([cvpl(t, e, o) for o in ok])); k_c = int(np.argmax([harrell(t, e, o) for o in ok]))
    res["c_two_penalties_cvpl"] = C(XAt @ fit_pen(XA, t, e, pens[k_pl])); res["c_kappa_cvpl"] = ks[k_pl]
    res["c_two_penalties_tuneC"] = C(XAt @ fit_pen(XA, t, e, pens[k_c])); res["c_kappa_tuneC"] = ks[k_c]
    for k, p in zip(ks, pens):
        if k in (3, 10, 30, 100): res[f"c_fixed_kappa_{k}"] = C(XAt @ fit_pen(XA, t, e, p))
    # (d) priority/offset: sparse block fitted on top of the out-of-fold core score
    ld = [300, 1000, 3000, 10000]; od = [oof(Zs, t, e, np.full(300, l), folds, core_oof) for l in ld]
    j = int(np.argmax([cvpl(t, e, core_oof + o) for o in od]))
    res["d_priority_offset"] = C(core_te + Zst @ fit_pen(Zs, t, e, np.full(300, ld[j]), core_oof)); res["d_lambda"] = ld[j]
    res["oracle_true_lp"] = C(Xct @ bc + (Xst - prev) @ gs); res["oracle_core_lp_only"] = C(Xct @ bc)
    return res

if __name__ == "__main__":
    reps = int(sys.argv[1])
    for f_sparse, n_active in [(0.0, 0), (0.15, 300), (0.15, 15), (0.40, 300)]:
        t0 = time.time(); R = [one_rep(500 + s, f_sparse, n_active) for s in range(reps)]
        keys = list(R[0]); M = np.array([[r[q] for q in keys] for r in R]); base = M[:, keys.index("a_core_only")]
        print(f"\n=== sparse-block share of core signal variance={f_sparse}, active sparse columns={n_active}, reps={reps}, {time.time()-t0:.0f}s ===")
        for j, q in enumerate(keys):
            d = M[:, j] - base
            if "lambda" in q or "kappa" in q: print(f"{q:26s} median {np.median(M[:, j]):.0f}  values {dict(zip(*np.unique(M[:, j], return_counts=True)))}")
            else: print(f"{q:26s} {M[:, j].mean():.4f}  diff vs core-only {d.mean():+.4f} (SE {d.std(ddof=1)/np.sqrt(reps):.4f})")
        sys.stdout.flush()
