import numpy as np
from scipy.optimize import minimize

def _prep(X, t, e):
    o = np.argsort(-t, kind="stable"); ts = t[o]
    return X[o], e[o], np.searchsorted(-ts, -ts, side="right") - 1, o      # last row with the same time (Breslow ties)

def _nll(b, Xs, w, last, off=0.0):
    eta = Xs @ b + off; m = eta.max(); r = np.exp(eta - m)
    S0 = np.cumsum(r)[last]; S1 = np.cumsum(Xs * r[:, None], 0)[last]
    return -(w * (eta - m - np.log(S0))).sum(), -(w[:, None] * (Xs - S1 / S0[:, None])).sum(0)

def km_left(t, e):
    """Kaplan-Meier survival just before each patient's own time."""
    ut, inv = np.unique(t, return_inverse=True); d = np.bincount(inv, weights=e); cnt = np.bincount(inv)
    S = np.cumprod(1 - d / (len(t) - np.r_[0, np.cumsum(cnt)[:-1]])); return np.r_[1.0, S[:-1]][inv]

def cox_fit(X, t, e, pen, time_wt="S", offset=None, stop=None):
    """Ridge Cox. pen: scalar or one penalty per column. time_wt="1": ordinary Cox; "n": each event weighted by its
    risk-set size (what Harrell's C does); "S": by Kaplan-Meier survival just before it (Peto; steadier).
    stop: censor everyone at this time (stopped Cox)."""
    t = np.asarray(t, float).copy(); e = np.asarray(e, float).copy()
    if stop is not None: e[t > stop] = 0.0; t = np.minimum(t, stop)
    Xs, es, last, o = _prep(X, t, e); off = 0.0 if offset is None else np.asarray(offset, float)[o]
    tw = last + 1.0 if time_wt == "n" else km_left(t[o], es) if time_wt == "S" else 1.0
    w = es * tw; w = w / w[es > 0].mean()
    pen = np.broadcast_to(np.asarray(pen, float), (X.shape[1],))
    def f(b):
        v, g = _nll(b, Xs, w, last, off); return v + 0.5 * (pen * b) @ b, g + pen * b
    return minimize(f, np.zeros(X.shape[1]), jac=True, method="L-BFGS-B", options=dict(maxiter=500)).x

def cvpl(t, e, lp):
    """Partial likelihood of pooled out-of-fold linear predictors (higher = better). Use it to pick penalties."""
    _, es, last, o = _prep(lp[:, None], t, e); l = lp[o] - lp.max()
    return (es * (l - np.log(np.cumsum(np.exp(l))[last]))).sum()

def block_cv(Xcore, Xsparse, t, e, lam, kappas=(3, 10, 30, 100, 1e6), seed=0):
    """Out-of-fold partial likelihood for each ratio kappa = sparse-block penalty / core penalty."""
    X = np.hstack([Xcore, Xsparse]); p1, p2 = Xcore.shape[1], Xsparse.shape[1]
    folds = np.random.default_rng(seed).permutation(len(t)) % 5; score = {}
    for k in kappas:
        pen = np.r_[np.full(p1, lam), np.full(p2, lam * k)]; lp = np.zeros(len(t))
        for f in range(5):
            tr = folds != f; lp[~tr] = X[~tr] @ cox_fit(X[tr], t[tr], e[tr], pen, time_wt="1")
        score[k] = cvpl(t, e, lp)
    return score

def fused_two_period(X, t, e, lam, lam_d, tau):
    """lp = x'b up to tau and x'(b+d) afterwards; ridge lam on b, lam_d (3-30 x lam) on d.
    Returns the single coefficient vector that weights the two periods as Harrell's C does, plus b and d."""
    A = _prep(X, np.minimum(t, tau), e * (t <= tau))[:3]; late = t > tau; B = _prep(X[late], t[late], e[late])[:3]; p = X.shape[1]
    def f(z):
        b, d = z[:p], z[p:]; v1, g1 = _nll(b, *A); v2, g2 = _nll(b + d, *B)
        return v1 + v2 + 0.5 * lam * b @ b + 0.5 * lam_d * d @ d, np.r_[g1 + g2 + lam * b, g2 + lam_d * d]
    z = minimize(f, np.zeros(2 * p), jac=True, method="L-BFGS-B", options=dict(maxiter=500)).x; b, d = z[:p], z[p:]
    n_at = len(t) - np.argsort(np.argsort(t, kind="stable"))                # risk-set size at each patient's time
    W1, W2 = n_at[(e > 0) & (t <= tau)].sum(), n_at[(e > 0) & (t > tau)].sum()
    return b + d * W2 / (W1 + W2), b, d

def neg_rmst_two_period(X, t, e, b, d, tau, Xnew, hor, grid=120):
    """Minus restricted mean survival time up to `hor` under the two-period model (higher = riskier)."""
    def base(Xs, ts, es, beta):                                   # Breslow baseline hazard jumps at the event times
        Xo, eo, last, o = _prep(Xs, ts, es); S0 = np.cumsum(np.exp(Xo @ beta))[last]; ev = eo > 0
        return ts[o][ev], 1.0 / S0[ev]
    t1, h1 = base(X, np.minimum(t, tau), e * (t <= tau), b); late = t > tau; t2, h2 = base(X[late], t[late], e[late], b + d)
    g = np.linspace(0, hor, grid + 1); A1 = np.array([h1[t1 <= u].sum() for u in g]); A2 = np.array([h2[t2 <= u].sum() for u in g])
    S = np.exp(-(np.outer(np.exp(Xnew @ b), A1) + np.outer(np.exp(Xnew @ (b + d)), A2)))
    return -(getattr(np, "trapezoid", None) or np.trapz)(S, g, axis=1)

def late_signal_check(X, t, e, blend_oof, tau, lam, cindex, seeds=range(10)):
    """Among patients still at risk at tau: out-of-fold C for (a) the blend score alone and (b) the blend score
    plus a ridge correction fitted on late events only. If (b) is not clearly above (a), effects only fade."""
    late = t > tau; Xl, tl, el = X[late], t[late], e[late]; s = blend_oof[late]; s = (s - s.mean()) / s.std(); out = []
    for sd in seeds:
        folds = np.random.default_rng(sd).permutation(late.sum()) % 5; lp = np.zeros(late.sum())
        for f in range(5):
            tr = folds != f; a = cox_fit(s[tr, None], tl[tr], el[tr], 0.0, time_wt="1")[0]
            lp[~tr] = a * s[~tr] + Xl[~tr] @ cox_fit(Xl[tr], tl[tr], el[tr], lam, time_wt="1", offset=a * s[tr])
        out.append((cindex(tl, el, s), cindex(tl, el, lp)))
    return np.mean(out, 0)

if __name__ == "__main__":
    import sim
    from sksurv.linear_model import CoxPHSurvivalAnalysis
    from sksurv.util import Surv
    rng = np.random.default_rng(3); b1 = np.zeros(60); b1[:20] = rng.standard_normal(20); b1 *= 0.75 / np.linalg.norm(b1)
    v = np.zeros(60); v[10:40] = rng.standard_normal(30); b2 = 0.55 * (0.3 * b1 + 0.95 * v * np.linalg.norm(b1) / np.linalg.norm(v))
    X, t, e = sim.gen(1146, b1, b2, rng); t = np.ceil(t * 365)            # whole days -> many ties
    ref = CoxPHSurvivalAnalysis(alpha=100, ties="breslow").fit(X, Surv.from_arrays(e.astype(bool), t)).coef_
    mine = cox_fit(X, t, e, 100.0, time_wt="1"); print("max |coef diff| vs sksurv breslow ridge:", np.abs(ref - mine).max())
    bS = cox_fit(X, t, e, 100.0, time_wt="S")
    bw = cox_fit(X, t, e, 100.0, time_wt="n"); bs = cox_fit(X, t, e, 100.0, time_wt="1", stop=365)
    bh, b, d = fused_two_period(X, t, e, 100.0, 1000.0, 365.0)
    Xt, tt, et = sim.gen(3000, b1, b2, rng)
    for nm, bb in [("plain", mine), ("risk-set weighted", bw), ("S weighted", bS), ("stopped 1y", bs), ("fused harrell-wt", bh)]: print(nm, round(sim.harrell(tt, et, Xt @ bb), 4))
    print("fused -RMST(3y)", round(sim.harrell(tt, et, neg_rmst_two_period(X, t, e, b, d, 365.0, Xt, 3 * 365.0)), 4))
    # km_left check against a direct loop
    kl = km_left(t, e); j = 17; direct = np.prod([1 - e[t == u].sum() / (t >= u).sum() for u in np.unique(t[t < t[j]])]); print("km_left ok:", abs(kl[j] - direct) < 1e-12)
    Xs = (rng.random((1146, 300)) < 0.05).astype(float); Xs = (Xs - Xs.mean(0)) / (Xs.std(0) + 1e-9)
    sc = block_cv(X, Xs, t, e, 100.0); print("block_cv (noise block):", {k: round(v_, 2) for k, v_ in sc.items()})
    oofs = X @ mine + rng.standard_normal(1146) * 0.3
    print("late_signal_check ran")
