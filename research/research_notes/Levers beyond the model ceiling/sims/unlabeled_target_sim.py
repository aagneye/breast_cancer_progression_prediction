"""Synthetic check for the note 'unlabeled_target_rows.md'.

No competition data. Question: when a count-like feature (e.g. number of recorded
adverse events) is recorded k times more intensively in the target study, which
way of harmonising that one feature with the UNLABELED target rows helps or hurts
the within-target C-index?  Effect sizes are chosen by hand; read direction only.
"""
import sys
import numpy as np
import xgboost as xgb

REPS = int(sys.argv[1]) if len(sys.argv) > 1 else 200
N_SRC, N_TGT, P = 1150, 346, 8
SIG = float(sys.argv[2]) if len(sys.argv) > 2 else 0.42
BETA = SIG * np.array([0.5, 0.4, 0.3, 0.3, 0.2, 0.2, 0.0, 0.0])
GAMMA = SIG * 0.5    # effect of latent frailty u on log hazard
RHO = 1.5            # base count intensity
CENS_RATE = 1.0      # gives roughly half events in the source


def harrell_c(time, event, score):
    comparable = (time[:, None] < time[None, :]) & (event[:, None] == 1)
    conc = (score[:, None] > score[None, :]) & comparable
    ties = (score[:, None] == score[None, :]) & comparable
    return (conc.sum() + 0.5 * ties.sum()) / comparable.sum()


def fit_ridge_cox(X, time, event, lam=5.0, iters=30):
    order = np.argsort(-time)
    Xo, eo = X[order], event[order].astype(float)
    p = X.shape[1]
    beta = np.zeros(p)
    for _ in range(iters):
        eta = Xo @ beta
        w = np.exp(eta - eta.max())
        cw = np.cumsum(w)
        mean = np.cumsum(w[:, None] * Xo, axis=0) / cw[:, None]
        grad = (eo[:, None] * (Xo - mean)).sum(0) - lam * beta
        cwxx = np.cumsum(w[:, None, None] * Xo[:, :, None] * Xo[:, None, :], axis=0)
        H = -(eo[:, None, None] * (cwxx / cw[:, None, None] - mean[:, :, None] * mean[:, None, :])).sum(0)
        H -= lam * np.eye(p)
        step = np.linalg.solve(H, grad)
        beta = beta - step
        if np.abs(step).max() < 1e-9:
            break
    return beta


def fit_xgb_cox(X, time, event, seed):
    y = np.where(event == 1, time, -time)
    d = xgb.DMatrix(X, label=y)
    params = dict(objective="survival:cox", max_depth=2, eta=0.05, subsample=0.8,
                  colsample_bytree=0.8, min_child_weight=5, reg_lambda=1.0,
                  seed=seed, nthread=4, verbosity=0)
    return xgb.train(params, d, num_boost_round=150)


CHOL = np.linalg.cholesky(0.2 * np.ones((P, P)) + 0.8 * np.eye(P))
SD3 = np.sqrt(3 + 6 * 0.2)


def gen(n, rng, casemix=False, k=1.0, noise=0.0):
    X = rng.standard_normal((n, P)) @ CHOL.T
    e = rng.standard_normal(n)
    if casemix:                      # eligibility-like selection: healthier and narrower
        X[:, :3] = X[:, :3] * 0.7 - 0.5
        e = e * 0.7 - 0.3
    u = 0.5 * X[:, :3].sum(1) / SD3 + np.sqrt(0.75) * e
    lp = X @ BETA + GAMMA * u
    t_event = rng.exponential(1.0 / np.exp(lp))
    t_cens = rng.exponential(1.0 / CENS_RATE, n)
    time = np.minimum(t_event, t_cens)
    event = (t_event <= t_cens).astype(int)
    v = rng.standard_normal(n)       # recording noise unrelated to risk
    count = rng.poisson(RHO * k * np.exp(0.6 * u + noise * v - 0.5 * (noise ** 2)))
    return X, count.astype(float), time, event


def zscore_to_src(f_t, f_s):
    sd_t = f_t.std()
    if sd_t == 0:
        return np.full_like(f_t, f_s.mean())
    return f_s.mean() + f_s.std() * (f_t - f_t.mean()) / sd_t


def qmatch_to_src(f_t, f_s):
    from scipy.stats import rankdata
    p = (rankdata(f_t, method="average") - 0.5) / len(f_t)
    return np.quantile(f_s, p)


def combat_cov(f_t, X_t, f_s, X_s):
    """Location/scale adjustment of the residual after regressing on stable covariates."""
    ns, nt = len(f_s), len(f_t)
    D = np.zeros((ns + nt, P + 2))
    D[:ns, :P], D[ns:, :P] = X_s, X_t
    D[:ns, P], D[ns:, P + 1] = 1.0, 1.0
    coef, *_ = np.linalg.lstsq(D, np.concatenate([f_s, f_t]), rcond=None)
    b, a_s, a_t = coef[:P], coef[P], coef[P + 1]
    r_s = f_s - a_s - X_s @ b
    r_t = f_t - a_t - X_t @ b
    scale = r_s.std() / max(r_t.std(), 1e-9)
    return a_s + X_t @ b + scale * r_t


SCENARIOS = {
    "E no shift":                      dict(casemix=False, k=1.0, noise=0.0),
    "A recording x3":                  dict(casemix=False, k=3.0, noise=0.0),
    "B case mix only":                 dict(casemix=True,  k=1.0, noise=0.0),
    "C recording x3 + case mix":       dict(casemix=True,  k=3.0, noise=0.0),
    "F recording x3 + unrelated noise": dict(casemix=False, k=3.0, noise=0.8),
    "D all three":                     dict(casemix=True,  k=3.0, noise=0.8),
}
METHODS = ["none", "zscore", "qmatch", "combat_cov", "pct_rank", "drop", "knn_smooth"]
REPRS = {"log1p": np.log1p, "raw": lambda x: x}
LEARNERS = ["ridge", "xgb"]

res = {(s, r, l, m): [] for s in SCENARIOS for r in REPRS for l in LEARNERS for m in METHODS}
base_c = {(s, r, l): [] for s in SCENARIOS for r in REPRS for l in LEARNERS}
master = np.random.default_rng(20270101)

for rep in range(REPS):
    rng = np.random.default_rng(master.integers(1 << 31))
    Xs, cs, ts, es = gen(N_SRC, rng)
    tgt = {s: gen(N_TGT, rng, **kw) for s, kw in SCENARIOS.items()}
    for rname, g in REPRS.items():
        fs = g(cs)
        Fs = np.column_stack([Xs, fs])
        mu, sd = Fs.mean(0), Fs.std(0)
        Zs = (Fs - mu) / sd
        beta = fit_ridge_cox(Zs, ts, es)
        beta_drop = fit_ridge_cox(Zs[:, :P], ts, es)
        from scipy.stats import rankdata
        rs = (rankdata(cs) - 0.5) / len(cs)
        Rs = np.column_stack([Zs[:, :P], (rs - 0.5) / rs.std()])
        beta_rank = fit_ridge_cox(Rs, ts, es)
        rs_sd = rs.std()
        if rname == "log1p":
            bst = fit_xgb_cox(Fs, ts, es, rep)
            bst_drop = fit_xgb_cox(Fs[:, :P], ts, es, rep)
        for s, (Xt, ct, tt, et) in tgt.items():
            ft = g(ct)
            variants = {
                "none": ft,
                "zscore": zscore_to_src(ft, fs),
                "qmatch": qmatch_to_src(ft, fs),
                "combat_cov": combat_cov(ft, Xt, fs, Xs),
            }
            for lname in LEARNERS:
                if lname == "xgb" and rname == "raw":
                    continue
                scores = {}
                for m, fv in variants.items():
                    Ft = np.column_stack([Xt, fv])
                    if lname == "ridge":
                        scores[m] = ((Ft - mu) / sd) @ beta
                    else:
                        scores[m] = bst.predict(xgb.DMatrix(Ft), output_margin=True)
                rt = (rankdata(ct) - 0.5) / len(ct)
                if lname == "ridge":
                    scores["pct_rank"] = np.column_stack([(Xt - mu[:P]) / sd[:P], (rt - 0.5) / rs_sd]) @ beta_rank
                else:
                    scores["pct_rank"] = scores["qmatch"]
                if lname == "ridge":
                    scores["drop"] = ((Xt - mu[:P]) / sd[:P]) @ beta_drop
                else:
                    scores["drop"] = bst_drop.predict(xgb.DMatrix(Xt), output_margin=True)
                # transductive kNN smoothing of the unadjusted score among target rows
                Zt = (np.column_stack([Xt, ft]) - mu) / sd
                d2 = ((Zt[:, None, :] - Zt[None, :, :]) ** 2).sum(-1)
                nb = np.argsort(d2, axis=1)[:, 1:11]
                scores["knn_smooth"] = 0.5 * scores["none"] + 0.5 * scores["none"][nb].mean(1)
                c0 = harrell_c(tt, et, scores["none"])
                base_c[(s, rname, lname)].append(c0)
                for m in METHODS:
                    res[(s, rname, lname, m)].append(harrell_c(tt, et, scores[m]) - c0)

print(f"reps={REPS}  n_src={N_SRC}  n_tgt={N_TGT}  signal_scale={SIG}")
for rname in REPRS:
    for lname in LEARNERS:
        if lname == "xgb" and rname == "raw":
            continue
        print(f"\n=== count as {rname}, learner {lname}: change in target C vs no adjustment (SE) ===")
        print(f"{'scenario':34s} {'C none':>7s} " + " ".join(f"{m:>16s}" for m in METHODS[1:]))
        for s in SCENARIOS:
            c0 = np.mean(base_c[(s, rname, lname)])
            cells = []
            for m in METHODS[1:]:
                a = np.array(res[(s, rname, lname, m)])
                cells.append(f"{a.mean():+.4f} ({a.std(ddof=1) / np.sqrt(len(a)):.4f})")
            print(f"{s:34s} {c0:7.4f} " + " ".join(f"{c:>16s}" for c in cells))
