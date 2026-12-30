"""Synthetic-only simulation: pseudo-value / horizon / discrete-time / landmark targets
under fading (non-proportional) effects. No competition data is read.
Time unit: days after the day-99 landmark.
usage: python sim.py <rho> <n_rep> <cens_dep> <out.npz>
"""
import sys, time, warnings
import numpy as np
from scipy.stats import rankdata, norm
from sklearn.linear_model import Ridge, LogisticRegression
from sklearn.ensemble import ExtraTreesRegressor
import xgboost as xgb

warnings.filterwarnings("ignore")
RHO = float(sys.argv[1]); NREP = int(sys.argv[2]); CDEP = float(sys.argv[3]); OUT = sys.argv[4]
NTR, NTE, PC, PB = 1146, 2500, 12, 48
SCALE = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
SD_E, SD_L = SCALE * np.log(2.04), SCALE * np.log(1.47)       # true log-HR per SD: year 1 / afterwards
LAM1, LAM2, LAM3 = 0.00060, 0.00060, 0.00040
CUTS = (365.0, 730.0)


def nscore(s):
    return norm.ppf((rankdata(s) - 0.5) / len(s))


# ---------------------------------------------------------------- data
def make_world(rng):
    prev = rng.uniform(0.05, 0.5, PB)
    p = PC + PB

    def draw_beta():
        b = np.zeros(p)
        ic = rng.choice(PC, 6, replace=False); ib = PC + rng.choice(PB, 10, replace=False)
        b[ic] = rng.normal(0, 1, 6); b[ib] = rng.normal(0, 2.2, 10)
        return b
    return dict(prev=prev, bE=draw_beta(), g=draw_beta(), inter=(rng.integers(PC), PC + rng.integers(PB)))


def make_X(n, rng, W):
    Xc = rng.normal(size=(n, PC)); Xb = (rng.uniform(size=(n, PB)) < W["prev"]).astype(float)
    return np.hstack([Xc, Xb])


def lin_pred(X, W, ref=None):
    """returns etaE, etaL scaled to the target SDs (scaling constants from ref sample)."""
    i, j = W["inter"]
    a = X @ W["bE"]; g = X @ W["g"]; nl = X[:, i] * (X[:, j] - W["prev"][j - PC])
    if ref is None:
        ref = dict(a=(a.mean(), a.std()), g=(g.mean(), g.std()), nl=(nl.mean(), nl.std()))
    za = (a - ref["a"][0]) / ref["a"][1]; zg = (g - ref["g"][0]) / ref["g"][1]; zn = (nl - ref["nl"][0]) / ref["nl"][1]
    e_raw = np.sqrt(0.85) * za + np.sqrt(0.15) * zn            # early driver, unit SD
    l_raw = RHO * e_raw + np.sqrt(1 - RHO ** 2) * zg           # late driver, unit SD
    return SD_E * e_raw, SD_L * l_raw, ref


def gen(n, rng, W, ref):
    X = make_X(n, rng, W)
    etaE, etaL, _ = lin_pred(X, W, ref)
    E = rng.exponential(size=n)
    r1 = LAM1 * np.exp(etaE); r2 = LAM2 * np.exp(etaL); r3 = LAM3 * np.exp(etaL)
    H1 = r1 * 365.0; H2 = r2 * 365.0
    t = np.where(E < H1, E / r1, np.where(E < H1 + H2, 365.0 + (E - H1) / r2, 730.0 + (E - H1 - H2) / r3))
    c = rng.uniform(700, 2200, n)
    if CDEP:
        c = c * np.exp(-CDEP * (etaE / SD_E))                   # high-risk patients are followed for less time
    T = np.minimum(t, c); ev = t <= c
    T = np.ceil(T).clip(1)                                      # day resolution
    return X, T, ev, etaE, etaL


# ---------------------------------------------------------------- metric
def c_parts(t, e, scores):
    comp = e[:, None] & (t[:, None] < t[None, :])
    rc = comp.sum(1).astype(float)
    per = np.digitize(t, CUTS)
    out = {}
    for k, s in scores.items():
        gt = s[:, None] > s[None, :]; eq = s[:, None] == s[None, :]
        conc = (gt & comp).sum(1) + 0.5 * (eq & comp).sum(1)
        out[k] = [conc.sum() / rc.sum()] + [conc[per == q].sum() / rc[per == q].sum() for q in range(3)]
    shares = [rc[per == q].sum() / rc.sum() for q in range(3)]
    return out, shares


# ---------------------------------------------------------------- Kaplan-Meier pieces
def km_table(t, e):
    u, inv = np.unique(t, return_inverse=True)
    d = np.bincount(inv, weights=e.astype(float), minlength=len(u))
    cnt = np.bincount(inv, minlength=len(u)).astype(float)
    Y = len(t) - np.concatenate([[0.0], np.cumsum(cnt)[:-1]])
    S = np.cumprod(1.0 - d / Y)
    return u, d, Y, S, inv


def int_S(u, S, x):
    """I(x) = integral_0^x S_hat, S_hat = 1 before u[0], S[k] on [u[k], u[k+1])."""
    x = np.atleast_1d(x).astype(float)
    grid = np.concatenate([[0.0], u]); val = np.concatenate([[1.0], S])
    seg = np.diff(grid) * val[:-1]; cum = np.concatenate([[0.0], np.cumsum(seg)])
    k = np.searchsorted(grid, x, side="right") - 1
    return cum[k] + (x - grid[k]) * val[k]


def pv_rmst_ij(t, e, taus):
    """Infinitesimal-jackknife pseudo-values of RMST (Bouaziz 2023 / Parner 2023 form)."""
    n = len(t); u, d, Y, S, inv = km_table(t, e)
    H = Y / n; dL = d / Y
    out = np.empty((n, len(taus)))
    for j, tau in enumerate(taus):
        A = np.where(u <= tau, int_S(u, S, tau) - int_S(u, S, u), 0.0)
        G = np.cumsum(A * dL / H)
        out[:, j] = int_S(u, S, tau)[0] - e * (t <= tau) * A[inv] / H[inv] + G[inv]
    return out


def pv_surv_ij(t, e, times):
    n = len(t); u, d, Y, S, inv = km_table(t, e)
    H = Y / n; dL = d / Y; G = np.cumsum(dL / H)
    out = np.empty((n, len(times)))
    for j, s in enumerate(times):
        k = np.searchsorted(u, s, side="right") - 1
        St = S[k] if k >= 0 else 1.0
        kk = np.minimum(inv, k)
        out[:, j] = St * (1.0 - e * (t <= s) / H[inv] + np.where(kk >= 0, G[np.maximum(kk, 0)], 0.0))
    return out


def rmst_km(t, e, tau):
    u, d, Y, S, _ = km_table(t, e)
    return int_S(u, S, tau)[0]


def pv_rmst_exact(t, e, taus):
    n = len(t); out = np.empty((n, len(taus))); idx = np.arange(n)
    full = [rmst_km(t, e, tau) for tau in taus]
    for i in range(n):
        m = idx != i
        for j, tau in enumerate(taus):
            out[i, j] = n * full[j] - (n - 1) * rmst_km(t[m], e[m], tau)
    return out


def km_cens_G(t, e):
    """left-continuous KM of the censoring distribution, evaluated by a function."""
    u, d, Y, S, _ = km_table(t, ~e)

    def G(x):
        k = np.searchsorted(u, x, side="left") - 1
        return np.where(k >= 0, S[np.maximum(k, 0)], 1.0)
    return G


# ---------------------------------------------------------------- learners
def cox_ridge(X, t, e, alpha, iters=25):
    o = np.argsort(-t, kind="stable"); X = X[o]; e = e[o].astype(bool)
    p = X.shape[1]; b = np.zeros(p)
    for _ in range(iters):
        w = np.exp(np.clip(X @ b, -15, 15)); S0 = np.cumsum(w)
        M = (np.cumsum(X * w[:, None], 0) / S0[:, None])[e]
        L = np.cumsum((e / S0)[::-1])[::-1]
        g = X[e].sum(0) - M.sum(0) - alpha * b
        Hm = (X * (w * L)[:, None]).T @ X - M.T @ M; Hm[np.diag_indices(p)] += alpha
        step = np.linalg.solve(Hm, g); b = b + step
        if np.abs(step).max() < 1e-6:
            break
    return b


def fit_pv(Xtr, Ytr, Xte, seed, ridge_alpha=300.0, w=None, leaf=12, mf=0.35, parts=False):
    """multi-output ridge + extra trees on standardised pseudo-values; returns RISK (higher = worse)."""
    Yz = (Ytr - Ytr.mean(0)) / Ytr.std(0)
    w = np.ones(Yz.shape[1]) / Yz.shape[1] if w is None else np.asarray(w) / np.sum(w)
    r = Ridge(alpha=ridge_alpha).fit(Xtr, Yz).predict(Xte).reshape(len(Xte), -1) @ w
    et = ExtraTreesRegressor(300, min_samples_leaf=leaf, max_features=mf, n_jobs=3, random_state=seed)
    f = et.fit(Xtr, Yz).predict(Xte).reshape(len(Xte), -1) @ w
    risk = -(nscore(r) + nscore(f)) / 2
    return (risk, -r, -f) if parts else risk


EDGES = np.array([0, 180, 365, 545, 730, 1095, 1460, 2200.0 * 3])


def person_period(X, t, e):
    rows, kk, yy = [], [], []
    for k in range(len(EDGES) - 1):
        a, b = EDGES[k], EDGES[k + 1]
        ev_here = e & (t > a) & (t <= b)
        full = t > b
        m = ev_here | full                      # the interval where censoring happens is dropped
        rows.append(np.where(m)[0]); kk.append(np.full(m.sum(), k)); yy.append(ev_here[m].astype(float))
    i = np.concatenate(rows); k = np.concatenate(kk); y = np.concatenate(yy)
    return i, k, y


def dt_summaries(h, pair_w):
    """h: n x K interval hazards. returns dict of risk scores."""
    K = h.shape[1]; h = np.clip(h, 1e-6, 1 - 1e-6)
    S = np.cumprod(1 - h, 1); Sprev = np.hstack([np.ones((len(h), 1)), S[:, :-1]])
    wid = np.diff(EDGES)
    area = (Sprev + S) / 2 * wid
    lg = np.log(h / (1 - h))
    return dict(
        EM=(-np.log(S)).sum(1),
        negRMST1095=-area[:, :5].sum(1), negRMST1460=-area[:, :6].sum(1), negRMSTall=-area.sum(1),
        F365=1 - S[:, 1], F730=1 - S[:, 3], F1460=1 - S[:, 5],
        haz_early=lg[:, :2].mean(1), haz_late=lg[:, 2:].mean(1),
        haz_pairw=lg @ pair_w, haz_mean=lg.mean(1))


XGBP = dict(eta=0.05, subsample=0.8, colsample_bytree=0.5, min_child_weight=5, reg_lambda=5.0, verbosity=0, nthread=2)


def run_rep(seed):
    rng = np.random.default_rng(seed)
    W = make_world(rng)
    _, _, ref = lin_pred(make_X(20000, rng, W), W)
    Xtr, t, e, _, _ = gen(NTR, rng, W, ref)
    Xte, tt, ee, etaE, etaL = gen(NTE, rng, W, ref)
    mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-9
    Ztr, Zte = (Xtr - mu) / sd, (Xte - mu) / sd
    sc = {}
    # training pair shares by period of the earlier event
    comp = (e[:, None] & (t[:, None] < t[None, :])).sum(1).astype(float)
    per = np.digitize(t, CUTS); share = np.array([comp[per == q].sum() for q in range(3)]) / comp.sum()
    kint = np.digitize(t, EDGES[1:-1], right=True)
    pair_w = np.array([comp[kint == k].sum() for k in range(len(EDGES) - 1)]) / comp.sum()

    # ---- oracle static scores
    sc["oracle_E"] = etaE; sc["oracle_L"] = etaL
    for w in (0.8, 0.65, 0.5):
        sc[f"oracle_w{w}"] = w * etaE + (1 - w) * etaL
    sc["oracle_pairshare"] = share[0] * etaE + (1 - share[0]) * etaL

    # ---- Cox family
    b = cox_ridge(Ztr, t, e, 30.0); sc["cox"] = Zte @ b
    es = e & (t <= 365); ts = np.minimum(t, 365.0)
    bs = cox_ridge(Ztr, ts, es, 30.0); sc["cox_stop365"] = Zte @ bs
    m = t > 365
    bl = cox_ridge(Ztr[m], t[m] - 365, e[m], 60.0); sc["cox_lm365"] = Zte @ bl
    for w in (0.15, 0.3, 0.45):
        sc[f"cox_stop+lm_w{w}"] = (1 - w) * nscore(sc["cox_stop365"]) + w * nscore(sc["cox_lm365"])
    # same merge in log-hazard units, weights = pair shares (principled version)
    sc["cox_stop+lm_loghaz_pairshare"] = share[0] * sc["cox_stop365"] + (1 - share[0]) * sc["cox_lm365"]
    # risk-set-size weighted Cox is approximated by the pair ranker; here: xgb cox as tree member
    dtr = xgb.DMatrix(Xtr, label=np.where(e, t, -t)); dte = xgb.DMatrix(Xte)
    sc["xgbcox"] = xgb.train(dict(XGBP, objective="survival:cox", max_depth=2), dtr, 300).predict(dte, output_margin=True)

    # ---- RMST pseudo-value family
    H3 = (365.0, 730.0, 1095.0)
    P3 = pv_rmst_ij(t, e, H3)
    sc["rmst_cur"], sc["rmst_cur_ridge"], sc["rmst_cur_et"] = fit_pv(Ztr, P3, Zte, seed, parts=True)
    for a in (30.0, 3000.0):
        sc[f"rmst_ridge_a{int(a)}"] = fit_pv(Ztr, P3, Zte, seed, ridge_alpha=a, parts=True)[1]
    for leaf in (5, 40):
        sc[f"rmst_et_leaf{leaf}"] = fit_pv(Ztr, P3, Zte, seed, leaf=leaf, parts=True)[2]
    sc["rmst_365only"] = fit_pv(Ztr, P3[:, :1], Zte, seed)
    sc["rmst_1095only"] = fit_pv(Ztr, P3[:, 2:], Zte, seed)
    H5 = (365.0, 730.0, 1095.0, 1460.0, 1825.0); P5 = pv_rmst_ij(t, e, H5)
    sc["rmst_5h_to1825"] = fit_pv(Ztr, P5, Zte, seed)
    sc["rmst_1825only"] = fit_pv(Ztr, P5[:, 4:], Zte, seed)
    H6 = (180.0, 365.0, 545.0, 730.0, 1095.0, 1460.0); P6 = pv_rmst_ij(t, e, H6)
    PS = pv_surv_ij(t, e, H6)
    sc["survprob_6t"] = fit_pv(Ztr, PS, Zte, seed)
    # windows (unconditional): differences of RMST pseudo-values
    Wd = np.column_stack([P5[:, 0], P5[:, 1] - P5[:, 0], P5[:, 3] - P5[:, 1]])
    sc["rmst_windows_pairw"] = fit_pv(Ztr, Wd, Zte, seed, w=share)
    # landmark (conditional) RMST: only patients still at risk at 365 / 730
    m1 = t > 365; PL1 = pv_rmst_ij(t[m1] - 365, e[m1], (365.0, 730.0, 1095.0))
    sc["rmst_lm365"] = fit_pv(Ztr[m1], PL1, Zte, seed, leaf=12)
    m2 = t > 730; PL2 = pv_rmst_ij(t[m2] - 730, e[m2], (365.0, 730.0))
    sc["rmst_lm730"] = fit_pv(Ztr[m2], PL2, Zte, seed, leaf=12)
    early = fit_pv(Ztr, P3[:, :1], Zte, seed)
    for w in (0.15, 0.3, 0.45):
        sc[f"rmst365+lm365_w{w}"] = (1 - w) * nscore(early) + w * nscore(sc["rmst_lm365"])
        sc[f"rmst_cur+lm365_w{w}"] = (1 - w) * nscore(sc["rmst_cur"]) + w * nscore(sc["rmst_lm365"])
    sc["rmst_3stage_pairshare"] = share[0] * nscore(early) + share[1] * nscore(sc["rmst_lm365"]) + share[2] * nscore(sc["rmst_lm730"])
    # censoring-stratified pseudo-values (3 strata of a fitted censoring score)
    bc = cox_ridge(Ztr, t, ~e, 100.0); cs = Ztr @ bc
    strat = np.digitize(cs, np.quantile(cs, [1 / 3, 2 / 3]))
    Pst = np.empty_like(P3)
    for q in range(3):
        Pst[strat == q] = pv_rmst_ij(t[strat == q], e[strat == q], H3)
    sc["rmst_cur_stratPV"] = fit_pv(Ztr, Pst, Zte, seed)

    # ---- discrete-time hazard (person-period) models
    i, k, y = person_period(Xtr, t, e)
    K = len(EDGES) - 1
    te_i = np.repeat(np.arange(NTE), K); te_k = np.tile(np.arange(K), NTE)
    for depth in (1, 2):
        d1 = xgb.DMatrix(np.column_stack([Xtr[i], k]), label=y)
        bst = xgb.train(dict(XGBP, objective="binary:logistic", max_depth=depth), d1, 300)
        h = bst.predict(xgb.DMatrix(np.column_stack([Xte[te_i], te_k]))).reshape(NTE, K)
        for nm, v in dt_summaries(h, pair_w).items():
            if depth == 2 or nm == "EM":
                sc[f"dtxgb_d{depth}_{nm}"] = v
    # linear discrete-time: PH-like, and time-varying coefficients (period x feature)
    D = np.eye(K)[k]; late = (k >= 2).astype(float)[:, None]
    Dte = np.eye(K)[te_k]; late_te = (te_k >= 2).astype(float)[:, None]
    lr = LogisticRegression(C=0.02, max_iter=500).fit(np.hstack([Ztr[i], D]), y)
    h = lr.predict_proba(np.hstack([Zte[te_i], Dte]))[:, 1].reshape(NTE, K)
    sc["dtlogit_ph_EM"] = dt_summaries(h, pair_w)["EM"]
    lr = LogisticRegression(C=0.02, max_iter=500).fit(np.hstack([Ztr[i], Ztr[i] * late, D]), y)
    h = lr.predict_proba(np.hstack([Zte[te_i], Zte[te_i] * late_te, Dte]))[:, 1].reshape(NTE, K)
    for nm, v in dt_summaries(h, pair_w).items():
        sc[f"dtlogit_tve_{nm}"] = v

    # ---- IPCW horizon classifiers (Vock-style), three horizons
    G = km_cens_G(t, e); hs = []
    for hz in (150.0, 300.0, 540.0):
        known = (e & (t <= hz)) | (t > hz)
        yb = (e & (t <= hz))[known].astype(float); wt = 1.0 / np.clip(G(np.minimum(t, hz))[known], 0.05, None)
        lg = LogisticRegression(C=0.02, max_iter=500).fit(Ztr[known], yb, sample_weight=wt).decision_function(Zte)
        dh = xgb.DMatrix(Xtr[known], label=yb, weight=wt)
        xg = xgb.train(dict(XGBP, objective="binary:logistic", max_depth=2), dh, 150).predict(dte, output_margin=True)
        hs.append((nscore(lg) + nscore(xg)) / 2)
        sc[f"ipcw_h{int(hz)}"] = hs[-1]
    sc["ipcw_3h"] = np.mean(hs, 0)

    # ---- blends (normal scores, equal weights)
    def blend(*names):
        return np.mean([nscore(sc[n]) for n in names], 0)
    sc["BL_base"] = blend("cox", "rmst_cur", "xgbcox")
    sc["BL_rmst->5h"] = blend("cox", "rmst_5h_to1825", "xgbcox")
    sc["BL_rmst->cur+lm.3"] = blend("cox", "rmst_cur+lm365_w0.3", "xgbcox")
    sc["BL+dtxgb2"] = blend("cox", "rmst_cur", "xgbcox", "dtxgb_d2_EM")
    sc["BL+ipcw"] = blend("cox", "rmst_cur", "xgbcox", "ipcw_3h")
    sc["BL+lmcox"] = blend("cox", "rmst_cur", "xgbcox", "cox_stop+lm_w0.3")
    sc["BL+rmstlm365"] = blend("cox", "rmst_cur", "xgbcox", "rmst_lm365")
    sc["BL+dtlogit_tve"] = blend("cox", "rmst_cur", "xgbcox", "dtlogit_tve_haz_pairw")
    for w in (0.1, 0.2, 0.3):
        sc[f"BL_base+late_w{w}"] = (1 - w) * nscore(sc["BL_base"]) + w * nscore(blend("cox_lm365", "rmst_lm365"))

    res, sh_te = c_parts(tt, ee, sc)
    info = dict(ev=e.mean(), share=share, share_te=sh_te, med_cens=np.median(t[~e]), med_ev=np.median(t[e]), ev365=(e & (t <= 365)).mean(),
                n_lm365=m1.sum(), ev_lm365=e[m1].sum(), n_lm730=m2.sum(), ev_lm730=e[m2].sum(),
                pv_min=P3.min(0), pv_max=P3.max(0), pv_sd=P3.std(0), pv5_sd=P5.std(0), ps_out=((PS < -0.02) | (PS > 1.02)).mean(0), ps_min=PS.min(0), ps_max=PS.max(0), ps_sd=PS.std(0))
    if seed == 0:
        ex = pv_rmst_exact(t, e, H3)
        info["ij_maxabs"] = np.abs(ex - P3).max(0); info["ij_corr"] = [np.corrcoef(ex[:, j], P3[:, j])[0, 1] for j in range(3)]
        info["ex_sd"] = ex.std(0)
    return res, info


if __name__ == "__main__":
    t0 = time.time(); allres = []; infos = []
    for s in range(NREP):
        r, inf = run_rep(s); allres.append(r); infos.append(inf)
        np.savez(OUT, A=np.array([[rr[n] for n in rr] for rr in allres]), names=np.array(list(r.keys())),
                 share=np.array([i["share"] for i in infos]), share_te=np.array([i["share_te"] for i in infos]),
                 misc=np.array([[i["ev"], i["ev365"], i["med_cens"], i["med_ev"], i["n_lm365"], i["ev_lm365"], i["n_lm730"], i["ev_lm730"]] for i in infos]),
                 pv_sd=np.array([i["pv5_sd"] for i in infos]), pv_min=np.array([i["pv_min"] for i in infos]), pv_max=np.array([i["pv_max"] for i in infos]),
                 ps_out=np.array([i["ps_out"] for i in infos]), ps_min=np.array([i["ps_min"] for i in infos]), ps_max=np.array([i["ps_max"] for i in infos]), ps_sd=np.array([i["ps_sd"] for i in infos]))
        print(f"rep {s} done {time.time() - t0:.0f}s  ev={inf['ev']:.3f} share={np.round(inf['share'], 3)}", flush=True)
    names = list(allres[0].keys())
    A = np.array([[r[n] for n in names] for r in allres])          # rep x model x 4
    print("INFO0", {k: (np.round(v, 4) if not np.isscalar(v) else round(float(v), 4)) for k, v in infos[0].items()})
    for key in ("ev", "ev365", "med_cens", "med_ev", "n_lm365", "ev_lm365", "n_lm730", "ev_lm730"):
        print(key, round(float(np.mean([i[key] for i in infos])), 3))
    print("share_train", np.round(np.mean([i["share"] for i in infos], 0), 3), "share_test", np.round(np.mean([i["share_te"] for i in infos], 0), 3))
    print("pv_sd(365,730,1095)", np.round(np.mean([i["pv_sd"] for i in infos], 0), 1), "pv5_sd", np.round(np.mean([i["pv5_sd"] for i in infos], 0), 1))
    print("pv_min", np.round(np.mean([i["pv_min"] for i in infos], 0), 1), "pv_max", np.round(np.mean([i["pv_max"] for i in infos], 0), 1))
    print("share of surv-prob pseudo-values outside [-0.02,1.02] at (180,365,545,730,1095,1460):", np.round(np.mean([i["ps_out"] for i in infos], 0), 3))
    print("surv-prob PV min", np.round(np.mean([i["ps_min"] for i in infos], 0), 3), "max", np.round(np.mean([i["ps_max"] for i in infos], 0), 3), "sd", np.round(np.mean([i["ps_sd"] for i in infos], 0), 3))
    m = A.mean(0); se = A.std(0, ddof=1) / np.sqrt(NREP)
    def dref(ref):
        j = names.index(ref); D = A - A[:, j:j + 1, :]
        return D.mean(0), D.std(0, ddof=1) / np.sqrt(NREP)
    dc, dcs = dref("cox"); dr, drs = dref("rmst_cur"); db, dbs = dref("BL_base")
    print(f"\nRHO={RHO} CDEP={CDEP} reps={NREP}\n{'model':34s}  C_all   yr1    yr2    later | d_vs_cox(se)   d_vs_rmst_cur(se)  d_vs_BLbase(se) | d_later_vs_rmst")
    for j, n in enumerate(names):
        print(f"{n:34s} {m[j,0]:.4f} {m[j,1]:.4f} {m[j,2]:.4f} {m[j,3]:.4f} | {dc[j,0]:+.4f}({dcs[j,0]:.4f}) {dr[j,0]:+.4f}({drs[j,0]:.4f}) {db[j,0]:+.4f}({dbs[j,0]:.4f}) | {dr[j,3]:+.4f}({drs[j,3]:.4f})")
