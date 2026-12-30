"""Synthetic check of tree-ensemble options for small survival data.
No competition data is used. Shapes only: 1,146 train rows, 60 columns (8 continuous, 52 binary), ~47% censored.
Usage: python sim.py <world A|B> <n_reps> <out.json> [quick]
"""
import sys, json, time, warnings
import numpy as np
from scipy.stats import norm, rankdata, spearmanr
from lifelines.utils import concordance_index
import xgboost as xgb

warnings.filterwarnings("ignore")
import os
PC, PB = 8, 52
SIGNAL = float(os.environ.get("SIM_SIGNAL", "0.6"))
NONLIN = float(os.environ.get("SIM_NONLIN", "1.0"))
N_TRAIN, N_TEST = 1146, 3000

# ---------------------------------------------------------------- world
wr = np.random.default_rng(2026)
PREV = wr.uniform(0.03, 0.40, PB); PREV[0] = 0.025          # column 0 = rare subgroup
A_B = np.log(PREV / (1 - PREV))
LOAD_B = wr.choice([0.0, 0.5, 1.0], PB)
LOAD_C = wr.choice([0.0, 0.3, 0.6], PC)
BETA_B_A = np.where(wr.random(PB) < 0.35, wr.normal(0, 0.35, PB), 0.0); BETA_B_A[0] = 0.8
BETA_C_A = np.where(wr.random(PC) < 0.5, wr.normal(0, 0.25, PC), 0.0)
BETA_B_B = np.where(wr.random(PB) < 0.15, wr.normal(0, 0.35, PB), 0.0); BETA_B_B[0] = 0.8


def make_X(rng, n, shift=False):
    f = rng.normal(0.6 if shift else 0.0, 1.0, n)
    Z = LOAD_C * f[:, None] + np.sqrt(1 - LOAD_C ** 2) * rng.normal(size=(n, PC))
    Xc = Z.copy()
    Xc[:, 0] = np.exp(0.7 * Z[:, 0])                         # skewed, like years since diagnosis
    Xc[:, 1] = np.floor(np.exp(0.5 * Z[:, 1] + 0.5))         # a count
    a = A_B.copy()
    if shift:
        a[0] = np.log(0.30 / 0.70)                           # rare subgroup becomes common
    Xb = (rng.random((n, PB)) < 1 / (1 + np.exp(-(a + LOAD_B * f[:, None])))).astype(float)
    return np.hstack([Xc, Xb]), Z


def eta_raw(world, X, Z):
    Xb = X[:, PC:]
    if world == "A":                                         # mostly linear
        e = Xb @ BETA_B_A + Z @ BETA_C_A + 0.3 * (Z[:, 2] > 0.8)
    else:                                                    # linear part + thresholds + interactions
        e = (Xb @ BETA_B_A + Z @ BETA_C_A
             + NONLIN * (0.7 * (Z[:, 0] > 0.67) + 0.6 * Xb[:, 1] * Xb[:, 2]
                         + 0.6 * Xb[:, 3] * (Z[:, 2] < -0.3) - 0.5 * Xb[:, 4] * Xb[:, 5]
                         + 0.35 * np.abs(Z[:, 3]) + 0.5 * (X[:, 1] >= 4)))
    return e


_cal = {}


def calibrate(world):
    if world in _cal:
        return _cal[world]
    rng = np.random.default_rng(7)
    X, Z = make_X(rng, 200000)
    e = eta_raw(world, X, Z)
    mu, sd = e.mean(), e.std()
    _cal[world] = (mu, sd)
    return mu, sd


def make_data(world, rng, n, shift=False, cmax=None):
    X, Z = make_X(rng, n, shift)
    mu, sd = calibrate(world)
    eta = SIGNAL * (eta_raw(world, X, Z) - mu) / sd
    if world == "A":
        eps = np.log(rng.exponential(size=n)) * 0.78 + 0.45   # Gumbel-min: Weibull, proportional hazards
        sig = 1.0
    else:
        eps = rng.normal(size=n)                              # log-normal, non-proportional
        sig = np.exp(0.35 * (X[:, PC + 6] - 0.3))             # spread depends on a covariate
    logT = np.log(500.0) - eta + sig * eps
    T = np.exp(logT)
    C = rng.uniform(150, cmax, n)
    time_ = np.minimum(T, C); event = (T <= C)
    return X, np.maximum(time_, 1.0), event, eta


def find_cmax(world):
    rng = np.random.default_rng(11)
    best = None
    for cmax in [700, 900, 1100, 1300, 1500, 1800, 2200, 2600, 3200]:
        _, _, e, _ = make_data(world, rng, 60000, cmax=cmax)
        cr = 1 - e.mean()
        if best is None or abs(cr - 0.47) < abs(best[1] - 0.47):
            best = (cmax, cr)
    return best


def cidx(t, e, risk):
    return concordance_index(t, -np.asarray(risk), e)


def zs(r):
    return norm.ppf((rankdata(r) - 0.5) / len(r))


# ---------------------------------------------------------------- models
def std_fit(X):
    mu = X.mean(0); sd = X.std(0); sd[sd == 0] = 1
    mu[PC:] = 0; sd[PC:] = 1                                  # leave 0/1 columns alone
    return mu, sd


def m_cox(Xtr, t, e, Xs):
    from sksurv.linear_model import CoxPHSurvivalAnalysis
    from sksurv.util import Surv
    mu, sd = std_fit(Xtr)
    m = CoxPHSurvivalAnalysis(alpha=30.0).fit((Xtr - mu) / sd, Surv.from_arrays(e, t))
    return [m.predict((x - mu) / sd) for x in Xs]


AFT = dict(objective="survival:aft", aft_loss_distribution="normal", aft_loss_distribution_scale=1.2,
           max_depth=2, eta=0.03, subsample=0.7, colsample_bynode=0.35, min_child_weight=10,
           reg_lambda=5, tree_method="hist", verbosity=0, nthread=2)


def aft_dm(X, t=None, e=None):
    d = xgb.DMatrix(X)
    if t is not None:
        d.set_float_info("label_lower_bound", t)
        d.set_float_info("label_upper_bound", np.where(e, t, np.inf))
    return d


def m_aft(Xtr, t, e, Xs, seed=0, rounds=300, idx=None, **over):
    p = dict(AFT, seed=seed); p.update(over)
    if idx is not None:
        Xtr, t, e = Xtr[idx], t[idx], e[idx]
    b = xgb.train(p, aft_dm(Xtr, t, e), rounds)
    return [-np.log(b.predict(xgb.DMatrix(x))) for x in Xs]


def m_xgbcox(Xtr, t, e, Xs, seed=0, rounds=300):
    p = dict(AFT, seed=seed, objective="survival:cox")
    for k in ("aft_loss_distribution", "aft_loss_distribution_scale"):
        p.pop(k)
    b = xgb.train(p, xgb.DMatrix(Xtr, label=np.where(e, t, -t)), rounds)
    return [b.predict(xgb.DMatrix(x), output_margin=True) for x in Xs]


def gehan_obj(logt, ev):
    n = len(logt)

    def obj(pred, dtrain):
        r = logt - pred
        o = np.argsort(r, kind="stable")
        ev_o = ev[o].astype(float)
        greater = n - 1 - np.arange(n)                         # residuals larger than mine
        ev_less = np.cumsum(ev_o) - ev_o                       # event residuals smaller than mine
        g_o = (ev_o * greater - ev_less) / n
        g = np.empty(n); g[o] = g_o
        return g, np.ones(n)
    return obj


def m_gehan(Xtr, t, e, Xs, seed=0, rounds=300):
    lt = np.log(t)
    p = dict(max_depth=2, eta=0.1, subsample=0.7, colsample_bynode=0.35, min_child_weight=10, reg_lambda=5,
             tree_method="hist", verbosity=0, nthread=2, seed=seed, base_score=float(lt.mean()), disable_default_eval_metric=1)
    d = xgb.DMatrix(Xtr, label=lt)
    # subsample changes row set per round, but the custom objective sees all rows: fine
    b = xgb.train(p, d, rounds, obj=gehan_obj(lt, e))
    return [-b.predict(xgb.DMatrix(x), output_margin=True) for x in Xs]


def m_rsf(Xtr, t, e, Xs, extra=False, leaf=20, mf=0.3, seed=0):
    from sksurv.ensemble import RandomSurvivalForest, ExtraSurvivalTrees
    from sksurv.util import Surv
    cls = ExtraSurvivalTrees if extra else RandomSurvivalForest
    m = cls(n_estimators=300, min_samples_leaf=leaf, min_samples_split=2 * leaf, max_features=mf,
            n_jobs=3, random_state=seed, low_memory=True).fit(Xtr, Surv.from_arrays(e, t))
    return [m.predict(x) for x in Xs]


def m_gbsa(Xtr, t, e, Xs, seed=0):
    from sksurv.ensemble import GradientBoostingSurvivalAnalysis
    from sksurv.util import Surv
    m = GradientBoostingSurvivalAnalysis(loss="coxph", learning_rate=0.05, n_estimators=200, max_depth=2,
                                         subsample=0.7, max_features=0.35, min_samples_leaf=15,
                                         random_state=seed).fit(Xtr, Surv.from_arrays(e, t))
    return [m.predict(x) for x in Xs]


def m_cat(Xtr, t, e, Xs, seed=0, lr=0.03, its=400):
    from catboost import CatBoostRegressor
    m = CatBoostRegressor(loss_function="Cox", depth=3, learning_rate=lr, iterations=its, l2_leaf_reg=5,
                          rsm=0.35, subsample=0.7, bootstrap_type="Bernoulli", verbose=0, random_seed=seed,
                          thread_count=2)
    m.fit(Xtr, np.where(e, t, -t))
    return [m.predict(x) for x in Xs]


# ---------------------------------------------------------------- oblique survival forest in numpy
def _logrank(g, ev):
    n = len(g); at = n - np.arange(n)
    n1 = np.cumsum(g[::-1])[::-1]
    a, b = n1[ev], at[ev]
    V = (a * (b - a) / (b * b)).sum()
    if V <= 0:
        return 0.0
    return ((g & ev).sum() - (a / b).sum()) ** 2 / V


def _cox_step(Z, ev):
    """One Newton step from beta = 0 for a Cox model; rows sorted by time ascending."""
    n, m = Z.shape
    at = (n - np.arange(n))[:, None]
    S1 = np.cumsum(Z[::-1], 0)[::-1] / at
    S2 = np.cumsum((Z[:, :, None] * Z[:, None, :])[::-1], 0)[::-1] / at[:, :, None]
    g = (Z[ev] - S1[ev]).sum(0)
    H = (S2[ev] - S1[ev][:, :, None] * S1[ev][:, None, :]).sum(0)
    H[np.diag_indices(m)] += 1e-3 * max(1.0, np.trace(H) / m)
    return np.linalg.solve(H, g)


class ObliqueSurvForest:
    def __init__(self, n_tree=300, mtry=8, leaf_obs=10, leaf_events=3, n_cut=5, min_stat=3.84, n_retry=3, seed=0):
        self.__dict__.update(locals()); del self.__dict__["self"]

    def fit(self, X, t, e):
        rng = np.random.default_rng(self.seed)
        o = np.argsort(t, kind="stable"); X, t, e = X[o], t[o], e[o].astype(bool)
        self.grid = np.quantile(t[e], np.linspace(0.05, 0.95, 19))
        n, p = X.shape; self.trees = []
        for _ in range(self.n_tree):
            idx = np.sort(rng.integers(0, n, n))                # bootstrap, kept in time order
            nodes = []                                          # (feats, mu, sd, beta, cut, left, right) or ("leaf", value)
            self._grow(X, t, e, idx, nodes, rng)
            self.trees.append(nodes)
        return self

    def _leaf(self, t, e, idx):
        tt, ee = t[idx], e[idx]
        inc = ee / (len(idx) - np.arange(len(idx)))
        ch = np.concatenate([[0.0], np.cumsum(inc)])
        return float(ch[np.searchsorted(tt, self.grid, side="right")].sum())

    def _grow(self, X, t, e, idx, nodes, rng):
        me = len(nodes); nodes.append(None)
        ev = e[idx]
        if len(idx) >= 2 * self.leaf_obs and ev.sum() >= 2 * self.leaf_events:
            for _ in range(self.n_retry):
                feats = rng.choice(X.shape[1], self.mtry, replace=False)
                Zr = X[idx][:, feats]; sd = Zr.std(0); keep = sd > 0
                if keep.sum() == 0:
                    continue
                feats, Zr, sd = feats[keep], Zr[:, keep], sd[keep]; mu = Zr.mean(0)
                Z = (Zr - mu) / sd
                try:
                    beta = _cox_step(Z, ev)
                except np.linalg.LinAlgError:
                    continue
                lc = Z @ beta
                cuts = np.unique(np.quantile(lc, rng.uniform(0.1, 0.9, self.n_cut)))
                best = (self.min_stat, None)
                for c in cuts:
                    g = lc > c; ng = g.sum()
                    if min(ng, len(g) - ng) < self.leaf_obs or min(ev[g].sum(), ev[~g].sum()) < self.leaf_events:
                        continue
                    s = _logrank(g, ev)
                    if s > best[0]:
                        best = (s, c)
                if best[1] is not None:
                    g = lc > best[1]
                    left = self._grow(X, t, e, idx[~g], nodes, rng)
                    right = self._grow(X, t, e, idx[g], nodes, rng)
                    nodes[me] = (feats, mu, sd, beta, best[1], left, right)
                    return me
        nodes[me] = ("leaf", self._leaf(t, e, idx))
        return me

    def predict(self, X):
        out = np.zeros(len(X))
        for nodes in self.trees:
            stack = [(0, np.arange(len(X)))]
            while stack:
                k, rows = stack.pop()
                nd = nodes[k]
                if isinstance(nd[0], str):
                    out[rows] += nd[1]; continue
                feats, mu, sd, beta, cut, left, right = nd
                g = ((X[rows][:, feats] - mu) / sd) @ beta > cut
                if (~g).any():
                    stack.append((left, rows[~g]))
                if g.any():
                    stack.append((right, rows[g]))
        return out / len(self.trees)


def m_orsf(Xtr, t, e, Xs, seed=0, n_tree=100, leaf_obs=10):
    m = ObliqueSurvForest(n_tree=n_tree, seed=seed, leaf_obs=leaf_obs).fit(Xtr, t, e)
    return [m.predict(x) for x in Xs]


# ---------------------------------------------------------------- one replicate
def one_rep(world, rep, cmax, quick=False):
    rng = np.random.default_rng(1000 * (1 if world == "A" else 2) + rep)
    Xtr, t, e, _ = make_data(world, rng, N_TRAIN, cmax=cmax)
    Xte, tt, te, eta_te = make_data(world, rng, N_TEST, cmax=cmax)
    Xsh, ts, es, eta_sh = make_data(world, rng, N_TEST, shift=True, cmax=cmax)
    Xs = [Xte, Xsh]
    P = {}; T = {}

    def run(name, fn, *a, **k):
        t0 = time.time(); P[name] = fn(*a, **k); T[name] = round(time.time() - t0, 2)

    P["oracle"] = [eta_te, eta_sh]
    run("cox_ridge", m_cox, Xtr, t, e, Xs)
    run("aft_user", m_aft, Xtr, t, e, Xs)
    med = float(np.median(t))
    run("aft_basescore", m_aft, Xtr, t, e, Xs, base_score=med)
    run("aft_basescore_150", m_aft, Xtr, t, e, Xs, base_score=med, rounds=150)
    run("aft_logistic", m_aft, Xtr, t, e, Xs, base_score=med, aft_loss_distribution="logistic")
    run("aft_extreme", m_aft, Xtr, t, e, Xs, base_score=med, aft_loss_distribution="extreme")
    run("aft_depth4_leaf", m_aft, Xtr, t, e, Xs, base_score=med, max_depth=4, min_child_weight=30)
    run("xgb_cox", m_xgbcox, Xtr, t, e, Xs)
    run("xgb_gehan", m_gehan, Xtr, t, e, Xs)
    # seeds vs subsample bags (10 each), with the base_score fix
    t0 = time.time()
    seeds = [m_aft(Xtr, t, e, Xs, seed=s, base_score=med) for s in range(1, 11)]
    P["aft_10seeds"] = [np.mean([zs(p[i]) for p in seeds], 0) for i in range(2)]
    bags = []
    for s in range(1, 11):
        r = np.random.default_rng(50 + s)
        idx = r.choice(N_TRAIN, int(0.8 * N_TRAIN), replace=False)
        bags.append(m_aft(Xtr, t, e, Xs, seed=s, idx=idx, base_score=med))
    P["aft_10bags80"] = [np.mean([zs(p[i]) for p in bags], 0) for i in range(2)]
    T["aft_30fits"] = round(time.time() - t0, 2)
    run("rsf_leaf20", m_rsf, Xtr, t, e, Xs)
    run("rsf_leaf50", m_rsf, Xtr, t, e, Xs, leaf=50)
    run("extra_trees_leaf20", m_rsf, Xtr, t, e, Xs, extra=True)
    run("catboost_cox_lr03", m_cat, Xtr, t, e, Xs)
    run("catboost_cox_lr10", m_cat, Xtr, t, e, Xs, lr=0.1, its=500)
    if not quick:
        run("sksurv_gbsa_cox", m_gbsa, Xtr, t, e, Xs)
        run("oblique_rsf", m_orsf, Xtr, t, e, Xs)

    res = {"world": world, "rep": rep, "cens": float(1 - e.mean()), "time": T, "c": {}, "c_shift": {},
           "rho_cox": {}, "rho_aft": {}, "blend2": None, "blend3": {}, "blend3_shift": {}, "train_c": {}}
    for k, (pt, ps) in P.items():
        res["c"][k] = cidx(tt, te, pt); res["c_shift"][k] = cidx(ts, es, ps)
        res["rho_cox"][k] = float(spearmanr(pt, P["cox_ridge"][0])[0])
        res["rho_aft"][k] = float(spearmanr(pt, P["aft_basescore"][0])[0])
    base_t = zs(P["cox_ridge"][0]) + zs(P["aft_basescore"][0])
    base_s = zs(P["cox_ridge"][1]) + zs(P["aft_basescore"][1])
    res["blend2"] = [cidx(tt, te, base_t), cidx(ts, es, base_s)]
    for k in P:
        if k in ("oracle", "cox_ridge", "aft_basescore"):
            continue
        res["blend3"][k] = cidx(tt, te, base_t + zs(P[k][0]))
        res["blend3_shift"][k] = cidx(ts, es, base_s + zs(P[k][1]))
    # default initial prediction check for AFT
    b0 = xgb.train(dict(AFT, seed=0), aft_dm(Xtr, t, e), 0)
    for nm, kw in (("aft_user", {}), ("aft_basescore", {"base_score": med})):
        res["train_c"][nm] = cidx(t, e, m_aft(Xtr, t, e, [Xtr], **kw)[0])
    res["aft_initial_pred"] = float(b0.predict(xgb.DMatrix(Xtr[:1]))[0])
    return res


if __name__ == "__main__":
    world, n_reps, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
    quick = len(sys.argv) > 4
    cmax, cr = find_cmax(world)
    print("world", world, "cmax", cmax, "censor rate", round(cr, 3), flush=True)
    allr = []
    for rep in range(n_reps):
        t0 = time.time()
        r = one_rep(world, rep, cmax, quick)
        allr.append(r)
        json.dump(allr, open(out, "w"))
        print(rep, round(time.time() - t0, 1), "s", {k: round(v, 4) for k, v in r["c"].items()}, flush=True)
        if rep == 0:
            print("times", r["time"], "aft initial pred", r["aft_initial_pred"], flush=True)
