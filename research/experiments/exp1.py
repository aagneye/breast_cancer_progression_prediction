"""Exploration only: feature blocks and two new model types, paired against the baseline."""
import os, sys, json
os.environ["OMP_NUM_THREADS"] = os.environ["OPENBLAS_NUM_THREADS"] = "1"
ROOT = "C:/Projects/breast_cancer_dectetion"
sys.path.insert(0, ROOT + "/src")
from concurrent.futures import ProcessPoolExecutor
from functools import partial
import numpy as np, pandas as pd
from scipy.optimize import minimize
from pfs99.features import build_features
from pfs99.models import CORE, _Model, PairRanker, RidgeCox, BoostedAft, MODELS
from pfs99.pipeline import load_split, normal_scores
from pfs99.validation import cross_validate, compare
from pfs99.schema import LANDMARK


def t2_aft(Z, y, e, alpha):
    """Linear AFT with Student-t (nu=2) errors, right censoring, ridge penalty on the weights."""
    n, k = Z.shape
    def f(p):
        b, a, ls = p[:k], p[k], p[k + 1]
        s = np.exp(ls); z = (y - a - Z @ b) / s; q = np.sqrt(2 + z * z)
        # event: log f = -1.5 log(2+z^2) - log s ; censored: S = 0.5 (1 - z/q)
        S = np.maximum(1 / (q * (q + z)), 1e-300)          # (1 - z/q)/2 = 1/(q(q+z))
        ll = np.where(e == 1, -3 * np.log(q) - ls, np.log(S))
        dz = np.where(e == 1, -3 * z / q**2, -(1 / q**3) / S)
        g_b = Z.T @ (dz / s) + alpha * b
        g_a = (dz / s).sum(); g_s = (dz * z).sum() + (e == 1).sum()
        return -ll.sum() + 0.5 * alpha * b @ b, np.concatenate([g_b, [g_a, g_s]])
    p0 = np.zeros(k + 2); p0[k] = np.median(y); p0[k + 1] = 0.0
    return minimize(f, p0, jac=True, method="L-BFGS-B", options={"maxiter": 500}).x


class T2Aft(_Model):
    def __init__(self, alpha=60.0, log_t=False, **k):
        super().__init__(**k); self.alpha, self.log_t = alpha, log_t
    def _y(self, t): return np.log(t) if self.log_t else np.log(t - LANDMARK)
    def _fit(self, X, t, e): self.p = t2_aft(X, self._y(t), e, self.alpha)
    def _risk(self, X): return -X @ self.p[:-2]


class T2Kernel(PairRanker):
    def __init__(self, alpha=2.0, **k): super().__init__(alpha=alpha, **k)
    def _fit(self, X, t, e):
        self.X = X; K = self._kernel(X, X); lam, U = np.linalg.eigh(K)
        keep = np.argsort(lam)[::-1][: self.components]; keep = keep[lam[keep] > 1e-8 * lam.max()]
        self.project = U[:, keep] / np.sqrt(lam[keep])
        self.beta = -t2_aft(K @ self.project, np.log(t - LANDMARK), e, self.alpha)[:-2]


class OffsetAft(_Model):
    """Boosting on the residual of a ridge Cox fit, given to xgboost as a base margin."""
    def _fit(self, X, t, e):
        import xgboost as xgb
        self.p = t2_aft(X, np.log(t - LANDMARK), e, 100.0)
        d = xgb.DMatrix(X, base_margin=self.p[-2] + X @ self.p[:-2])
        d.set_float_info("label_lower_bound", t - LANDMARK)
        d.set_float_info("label_upper_bound", np.where(e == 1, t - LANDMARK, np.inf))
        prm = {"objective": "survival:aft", "aft_loss_distribution": "normal", "aft_loss_distribution_scale": 1.2,
               "max_depth": 2, "eta": 0.03, "subsample": 0.7, "colsample_bynode": 0.35, "min_child_weight": 10,
               "lambda": 5.0, "nthread": 1, "seed": self.seed, "tree_method": "hist"}
        self.booster = xgb.train(prm, d, num_boost_round=150)
    def _risk(self, X):
        import xgboost as xgb
        return -np.log(self.booster.predict(xgb.DMatrix(X, base_margin=self.p[-2] + X @ self.p[:-2])))


NEW = {**MODELS, "t2": T2Aft, "t2_logt": partial(T2Aft, log_t=True), "t2_kernel": T2Kernel, "offset_aft": OffsetAft}


class AnyBlend:
    def __init__(self, names, blocks): self.names, self.blocks = names, blocks
    def fit(self, F, t, e): self.m = [NEW[n](blocks=self.blocks).fit(F, t, e) for n in self.names]; return self
    def risk(self, F): return np.mean([normal_scores(m.risk(F), np.zeros(len(F))) for m in self.m], axis=0)


BASE = ("cox", "pairs", "rmst", "aft")
minus = lambda *b: tuple(x for x in CORE if x not in b)
JOBS = {"base": (BASE, CORE)}
for b in ("vitals", "qol", "ecg", "contrast", "sparse", "schedule"): JOBS[f"+{b}"] = (BASE, CORE + (b,))
for b in ("burden", "action", "ecog", "partner", "codes", "prior_rad", "prior_sur"): JOBS[f"-{b}"] = (BASE, minus(b))
for n in ("t2", "t2_logt", "t2_kernel", "offset_aft", "cox", "aft"): JOBS[f"only {n}"] = ((n,), CORE)
JOBS["blend+t2"] = (BASE + ("t2",), CORE); JOBS["blend+t2_kernel"] = (BASE + ("t2_kernel",), CORE)
JOBS["blend+offset"] = (BASE + ("offset_aft",), CORE)
JOBS["blend+all3"] = (BASE + ("t2", "t2_kernel", "offset_aft"), CORE)


def data():
    s = load_split(ROOT + "/data/raw", "train"); b = s["base"]
    return build_features(s), b.PROGRESSDAY.to_numpy(), b.PROGRESS.to_numpy()

def run(job):
    name, seed = job; names, blocks = JOBS[name]
    return name, seed, cross_validate(lambda: AnyBlend(names, blocks), *data(), seeds=(seed,))["fold_c"]

if __name__ == "__main__":
    seeds = range(int(sys.argv[1]))
    pick = sys.argv[2].split(",") if len(sys.argv) > 2 else list(JOBS)
    with ProcessPoolExecutor(int(os.environ.get("W", 10))) as ex:
        got = {(n, s): c for n, s, c in ex.map(run, [(n, s) for n in pick for s in seeds])}
    R = {n: {"fold_c": np.concatenate([got[n, s] for s in seeds])} for n in pick}
    rows = [{"variant": n, "C": r["fold_c"].mean(), **compare(R["base"], r)} for n, r in R.items()]
    print(pd.DataFrame(rows).set_index("variant").round(4).to_string())
