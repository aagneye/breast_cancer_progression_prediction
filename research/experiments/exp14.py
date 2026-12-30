"""New kinds of ranker as candidates for the blend, on the folds of exp4 (seeds 21 to 24, registry columns).
Screening only: anything that looks good here must be confirmed on fresh folds (exp15). Prints aggregates only.

Fixed before looking: a candidate goes to confirmation if adding it as a fifth voter gains at least 0.003, or
if it scores at least 0.005 above the best current member on its own."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import CORE, MODELS, NAMES, ROOT, SEEDS, ProcessPoolExecutor, c_index, normal_scores, np, pd
from scipy.stats import spearmanr
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import LogisticRegression, Ridge
from pfs99.models import _Model
from pfs99.schema import LANDMARK
from pfs99.validation import compare

exp4.data = lru_cache(exp4.data)
XGB = {"max_depth": 2, "eta": 0.03, "subsample": 0.7, "colsample_bynode": 0.35, "min_child_weight": 10, "lambda": 5.0, "nthread": 1, "tree_method": "hist"}

def step(u, d):
    """Kaplan-Meier survival and Nelson-Aalen cumulative hazard of the events flagged by d, as step functions."""
    v = np.unique(u); at_risk = len(u) - np.searchsorted(np.sort(u), v, side="left"); dd = np.zeros(len(v)); np.add.at(dd, np.searchsorted(v, u), d)
    s, h = np.concatenate([[1.], np.cumprod(1 - dd / at_risk)]), np.concatenate([[0.], np.cumsum(dd / at_risk)])
    return (lambda x: s[np.searchsorted(v, x, side="right")]), (lambda x: h[np.searchsorted(v, x, side="right")])

class Hazard(_Model):
    """Boosted trees on patient-by-period rows: did the disease progress in this period? Effects may change with time."""
    cuts = np.array([0, 91, 182, 273, 365, 547, 730, 1095.])
    def _fit(self, X, t, e):
        import xgboost as xgb
        u, R = t - LANDMARK, []
        for k, (lo, hi) in enumerate(zip(self.cuts[:-1], self.cuts[1:])):
            ev = (u > lo) & (e == 1) & (u <= hi); i = np.flatnonzero((u > hi) | ev); R.append(np.column_stack([X[i], np.full(len(i), k), ev[i]]))
        R = np.vstack(R)
        self.b = xgb.train({**XGB, "objective": "binary:logistic", "max_depth": 3, "min_child_weight": 20, "colsample_bynode": 0.5, "seed": self.seed}, xgb.DMatrix(R[:, :-1], R[:, -1]), 400)
    def curves(self, F):
        import xgboost as xgb
        X = self.prep.transform(self._select(F)); h = np.column_stack([self.b.predict(xgb.DMatrix(np.column_stack([X, np.full(len(X), k)]))) for k in range(len(self.cuts) - 1)])
        H = np.cumsum(-np.log1p(-h), axis=1); S = np.column_stack([np.ones(len(X)), np.exp(-H)])
        return {"hazard, total risk": H[:, -1], "hazard, time without progression": -((S[:, :-1] + S[:, 1:]) / 2 @ np.diff(self.cuts))}

class Horizon(_Model):
    """One classifier per horizon: progression before it, yes or no? Patients lost before the horizon are replaced by weights."""
    horizons, linear = (183, 365, 548, 730, 1095), False
    def _fit(self, X, t, e):
        import xgboost as xgb
        u = t - LANDMARK; G, _ = step(u, 1 - e); self.m = []
        for h in self.horizons:
            y = ((u < h) & (e == 1)).astype(float); w = ((u >= h) | (e == 1)) / np.maximum(G(np.minimum(u, h) - .5), .05)
            if self.linear: m = LogisticRegression(C=0.02, max_iter=1000).fit(X, y, sample_weight=w); z = m.decision_function(X)
            else: m = xgb.train({**XGB, "objective": "binary:logistic", "seed": self.seed}, xgb.DMatrix(X, y, weight=w), 300); z = m.predict(xgb.DMatrix(X), output_margin=True)
            self.m.append((m, z.std()))
    def _risk(self, X):
        import xgboost as xgb
        return np.mean([(m.decision_function(X) if self.linear else m.predict(xgb.DMatrix(X), output_margin=True)) / s for m, s in self.m], axis=0)

class HorizonLinear(Horizon): linear = True

class XgbCox(_Model):
    def _fit(self, X, t, e):
        import xgboost as xgb
        self.b = xgb.train({**XGB, "objective": "survival:cox", "seed": self.seed}, xgb.DMatrix(X, np.where(e == 1, 1, -1) * (t - LANDMARK)), 300)
    def _risk(self, X):
        import xgboost as xgb
        return self.b.predict(xgb.DMatrix(X), output_margin=True)

class Aft(_Model):
    dist = "logistic"
    def _fit(self, X, t, e):
        import xgboost as xgb
        d = xgb.DMatrix(X); d.set_float_info("label_lower_bound", t - LANDMARK); d.set_float_info("label_upper_bound", np.where(e == 1, t - LANDMARK, np.inf))
        self.b = xgb.train({**XGB, "objective": "survival:aft", "aft_loss_distribution": self.dist, "aft_loss_distribution_scale": 1.2, "seed": self.seed}, d, 300)
    def _risk(self, X):
        import xgboost as xgb
        return -np.log(self.b.predict(xgb.DMatrix(X)))

class AftExtreme(Aft): dist = "extreme"

class CatCox(_Model):
    def _fit(self, X, t, e):
        from catboost import CatBoostRegressor
        self.b = CatBoostRegressor(loss_function="Cox", depth=2, learning_rate=0.03, iterations=400, rsm=0.35, l2_leaf_reg=5, subsample=0.7, bootstrap_type="Bernoulli",
                                   verbose=0, thread_count=1, random_seed=self.seed, allow_writing_files=False).fit(X, np.where(e == 1, 1, -1) * (t - LANDMARK))
    def _risk(self, X): return self.b.predict(X)

class CatAft(_Model):
    def _fit(self, X, t, e):
        from catboost import CatBoostRegressor, Pool
        u = t - LANDMARK
        self.b = CatBoostRegressor(loss_function="SurvivalAft:dist=Normal;scale=1.2", depth=2, learning_rate=0.03, iterations=400, rsm=0.35, l2_leaf_reg=5, subsample=0.7,
                                   bootstrap_type="Bernoulli", verbose=0, thread_count=1, random_seed=self.seed, allow_writing_files=False).fit(Pool(X, np.column_stack([u, np.where(e == 1, u, -1)])))
    def _risk(self, X): return -self.b.predict(X)

class Martingale(_Model):
    """Regression on "events seen minus events expected for this follow-up time"."""
    def _fit(self, X, t, e):
        u = t - LANDMARK; y = e - step(u, e)[1](u); y = (y - y.mean()) / y.std()
        self.parts = [Ridge(alpha=300.0).fit(X, y), ExtraTreesRegressor(300, min_samples_leaf=12, max_features=0.35, n_jobs=1, random_state=self.seed).fit(X, y)]
    def _risk(self, X):
        p = [m.predict(X) for m in self.parts]; return np.mean([q / (q.std() or 1.) for q in p], axis=0)

def sk(make):
    class M(_Model):
        def _fit(self, X, t, e):
            from sksurv.util import Surv
            self.b = make(self.seed).fit(X, Surv.from_arrays(e.astype(bool), t - LANDMARK))
        def _risk(self, X): return np.asarray(self.b.predict(X), float).ravel()
    return M

def sk_models():
    from sksurv.ensemble import ComponentwiseGradientBoostingSurvivalAnalysis as CW, GradientBoostingSurvivalAnalysis as GB, RandomSurvivalForest as RSF, ExtraSurvivalTrees as EST
    from sksurv.linear_model import CoxnetSurvivalAnalysis as Net
    return {"elastic-net Cox, sparser": sk(lambda s: Net(l1_ratio=.5, alphas=[.04])), "elastic-net Cox, denser": sk(lambda s: Net(l1_ratio=.5, alphas=[.015])),
            "survival forest": sk(lambda s: RSF(300, min_samples_leaf=15, max_features=.25, n_jobs=1, random_state=s)),
            "extra survival trees": sk(lambda s: EST(300, min_samples_leaf=15, max_features=.25, n_jobs=1, random_state=s)),
            "boosted Cox trees (sksurv)": sk(lambda s: GB(loss="coxph", learning_rate=.03, n_estimators=300, max_depth=2, subsample=.7, max_features=.35, min_samples_leaf=10, random_state=s)),
            "boosted one-column steps": sk(lambda s: CW(loss="coxph", learning_rate=.1, n_estimators=300, subsample=.7, random_state=s))}

class Bag:
    """The same ranker on five random 80% draws of the patients, averaged."""
    def __init__(self, name, blocks=CORE): self.name, self.blocks = name, blocks
    def fit(self, F, t, e):
        rng = np.random.default_rng(0); self.m = []
        for s in range(5):
            i = rng.choice(len(t), int(.8 * len(t)), replace=False); self.m.append(MODELS[self.name](blocks=self.blocks, seed=s).fit(F.iloc[i], t[i], e[i]))
        return self
    def risk(self, F): return np.mean([normal_scores(m.risk(F), np.zeros(len(F))) for m in self.m], axis=0)

def candidates():
    C = {"period hazard trees": Hazard, "horizon classifiers, trees": Horizon, "horizon classifiers, linear": HorizonLinear, "xgboost Cox trees": XgbCox,
         "AFT trees, logistic errors": Aft, "AFT trees, extreme-value errors": AftExtreme, "catboost Cox": CatCox, "catboost AFT": CatAft, "martingale target": Martingale, **sk_models()}
    C = {k: (lambda v=v: v(blocks=CORE)) for k, v in C.items()}
    return {**C, **{f"bagged {n}": (lambda n=n: Bag(n)) for n in ("pairs", "rmst", "aft")}}

def one(job):
    name, key = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]; m = candidates()[name]().fit(F[a], t[a], e[a]); ns = lambda v: normal_scores(v, np.zeros(b.sum()))
    return job, ({k: ns(v) for k, v in m.curves(F[b]).items()} if hasattr(m, "curves") else {name: ns(m.risk(F[b]))})

def table(P, base, keys, t, e, S, members=NAMES):
    fold = lambda v: np.array([c_index(t[S[k][1]], e[S[k][1]], v[k]) for k in keys]).reshape(len(keys) // 5, 5)
    blend = {k: np.mean([base[m][k] for m in members], axis=0) for k in keys}; ref = fold(blend); best = max(fold(base[m]).mean() for m in members); rows = []
    for n, v in P.items():
        plus = fold({k: (len(members) * blend[k] + v[k]) / (len(members) + 1) for k in keys})
        rows.append({"candidate": n, "alone": fold(v).mean(), "alone minus best member": fold(v).mean() - best, "rank corr with blend": np.mean([spearmanr(v[k], blend[k])[0] for k in keys]),
                     "as fifth voter": plus.mean(), **{f"fifth: {a}": b for a, b in compare({"fold_c": ref}, {"fold_c": plus}).items()}})
    print(f"blend {ref.mean():.4f} | members " + ", ".join(f"{m} {fold(base[m]).mean():.4f}" for m in members))
    print(pd.DataFrame(rows).set_index("candidate").sort_values("fifth: delta", ascending=False).round(4).to_string())

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); keys = [k for k in S if k.startswith("cv")]; z = np.load(ROOT + "/outputs/members.npz")
    base = {m: {k: z[f"{m}|core|{k}"] for k in keys} for m in NAMES}; P = {}
    with ProcessPoolExecutor(14) as ex:
        for (n, k), out in ex.map(one, [(n, k) for n in candidates() for k in keys], chunksize=2):
            for name, v in out.items(): P.setdefault(name, {})[k] = v
    np.savez_compressed(ROOT + "/outputs/member_new.npz", **{f"{n}|core|{k}": v for n, d in P.items() for k, v in d.items()})
    table(P, base, keys, t, e, S)
