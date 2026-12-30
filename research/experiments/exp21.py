"""The remaining concrete suggestions of the research notes, each tested once. Folds of exp4 (seeds 21 to 24).
Prints aggregates only.

1. Tree note: an ordinary random forest in place of the extra-trees part of the RMST model (leaves of 12 or 30
   rows), and a forest on the same targets as a fifth voter.
2. Tree note: boosted AFT trees and boosted Cox trees share one vote. Pair note: Cox and the pair ranker share one vote.
3. Pair note: boosted trees trained on the pairs themselves (the pair ranker's loss, trees instead of a kernel).
4. Tree note: boosted trees that may only raise the risk with grade, ECOG, number of sites, and earlier treatment
   for advanced disease. Meant as protection for the trial half, so it is also scored on the held-out groups.

Fixed before looking: a variant goes to confirmation only if it adds at least 0.003 to the blend (items 1 to 3),
or at least 0.003 on the held-out groups without losing in the folds (item 4)."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import CORE, NAMES, ROOT, TRIAL_BLOCKS, ProcessPoolExecutor, c_index, normal_scores, np, pd
from scipy.special import expit
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from pfs99.models import RmstModel, _Model, rmst_pseudo_values
from pfs99.schema import LANDMARK
from pfs99.validation import compare

exp4.data = lru_cache(exp4.data)
UP = ("disease__grade", "disease__n_sites", "ecog__last", "ecog__worst", "prior_med__advanced", "prior_med__stopped_for_progression", "prior_med__best_response_pd", "prior_rad__advanced")
XGB = {"max_depth": 2, "eta": 0.03, "subsample": 0.7, "colsample_bynode": 0.35, "min_child_weight": 10, "lambda": 5.0, "nthread": 1, "tree_method": "hist"}

class RmstForest(RmstModel):
    leaf, ridge = 12, True
    def _fit(self, X, t, e):
        Y = np.column_stack([rmst_pseudo_values(t - LANDMARK, e, h) for h in self.horizons]); Y = (Y - Y.mean(0)) / Y.std(0)
        self.parts = ([Ridge(alpha=300.0).fit(X, Y)] if self.ridge else []) + [RandomForestRegressor(300, min_samples_leaf=self.leaf, max_features=0.3, n_jobs=1, random_state=self.seed).fit(X, Y)]
class RmstForest30(RmstForest): leaf = 30
class Forest30(RmstForest): leaf, ridge = 30, False

class PairTrees(_Model):
    def _fit(self, X, t, e):
        import xgboost as xgb
        i, j = np.nonzero((t[:, None] < t[None, :]) & (e[:, None] == 1)); n = len(t); scale = len(i) / n
        def loss(pred, d):
            p = expit(pred[j] - pred[i]); w = p * (1 - p)
            return (np.bincount(j, p, n) - np.bincount(i, p, n)) / scale, np.maximum(np.bincount(i, w, n) + np.bincount(j, w, n), 1e-6) / scale
        self.b = xgb.train({**XGB, "eta": 0.05, "min_child_weight": 3, "base_score": 0.0, "seed": self.seed}, xgb.DMatrix(X, np.zeros(n)), 300, obj=loss)
    def _risk(self, X):
        import xgboost as xgb
        return self.b.predict(xgb.DMatrix(X), output_margin=True)

class MonoAft(_Model):
    def _fit(self, X, t, e):
        import xgboost as xgb
        d = xgb.DMatrix(X); d.set_float_info("label_lower_bound", t - LANDMARK); d.set_float_info("label_upper_bound", np.where(e == 1, t - LANDMARK, np.inf))
        mono = "(" + ",".join("-1" if c in UP else "0" for c in self.prep.columns) + ")"
        self.b = xgb.train({**XGB, "objective": "survival:aft", "aft_loss_distribution": "normal", "aft_loss_distribution_scale": 1.2, "monotone_constraints": mono, "seed": self.seed}, d, 300)
    def _risk(self, X):
        import xgboost as xgb
        return -np.log(self.b.predict(xgb.DMatrix(X)))

J = {"rmst with forest, leaves 12": (RmstForest, CORE), "rmst with forest, leaves 30": (RmstForest30, CORE), "forest voter, leaves 30": (Forest30, CORE), "pair trees": (PairTrees, CORE),
     "one-direction trees": (MonoAft, CORE), "one-direction trees, trial columns": (MonoAft, TRIAL_BLOCKS)}

def one(job):
    name, key = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]; cls, blocks = J[name]
    return job, normal_scores(cls(blocks=blocks).fit(F[a], t[a], e[a]).risk(F[b]), np.zeros(b.sum()))

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); cv = [k for k in S if k.startswith("cv")]; sh = [k for k in S if k.startswith("shift")]
    z = np.load(ROOT + "/outputs/members.npz"); new = np.load(ROOT + "/outputs/member_new.npz"); P = {}
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 5))) as ex:
        for (n, k), v in ex.map(one, [(n, k) for n in J for k in (cv + sh if n.endswith("trial columns") else cv)], chunksize=2): P.setdefault(n, {})[k] = v
    B = {m: {k: z[f"{m}|core|{k}"] for k in cv} for m in NAMES}; xc = {k: new[f"xgboost Cox trees|core|{k}"] for k in cv}
    fold = lambda v: np.array([c_index(t[S[k][1]], e[S[k][1]], v[k]) for k in cv]).reshape(4, 5); ns = lambda v: normal_scores(v, np.zeros(len(v)))
    mix = lambda ms, w=None: {k: np.average([m[k] for m in ms], axis=0, weights=w) for k in cv}; ref = fold(mix(list(B.values())))
    row = lambda name, v, alone=np.nan: {"variant": name, "alone": alone, "blend": fold(v).mean(), **compare({"fold_c": ref}, {"fold_c": fold(v)})}
    swap = lambda old, n: mix([P[n] if m == old else B[m] for m in NAMES]); al = lambda n: fold(P[n]).mean()
    twin = {k: ns(B["aft"][k] + xc[k]) for k in cv}
    rows = [row("rmst: forest instead of extra trees, leaves 12", swap("rmst", "rmst with forest, leaves 12"), al("rmst with forest, leaves 12")),
            row("rmst: forest instead of extra trees, leaves 30", swap("rmst", "rmst with forest, leaves 30"), al("rmst with forest, leaves 30")),
            row("forest on the RMST targets as fifth voter", mix([*B.values(), P["forest voter, leaves 30"]]), al("forest voter, leaves 30")),
            row("AFT trees and Cox trees share one vote", mix([B["cox"], B["pairs"], B["rmst"], twin]), fold(twin).mean()),
            row("Cox and pair ranker share one vote", mix(list(B.values()), [.5, .5, 1, 1])),
            row("trees trained on pairs, as fifth voter", mix([*B.values(), P["pair trees"]]), al("pair trees")),
            row("trees trained on pairs, instead of the pair ranker", swap("pairs", "pair trees"), al("pair trees")),
            row("one-direction trees instead of AFT trees", swap("aft", "one-direction trees"), al("one-direction trees"))]
    print("current blend %.4f | members " % ref.mean() + ", ".join(f"{m} {fold(B[m]).mean():.4f}" for m in NAMES)); print(pd.DataFrame(rows).set_index("variant").round(4).to_string())
    T = {m: {k: z[f"{m}|full|{k}"] for k in cv + sh} for m in NAMES}; M = P["one-direction trees, trial columns"]
    blend = lambda aft, k: np.mean([T["cox"][k], T["pairs"][k], T["rmst"][k], aft[k]], axis=0); c = lambda v, k: c_index(t[S[k][1]], e[S[k][1]], v)
    g0 = np.array([c(blend(T["aft"], k), k) for k in sh]); g1 = np.array([c(blend(M, k), k) for k in sh]); f0 = np.mean([c(blend(T["aft"], k), k) for k in cv]); f1 = np.mean([c(blend(M, k), k) for k in cv])
    print(f"\ntrial columns, one-direction trees in the blend: folds {f0:.4f} -> {f1:.4f} | held-out groups {g0.mean():.4f} -> {g1.mean():.4f} ({(g1 > g0).sum()}/7 won) | trees alone on held-out groups "
          f"{np.mean([c(T['aft'][k], k) for k in sh]):.4f} -> {np.mean([c(M[k], k) for k in sh]):.4f}")
