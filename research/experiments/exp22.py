"""Suggestions of the Cox note and the horizon question, each tested once. Folds of exp4 (seeds 21 to 24), registry
columns. Prints aggregates only.

1. Cox with each progression weighted by the share of patients still progression-free at that time (Kaplan-Meier),
   or by the number still at risk. This moves the Cox likelihood towards what Harrell's C counts.
2. The RMST model scored on the 3-year horizon alone (given twice, because the model expects several targets), on years 2 and 3, and with a 4-year horizon added.

Fixed before looking: a variant goes to confirmation only if it adds at least 0.003 to the blend."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import CORE, NAMES, ROOT, ProcessPoolExecutor, c_index, normal_scores, np, pd
from scipy.optimize import minimize
from pfs99.models import RmstModel, _Model
from pfs99.validation import compare

exp4.data = lru_cache(exp4.data)

def weighted_cox(X, t, e, omega, alpha=100.):
    """Ridge Cox (Breslow) whose event terms carry the weights omega. Risk sets are unweighted."""
    order = np.argsort(-t, kind="stable"); X, t, d = X[order], t[order], (e * omega)[order]; first = np.searchsorted(-t, -t, side="right") - 1
    def f(b):
        eta = X @ b; m = eta.max(); r = np.exp(eta - m); s0 = np.cumsum(r)[first]; mean = np.cumsum(r[:, None] * X, axis=0)[first] / s0[:, None]
        return -(d @ (eta - m - np.log(s0))) + .5 * alpha * b @ b, -(d @ (X - mean)) + alpha * b
    return minimize(f, np.zeros(X.shape[1]), jac=True, method="L-BFGS-B", options={"maxiter": 500}).x

class WeightedCox(_Model):
    kind = "km"
    def _fit(self, X, t, e):
        v = np.unique(t); at_risk = len(t) - np.searchsorted(np.sort(t), v, side="left"); dd = np.zeros(len(v)); np.add.at(dd, np.searchsorted(v, t), e)
        km = np.concatenate([[1.], np.cumprod(1 - dd / at_risk)])[np.searchsorted(v, t)]; w = km if self.kind == "km" else at_risk[np.searchsorted(v, t)] / len(t)
        self.beta = weighted_cox(X, t, e, w * e.sum() / (w * e).sum())
    def _risk(self, X): return X @ self.beta
class AtRiskCox(WeightedCox): kind = "at risk"
class PlainCheck(WeightedCox):
    def _fit(self, X, t, e): self.beta = weighted_cox(X, t, e, np.ones(len(t)))

def rmst(*h):
    class M(RmstModel): horizons = h
    return M
J = {"check: same code, no weights": PlainCheck, "Cox, events weighted by share still stable": WeightedCox, "Cox, events weighted by number at risk": AtRiskCox,
     "RMST, 3-year horizon only": rmst(1095, 1095), "RMST, 2 and 3 years": rmst(730, 1095), "RMST, 1 to 4 years": rmst(365, 730, 1095, 1460)}

def one(job):
    name, key = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]
    return job, normal_scores(J[name](blocks=CORE).fit(F[a], t[a], e[a]).risk(F[b]), np.zeros(b.sum()))

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); cv = [k for k in S if k.startswith("cv")]; z = np.load(ROOT + "/outputs/members.npz"); P = {}
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 5))) as ex:
        for (n, k), v in ex.map(one, [(n, k) for n in J for k in cv], chunksize=2): P.setdefault(n, {})[k] = v
    B = {m: {k: z[f"{m}|core|{k}"] for k in cv} for m in NAMES}; fold = lambda v: np.array([c_index(t[S[k][1]], e[S[k][1]], v[k]) for k in cv]).reshape(4, 5)
    mix = lambda ms: {k: np.mean([m[k] for m in ms], axis=0) for k in cv}; ref = fold(mix(list(B.values())))
    print("check, rank correlation of the unweighted version with the cached Cox: %.4f" % np.mean([np.corrcoef(P["check: same code, no weights"][k], B["cox"][k])[0, 1] for k in cv]))
    rows = []
    for n in list(J)[1:]:
        old = "cox" if n.startswith("Cox") else "rmst"; v = mix([P[n] if m == old else B[m] for m in NAMES])
        rows.append({"variant": n, "alone": fold(P[n]).mean(), "member it replaces": fold(B[old]).mean(), "blend": fold(v).mean(), **compare({"fold_c": ref}, {"fold_c": fold(v)})})
    print("current blend %.4f" % ref.mean()); print(pd.DataFrame(rows).set_index("variant").round(4).to_string())
