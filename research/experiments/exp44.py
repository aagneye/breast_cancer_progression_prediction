"""Two ways to learn more from the same patients, both new here (research note "competition_winning_tricks", ideas 2
and 4). Our learning curve (exp28.py) still rises by 0.014 per doubling of patients, so steadier fits could help.

  multi   one linear model fitted to six versions of the outcome at once, so the kept columns do not depend on one
          noisy target: RMST pseudo-values at 1, 2 and 3 years, survival at the patient's day, one minus the
          cumulative hazard at that day, and the martingale residual of an empty Cox model; the last three halved for
          patients without an event.
          Patients without an event get weight 0.5. Penalty chosen by 5-fold error inside the training part.
  trim    all four rankers refitted without the 5% of training patients that the blend explains worst (largest
          deviance residual from inner out-of-fold scores). Registry dates can be wrong.

Candidates, fixed before looking: multi as a fifth equal vote; multi in place of ridge Cox; the trimmed blend in place
of the compact blend. Bar as in exp43: +0.003 on the 20 folds, 2 fold standard errors, held-out groups not below
-0.001, then +0.003 again on fresh folds. Prints aggregates only."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import CORE, MODELS, NAMES, ROOT, SEEDS, ProcessPoolExecutor, c_index, make_folds, np, pd
from lifelines import CoxPHFitter
from scipy.stats import norm, rankdata, spearmanr
from sklearn.linear_model import MultiTaskElasticNetCV
from pfs99.features import block
from pfs99.prep import Prep

ns = lambda v: norm.ppf(rankdata(v) / (len(v) + 1)); data = lru_cache(1)(exp4.data)


def curves(t, e):
    """Kaplan-Meier survival and cumulative hazard just after each event day."""
    days = np.unique(t[e == 1]); risk = (t[None] >= days[:, None]).sum(1); d = ((t[None] == days[:, None]) & (e == 1)).sum(1)
    return days, np.cumprod(1 - d / risk), np.cumsum(d / risk)


def rmst(t, e, h):
    days, S, _ = curves(t, e); use = days < h
    return float(np.sum(np.diff(np.r_[0, days[use], h]) * np.r_[1, S[use]]))


def targets(t, e):
    n = len(t); Y = []
    for h in (365, 730, 1095):
        full = rmst(t, e, 99 + h); Y.append([n * full - (n - 1) * rmst(np.delete(t, i), np.delete(e, i), 99 + h) for i in range(n)])
    days, S, H = curves(t, e); i = np.searchsorted(days, t, side="right") - 1
    s, h = np.where(i >= 0, S[i], 1.), np.where(i >= 0, H[i], 0.)
    half = np.where(e == 1, 1, .5); Y += [-s * half, -(1 - h) * half, -(e - h) * half]
    Y = np.array(Y).T; return (Y - Y.mean(0)) / Y.std(0)                # every column: higher means later progression


def multi(X, t, e, new):
    Y, w = targets(t, e), np.sqrt(np.where(e == 1, 1, .5))[:, None]; mx, my = np.average(X, axis=0, weights=w[:, 0] ** 2), np.average(Y, axis=0, weights=w[:, 0] ** 2)
    m = MultiTaskElasticNetCV(l1_ratio=.3, alphas=25, cv=5, fit_intercept=False, max_iter=3000).fit((X - mx) * w, (Y - my) * w)
    return -((new - mx) @ m.coef_.T).mean(1)


def four(F, t, e, new):
    return np.mean([ns(MODELS[m](blocks=CORE).fit(F, t, e).risk(new)) for m in NAMES], axis=0)


def one(job):
    what, key = job; F, t, e = data(); a, b = exp4.splits(F, t, e)[key]; A, ta, ea = F[a], t[a], e[a]
    if what == "multi":
        X = A[[c for c in F if block(c) in CORE]]; p = Prep().fit(X)
        return job, ns(multi(p.transform(X), ta, ea, p.transform(F[b][X.columns])))
    inner = make_folds(ta, ea, 5, 7); r = np.empty(len(ta))
    for k in range(5): r[inner == k] = ns(four(A[inner != k], ta[inner != k], ea[inner != k], A[inner == k]))
    d = pd.DataFrame({"t": ta, "e": ea, "r": r}); dev = CoxPHFitter().fit(d, "t", "e").compute_residuals(d, "deviance")["deviance"].reindex(d.index).abs().to_numpy()
    keep = dev <= np.quantile(dev, .95)
    return job, four(A[keep], ta[keep], ea[keep], F[b])


if __name__ == "__main__":
    F, t, e = data(); S = exp4.splits(F, t, e); z = np.load(ROOT + "/outputs/members.npz")
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 4))) as ex: P = dict(ex.map(one, [(w, k) for w in ("multi", "trim") for k in S]))
    np.savez_compressed(ROOT + "/outputs/member_sample.npz", **{f"{w}|{k}": v for (w, k), v in P.items()})
    old = {k: {m: ns(z[f"{m}|core|{k}"]) for m in NAMES} for k in S}; base = {k: np.mean(list(old[k].values()), axis=0) for k in S}
    C = {"+multi": {k: np.mean([*old[k].values(), P["multi", k]], axis=0) for k in S},
         "multi instead of cox": {k: np.mean([P["multi", k], *(old[k][m] for m in NAMES if m != "cox")], axis=0) for k in S}, "trimmed": {k: P["trim", k] for k in S}}
    cv, held = [k for k in S if k.startswith("cv")], [k for k in S if k.startswith("shift")]
    score = lambda Q, keys: np.array([c_index(t[S[k][1]], e[S[k][1]], Q[k]) for k in keys])
    only = {k: P["multi", k] for k in S}; cox = {k: old[k]["cox"] for k in S}
    print(f"multi alone {score(only, cv).mean():.4f} (ridge Cox {score(cox, cv).mean():.4f}), agreement with the blend {np.mean([spearmanr(only[k], base[k])[0] for k in cv]):.3f}, with ridge Cox {np.mean([spearmanr(only[k], cox[k])[0] for k in cv]):.3f}")
    print(f"compact blend {score(base, cv).mean():.4f}, held-out {score(base, held).mean():.4f}"); rows = []
    for n, Q in C.items():
        d, h = score(Q, cv) - score(base, cv), score(Q, held) - score(base, held); se = d.reshape(len(SEEDS), 5).mean(0).std(ddof=1) / 5 ** .5
        rows.append({"candidate": n, "C": score(Q, cv).mean(), "gain": d.mean(), "SE": se, "folds won": f"{int((d > 0).sum())}/20", "held-out gain": h.mean(), "groups won": f"{int((h > 0).sum())}/7", "passes": bool(d.mean() >= .003 and d.mean() >= 2 * se and h.mean() >= -.001)})
    print(pd.DataFrame(rows).set_index("candidate").round(4).to_string())
