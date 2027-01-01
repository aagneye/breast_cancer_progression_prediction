"""Where do our ranking errors sit: in "who progresses at all" or in "who progresses first"? The six best teams of
the closest past contest (CIBMTR 2025) gained by splitting the score into two parts and using a separate model,
trained on patients with an event only, for the order among those patients.

The C-index counts two kinds of pairs. Event-event: both patients progressed, and the one who progressed first
should have the higher risk. Event-censored: one progressed, the other was still free of progression at a later
day. This script prints the compact blend's C-index on each kind, each kind's share of all pairs, and the same
for two "model B" candidates fitted on progressed patients only (target: normal score of the rank of the
progression day): a ridge regression and extra trees, both on the compact columns.

Fixed before looking (the stop rule from the review note): the two-part score is built only if a model B beats the
blend on event-event pairs by at least 0.01. Otherwise the idea stops here.
Folds and cached members as in exp4; prints aggregates only."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import exp4
from exp4 import CORE, NAMES, ROOT, SEEDS, c_index, np, pd
from scipy.stats import norm, rankdata
from sklearn.ensemble import ExtraTreesRegressor
from sklearn.linear_model import RidgeCV
from pfs99.features import block
from pfs99.prep import Prep


def pair_c(t, e, risk):
    """C-index on event-event pairs, on event-censored pairs, and the number of pairs of each kind."""
    ev, ce = e == 1, e == 0
    first = t[ev][:, None] < t[ev][None, :]; d = risk[ev][:, None] - risk[ev][None, :]
    ee = ((d > 0) + .5 * (d == 0))[first]
    ok = t[ev][:, None] < t[ce][None, :]; d = risk[ev][:, None] - risk[ce][None, :]
    ec = ((d > 0) + .5 * (d == 0))[ok]
    return ee.mean(), ec.mean(), len(ee), len(ec)


if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); z = np.load(ROOT + "/outputs/members.npz")
    X = F[[c for c in F if block(c) in CORE]]; cv = [f"cv/{s}/{k}" for s in SEEDS for k in range(5)]
    rows = {}
    for k in cv:
        a, b = S[k]; tr = a & (e == 1); prep = Prep().fit(X[a])
        y = norm.ppf(rankdata(t[tr]) / (tr.sum() + 1))
        cand = {m: z[f"{m}|core|{k}"] for m in NAMES}; cand["compact blend"] = np.mean(list(cand.values()), axis=0)
        cand["model B, ridge"] = -RidgeCV(np.logspace(0, 4, 9)).fit(prep.transform(X[tr]), y).predict(prep.transform(X[b]))
        cand["model B, extra trees"] = -ExtraTreesRegressor(500, min_samples_leaf=5, max_features=.33, n_jobs=2, random_state=0).fit(prep.transform(X[tr]), y).predict(prep.transform(X[b]))
        for n, r in cand.items():
            ee, ec, n_ee, n_ec = pair_c(t[b], e[b], r)
            rows.setdefault(n, []).append((ee, ec, c_index(t[b], e[b], r), n_ee / (n_ee + n_ec)))
    out = pd.DataFrame({n: np.mean(v, axis=0) for n, v in rows.items()}, index=["event-event pairs", "event-censored pairs", "all pairs", "share of event-event pairs"]).T
    print(out.round(4).to_string())
    base = np.array(rows["compact blend"])[:, 0]
    for n in ("model B, ridge", "model B, extra trees"):
        d = np.array(rows[n])[:, 0] - base
        print(f"{n}: event-event C minus the blend's {d.mean():+.4f} (fold SE {d.reshape(4, 5).mean(0).std(ddof=1) / 5 ** .5:.4f}, better in {int((d > 0).sum())}/20 folds)")
    best = max(np.array(rows[n])[:, 0].mean() for n in ("model B, ridge", "model B, extra trees")) - base.mean()
    print("RESULT:", "build the two-part score" if best >= .01 else "stop, the two-part score cannot gain", f"(best model B is {best:+.4f} against the bar of +0.0100)")
