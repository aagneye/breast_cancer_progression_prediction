"""Does the recipe blend gain more than version 3 from extra training patients? In our folds a model learns from
917 patients; on Kaggle it learns from all 1,146. Each fold's training part is cut to 50% and 75%, and the cached
100% results are added. A straight line through the three points is extended to 125% (= 1,146 patients).
Prints aggregates only."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import MODELS, NAMES, ROOT, ProcessPoolExecutor, c_index, normal_scores, np, pd
from pfs99.models import CORE

exp4.data = lru_cache(exp4.data)
REC = ("recipe_cox", "recipe_boost", "recipe_trees", "recipe_clinical"); SHARES = (.5, .75)

def one(job):
    m, key, share = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]
    idx = np.flatnonzero(a); keep = np.random.default_rng(int(key.split("/")[1]) * 10 + int(key.split("/")[2])).permutation(idx)[:int(len(idx) * share)]
    model = MODELS[m](blocks=CORE) if m in NAMES else MODELS[m]()
    return job, normal_scores(model.fit(F.iloc[keep], t[keep], e[keep]).risk(F[b]), np.zeros(b.sum()))

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); cv = [k for k in S if k.startswith("cv")]
    z, zr = np.load(ROOT + "/outputs/members.npz"), np.load(ROOT + "/outputs/member_recipe.npz")
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 5))) as ex: P = dict(ex.map(one, [(m, k, s) for s in SHARES for m in NAMES + REC for k in cv], chunksize=2))
    for k in cv:
        for m in NAMES: P[m, k, 1.0] = z[f"{m}|core|{k}"]
        for m in REC: P[m, k, 1.0] = zr[f"{m}|{k}"]
    c = lambda names, s: np.array([c_index(t[S[k][1]], e[S[k][1]], np.mean([P[m, k, s] for m in names], axis=0)) for k in cv])
    rows = []
    for name, names in (("version 3 registry blend", NAMES), ("recipe blend", REC), *((f"   {m} alone", (m,)) for m in NAMES + REC)):
        v = {s: c(names, s).mean() for s in (*SHARES, 1.0)}; n = np.array([458, 688, 917]); slope = np.polyfit(np.log(n), [v[.5], v[.75], v[1.0]], 1)
        rows.append({"ranking": name, "458 patients": v[.5], "688 patients": v[.75], "917 patients": v[1.0], "gain per doubling": slope[0] * np.log(2), "extended to 1,146": np.polyval(slope, np.log(1146))})
    print(pd.DataFrame(rows).set_index("ranking").round(4).to_string())
    d = {s: (c(REC, s) - c(NAMES, s)) for s in (*SHARES, 1.0)}
    print("recipe minus version 3 by training size:", {int(917 * s): f"{d[s].mean():+.4f} (se {d[s].reshape(4, 5).mean(0).std(ddof=1) / 5 ** .5:.4f})" for s in d})
