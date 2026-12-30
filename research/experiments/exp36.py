"""What does leaving out the age group cost in registry folds? Compact trial blend and recipe, with age (cached)
and without (fitted here), 20 folds. Registry patients are where age helps, so a loss here is expected; the
question for the trial half is how large the bet is. Prints aggregates only."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
import exp4
from exp4 import NAMES, ROOT, c_index, np, pd
from scipy.stats import norm, rankdata, spearmanr
from pfs99 import pipeline

exp4.data = lru_cache(exp4.data); REC = ("recipe_cox", "recipe_boost", "recipe_trees", "recipe_clinical")

def one(job):
    name, key = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]
    model = type("NoAge", (pipeline.Without,), {"base": getattr(pipeline, name)})()
    return job, model.fit(F[a], t[a], e[a]).risk(F[b])

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); cv = [k for k in S if k.startswith("cv")]; z, zr = np.load(ROOT + "/outputs/members.npz"), np.load(ROOT + "/outputs/member_recipe.npz")
    with ProcessPoolExecutor(5) as ex: P = dict(ex.map(one, [(n, k) for n in ("TrialBlend", "RecipeBlend") for k in cv], chunksize=2))
    old = {"TrialBlend": lambda k: np.mean([z[f"{m}|full|{k}"] for m in NAMES], axis=0), "RecipeBlend": lambda k: np.mean([zr[f"{m}|{k}"] for m in REC], axis=0)}
    rows = []
    for n in old:
        a = np.array([c_index(t[S[k][1]], e[S[k][1]], old[n](k)) for k in cv]); b = np.array([c_index(t[S[k][1]], e[S[k][1]], P[n, k]) for k in cv]); d = b - a
        rows.append({"blend": n, "with age": a.mean(), "without age": b.mean(), "change": d.mean(), "se": d.reshape(4, 5).mean(0).std(ddof=1) / 5 ** .5, "folds won": f"{(d > 0).sum()}/20",
                     "rank correlation with and without": np.mean([spearmanr(old[n](k), P[n, k])[0] for k in cv])})
    print(pd.DataFrame(rows).set_index("blend").round(4).to_string())
