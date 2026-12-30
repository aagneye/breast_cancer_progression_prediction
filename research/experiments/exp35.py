"""How much do the blends move with the random seed of their tree members? One 5-fold split, model seeds 0 to 4.
For each blend: C-index per seed, rank correlation between two seeds, and the C-index of the average over the
five seeds. Tells us whether averaging seeds inside the notebook is worth its running time.
Prints aggregates only."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from itertools import combinations
import exp4
from exp4 import SEEDS, c_index, np, pd
from scipy.stats import norm, rankdata, spearmanr
from pfs99 import pipeline

exp4.data = lru_cache(exp4.data); BLENDS = ("Blend", "TrialBlend", "RecipeBlend"); MODEL_SEEDS = range(5)

def one(job):
    name, seed, fold = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[f"cv/{SEEDS[0]}/{fold}"]; base = getattr(pipeline, name)
    model = type(name + "Seeded", (base,), {"options": dict(base.options, seed=seed)})()
    return job, model.fit(F[a], t[a], e[a]).risk(F[b])

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); ns = lambda v: norm.ppf(rankdata(v) / (len(v) + 1))
    with ProcessPoolExecutor(5) as ex: P = dict(ex.map(one, [(n, s, k) for n in BLENDS for s in MODEL_SEEDS for k in range(5)]))
    rows = []
    for n in BLENDS:
        oof = []
        for s in MODEL_SEEDS:
            v = np.empty(len(t))
            for k in range(5): v[S[f"cv/{SEEDS[0]}/{k}"][1]] = ns(P[n, s, k])
            oof.append(v)
        c = [np.mean([c_index(t[S[f"cv/{SEEDS[0]}/{k}"][1]], e[S[f"cv/{SEEDS[0]}/{k}"][1]], v[S[f"cv/{SEEDS[0]}/{k}"][1]]) for k in range(5)]) for v in oof]
        avg = np.mean(oof, axis=0); ca = np.mean([c_index(t[S[f"cv/{SEEDS[0]}/{k}"][1]], e[S[f"cv/{SEEDS[0]}/{k}"][1]], avg[S[f"cv/{SEEDS[0]}/{k}"][1]]) for k in range(5)])
        rows.append({"blend": n, "C, mean over seeds": np.mean(c), "lowest": np.min(c), "highest": np.max(c), "SD over seeds": np.std(c, ddof=1),
                     "rank correlation between two seeds": np.mean([spearmanr(a, b)[0] for a, b in combinations(oof, 2)]), "C of the five-seed average": ca})
    print(pd.DataFrame(rows).set_index("blend").round(4).to_string())
