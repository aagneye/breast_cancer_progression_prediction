"""How far apart do two honest models land on a sample the size of the final ranking? The final ranking scores
about 373 registry and 225 trial patients. From cached out-of-fold predictions, 373 training patients are drawn
many times, and each pair of models is scored on the same draw. The spread of the difference says how much luck
separates two models of equal quality; it feeds research/sims/top_k_chance.py. Nothing is refitted. Prints
aggregates only."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import exp4
from exp4 import NAMES, ROOT, SEEDS, c_index, np, pd
from scipy.stats import norm, rankdata, spearmanr

N, DRAWS = 373, 300
REC = ("recipe_cox", "recipe_boost", "recipe_trees", "recipe_clinical")
ns = lambda v: norm.ppf(rankdata(v) / (len(v) + 1))

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e)
    z, zr, zk, zc, zw = (np.load(f"{ROOT}/outputs/{n}.npz") for n in ("members", "member_recipe", "member_kumo", "member_control", "member_wide"))
    compact = lambda k: ns(np.mean([z[f"{m}|core|{k}"] for m in NAMES], axis=0))
    recipe = lambda k: ns(np.mean([zr[f"{m}|{k}"] for m in REC], axis=0))
    models = {"compact blend (reference)": compact,
              "a quarter recipe (registry half of version 14)": lambda k: ns(.75 * compact(k) + .25 * recipe(k)),
              "half recipe": lambda k: ns(.5 * compact(k) + .5 * recipe(k)),
              "recipe (registry half of version 12)": recipe,
              "all-columns blend (version 5)": lambda k: ns(np.mean([zw[f"{m}|wide|{k}"] for m in NAMES], axis=0)),
              "compact blend with 50% Kumo": lambda k: ns(.5 * compact(k) + .5 * zk[f"kumo|core|{k}"]),
              "Kumo alone": lambda k: zk[f"kumo|core|{k}"], "extra trees alone": lambda k: zc[f"control|core|{k}"],
              "ridge Cox alone": lambda k: z[f"cox|core|{k}"], "boosted trees alone": lambda k: z[f"aft|core|{k}"]}
    # one out-of-fold score per patient and seed: the five folds of a seed put together
    pooled = {}
    for name, get in models.items():
        for s in SEEDS:
            v = np.empty(len(t))
            for k in range(5): v[S[f"cv/{s}/{k}"][1]] = get(f"cv/{s}/{k}")
            pooled[name, s] = v
    rng = np.random.default_rng(0); draws = [rng.choice(len(t), N, replace=False) for _ in range(DRAWS)]
    score = {(name, s): np.array([c_index(t[d], e[d], pooled[name, s][d]) for d in draws]) for name in models for s in SEEDS}
    ref = next(iter(models)); rows = []
    for name in models:
        d = np.concatenate([score[name, s] - score[ref, s] for s in SEEDS]); own = np.concatenate([score[name, s] for s in SEEDS])
        rho = np.mean([spearmanr(pooled[name, s], pooled[ref, s])[0] for s in SEEDS])
        rows.append({"model": name, "C on all patients": np.mean([c_index(t, e, pooled[name, s]) for s in SEEDS]), f"SD of its score at n={N}": own.std(),
                     "rank correlation with reference": rho, "mean difference": d.mean(), f"SD of the difference at n={N}": d.std(),
                     "share of draws it wins": (d > 0).mean() if name != ref else np.nan})
    R = pd.DataFrame(rows).set_index("model"); print(R.round(4).to_string())
    # a rule of thumb for the simulation: SD of the difference against (1 - rank correlation)
    x = np.sqrt(1 - R["rank correlation with reference"].to_numpy()[1:]); y = R[f"SD of the difference at n={N}"].to_numpy()[1:]
    print(f"\nSD of the difference at n={N} is about {np.sum(x * y) / np.sum(x * x):.4f} x sqrt(1 - rank correlation)")
    print("Drawing 373 of 1,146 without replacement understates the spread a little; the trial half (about 225 patients) is not covered here.")
