"""Is RecipeBlend a close copy of the public "wide clinical panel", and is it worth a submission? Folds of exp4
(seeds 21 to 24) and the seven held-out patient groups, registry patients only. Prints aggregates only.

Published registry results of the original, on its author's own 25 folds (notebook "The Trial Half, Measured"):
whole panel 0.6335, ridge Cox part 0.6228, clinical booster part 0.6297.

Fixed before looking. These folds cannot choose a trial model (see exp24). They only check the copy: submit if the
blend scores within 0.010 of the published 0.6335 or above it, and if its rank correlation with the version 3
trial blend is below 0.95, so that the leaderboard can tell the two apart."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import MODELS, NAMES, ROOT, ProcessPoolExecutor, c_index, normal_scores, np, pd
from scipy.stats import spearmanr
from pfs99.validation import compare

exp4.data = lru_cache(exp4.data)
NEW = ("recipe_cox", "recipe_boost", "recipe_trees", "recipe_clinical")

def one(job):
    m, key = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]
    model = MODELS[m]().fit(F[a], t[a], e[a])
    return job, normal_scores(model.risk(F[b]), np.zeros(b.sum())), len(model.prep.columns)

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); cv = [k for k in S if k.startswith("cv")]; sh = [k for k in S if k.startswith("shift")]
    z, zp = np.load(ROOT + "/outputs/members.npz"), np.load(ROOT + "/outputs/member_panel.npz")
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 5))) as ex: out = list(ex.map(one, [(m, k) for m in NEW for k in cv + sh], chunksize=1))
    P = {j: v for j, v, _ in out}; print("columns used, first fold:", {j[0]: n for j, _, n in out if j[1] == cv[0]})
    np.savez_compressed(ROOT + "/outputs/member_recipe.npz", **{"|".join(k): v for k, v in P.items()})
    ns = lambda v: normal_scores(v, np.zeros(len(v))); mean = lambda parts: {k: np.mean([p[k] for p in parts], axis=0) for k in cv + sh}
    v3 = mean([{k: z[f"{m}|full|{k}"] for k in cv + sh} for m in NAMES]); recipe = mean([{k: P[m, k] for k in cv + sh} for m in NEW])
    v7 = mean([{k: zp[f"{m}|panel|{k}"] for k in cv + sh} for m in ("cox", "cox_trees", "residual_trees")])
    cand = {"version 3 trial blend": v3, "version 7 panel blend": v7, "recipe blend": recipe, "average of version 3 and recipe": {k: (ns(v3[k]) + ns(recipe[k])) / 2 for k in cv + sh},
            **{f"   {m} alone": {k: P[m, k] for k in cv + sh} for m in NEW}}
    c = lambda v, k: c_index(t[S[k][1]], e[S[k][1]], v[k]); fold = lambda v: np.array([c(v, k) for k in cv]).reshape(4, 5); rows = []
    for n, v in cand.items():
        g0, g1 = np.array([c(v3, k) for k in sh]), np.array([c(v, k) for k in sh])
        rows.append({"ranking": n, "folds": fold(v).mean(), **compare({"fold_c": fold(v3)}, {"fold_c": fold(v)}), "held-out groups": g1.mean(), "groups won": f"{(g1 > g0).sum()}/7",
                     "rank corr with v3": np.mean([spearmanr(v[k], v3[k])[0] for k in cv]), "with v7": np.mean([spearmanr(v[k], v7[k])[0] for k in cv])})
    print(pd.DataFrame(rows).set_index("ranking").round(4).to_string())
