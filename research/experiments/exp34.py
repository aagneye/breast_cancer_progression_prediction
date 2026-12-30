"""The new blends in our folds and held-out groups, from cached member predictions: the compact blend, the recipe,
and their averages, on registry columns and on trial columns. The lift cannot be scored here (2.4% of training
patients carry the flag, so the safety catch leaves them alone); exp30.py covers it. Prints aggregates only."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import exp4
from exp4 import NAMES, ROOT, c_index, np, pd
from scipy.stats import norm, rankdata, spearmanr

F, t, e = exp4.data(); S = exp4.splits(F, t, e); z, zr = np.load(ROOT + "/outputs/members.npz"), np.load(ROOT + "/outputs/member_recipe.npz")
REC = ("recipe_cox", "recipe_boost", "recipe_trees", "recipe_clinical"); ns = lambda v: norm.ppf(rankdata(v) / (len(v) + 1))
cv = [k for k in S if k.startswith("cv")]; held = [k for k in S if not k.startswith("cv") and f"recipe_cox|{k}" in zr.files]
def parts(k, cols): return ns(np.mean([z[f"{m}|{cols}|{k}"] for m in NAMES], axis=0)), ns(np.mean([zr[f"{m}|{k}"] for m in REC], axis=0))
rows = []
for cols, label in (("core", "registry columns"), ("full", "trial columns")):
    base = None
    for share in (0, .25, .5, 1):
        c = np.array([c_index(t[S[k][1]], e[S[k][1]], (1 - share) * parts(k, cols)[0] + share * parts(k, cols)[1]) for k in cv])
        h = np.array([c_index(t[S[k][1]], e[S[k][1]], (1 - share) * parts(k, cols)[0] + share * parts(k, cols)[1]) for k in held]) if held else np.array([np.nan])
        base = (c, h) if base is None else base; d = c - base[0]
        rows.append({"compact blend on": label, "share of recipe": f"{share:.0%}", "20 folds": c.mean(), "against compact": d.mean(), "se": d.reshape(4, 5).mean(0).std(ddof=1) / 5 ** .5,
                     "folds won": f"{(d > 0).sum()}/20", f"{len(held)} held-out groups": h.mean(), "groups won": f"{(h > base[1]).sum()}/{len(held)}"})
print(pd.DataFrame(rows).set_index(["compact blend on", "share of recipe"]).round(4).to_string())
rho = [spearmanr(*parts(k, "full"))[0] for k in cv]; print("rank correlation of compact (trial columns) and recipe in the folds:", round(float(np.mean(rho)), 3))
