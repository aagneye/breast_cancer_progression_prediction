"""Which kinds of patient does the blend still rank too low or too high? For each group defined by a documented
column: its size, its hazard ratio alone, and the hazard ratio that is left once the blend's own score is in the
model (1.0 = the blend has it right). Small groups with a large leftover are where shrinkage hides a real effect;
they matter if the trial holds many more such patients than the registry. Fold predictions, so no patient is
scored by a model that saw her outcome. Prints aggregates only; groups under 10 patients are hidden."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import exp4
from exp4 import NAMES, ROOT, SEEDS, np, pd
from scipy.stats import norm, rankdata
from pfs99.cox import fit_cox

F, t, e = exp4.data(); S = exp4.splits(F, t, e); z, zr = np.load(ROOT + "/outputs/members.npz"), np.load(ROOT + "/outputs/member_recipe.npz")
REC = ("recipe_cox", "recipe_boost", "recipe_trees", "recipe_clinical")
def oof(get, names):
    out = []
    for s in SEEDS:
        v = np.empty(len(t))
        for k in range(5):
            key = f"cv/{s}/{k}"; v[S[key][1]] = np.mean([get(m, key) for m in names], axis=0)
        out.append(norm.ppf((rankdata(v) - .5) / len(v)))
    return np.mean(out, axis=0)
score = {"v3": oof(lambda m, k: z[f"{m}|full|{k}"], NAMES), "recipe": oof(lambda m, k: zr[f"{m}|{k}"], REC)}
f = lambda c: F[c].to_numpy(float)
G = {"age group 1 or 2 (youngest)": f("demo__age") <= 2, "age group 4 or more (oldest)": f("demo__age") >= 4, "not postmenopausal": f("demo__postmenopausal") == 0,
     "de novo": f("disease__denovo") == 1, "grade 3": f("disease__grade") == 3, "grade 1": f("disease__grade") == 1, "3 or more sites": f("disease__n_sites") >= 3, "1 site": f("disease__n_sites") == 1,
     "ECOG 0 at last visit": f("ecog__last") == 0, "ECOG 2 or more at last visit": f("ecog__last") >= 2, "ECOG got worse": f("ecog__change") > 0,
     "earlier therapy, setting 'other' (advanced)": f("prior_med__advanced") > 0, "neoadjuvant therapy": f("prior_med__neoadjuvant") > 0, "adjuvant therapy": f("prior_med__adjuvant") > 0,
     "a prior therapy stopped for progression": f("prior_med__stopped_for_progression") > 0, "relapse within a year of adjuvant therapy": f("contrast__early_relapse") > 0,
     "no prior drug record": f("prior_med__n") == 0, "3 or more prior drug records": f("prior_med__n") >= 3, "any radiotherapy": f("prior_rad__n") > 0, "any surgery": f("prior_sur__n") > 0,
     "dose action 1": f("action__AEACNRIB_1") > 0, "dose action 2": f("action__AEACNRIB_2") > 0, "any serious side effect": f("burden__SAECOUNT") > 0}
def hr(cols):
    X = np.column_stack(cols); X = X - X.mean(0); beta = fit_cox(X, t, e, alpha=1e-6)
    rng = np.random.default_rng(0); bs = []
    for _ in range(120):
        j = rng.integers(0, len(t), len(t)); bs.append(fit_cox(X[j], t[j] + rng.uniform(0, 1e-6, len(t)), e[j], alpha=1e-6)[-1])
    return beta[-1], np.std(bs)
rows = []
for name, m in G.items():
    m = np.nan_to_num(m.astype(float)); n = int(m.sum())
    if n < 10 or len(t) - n < 10: continue
    row = {"group": name, "patients": n, "share": f"{n / len(t):.1%}"}
    b, se = hr([m]); row["HR alone"] = f"{np.exp(b):.2f}"
    for k, v in score.items():
        b, se = hr([v, m]); row[f"left after {k}"] = f"{np.exp(b):.2f} ({np.exp(b - 1.96 * se):.2f}-{np.exp(b + 1.96 * se):.2f})"; row[f"z {k}"] = round(b / se, 1)
    rows.append(row)
print(pd.DataFrame(rows).set_index("group").to_string())
