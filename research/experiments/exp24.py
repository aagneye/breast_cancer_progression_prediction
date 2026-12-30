"""The new trial blends before they are submitted (plan of 29 December). Folds of exp4 (seeds 21 to 24) and the
seven held-out patient groups, registry patients only. Prints aggregates only.

Fixed before looking. These numbers cannot choose a trial model: another team measured that registry folds put
trial rankings in the opposite order to the public trial patients. They only decide whether a submission is
worth making: a new trial blend is submitted if it scores at least 0.63 in the folds (it works at all) and its
rank correlation with the version 3 trial blend is below 0.95 (the leaderboard can tell the two apart)."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import MODELS, NAMES, ROOT, ProcessPoolExecutor, c_index, normal_scores, np, pd
from scipy.stats import spearmanr
from pfs99.features import block
from pfs99.models import PANEL, TRIAL_BLOCKS
from pfs99.validation import compare

exp4.data = lru_cache(exp4.data)
NEW = ("cox", "cox_trees", "residual_trees")
SETS = {"panel": {"blocks": PANEL, "flags": True}, "compact": {"blocks": TRIAL_BLOCKS}}

def one(job):
    m, s, key = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]
    return job, normal_scores(MODELS[m](**SETS[s]).fit(F[a], t[a], e[a]).risk(F[b]), np.zeros(b.sum()))

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); cv = [k for k in S if k.startswith("cv")]; sh = [k for k in S if k.startswith("shift")]
    assert (t > 0).all(); z = np.load(ROOT + "/outputs/members.npz")
    print("columns in the panel:", sum(block(c) in PANEL for c in F), "| in the version 3 trial model:", sum(block(c) in TRIAL_BLOCKS for c in F))
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 5))) as ex: P = dict(ex.map(one, [(m, s, k) for m in NEW for s in SETS for k in cv + sh], chunksize=2))
    np.savez_compressed(ROOT + "/outputs/member_panel.npz", **{"|".join(k): v for k, v in P.items()})
    ns = lambda v: normal_scores(v, np.zeros(len(v))); mean = lambda parts: {k: np.mean([p[k] for p in parts], axis=0) for k in cv + sh}
    v3 = mean([{k: z[f"{m}|full|{k}"] for k in cv + sh} for m in NAMES]); blend = {s: mean([{k: P[m, s, k] for k in cv + sh} for m in NEW]) for s in SETS}
    cand = {"version 3 trial blend": v3, "panel blend (version 7)": blend["panel"], "new learners, current columns (version 8)": blend["compact"],
            "average of version 3 and panel": {k: (ns(v3[k]) + ns(blend["panel"][k])) / 2 for k in cv + sh},
            "average of version 3 and new learners": {k: (ns(v3[k]) + ns(blend["compact"][k])) / 2 for k in cv + sh}}
    for s in SETS:
        for m in NEW: cand[f"   {m} alone, {s}"] = {k: P[m, s, k] for k in cv + sh}
    c = lambda v, k: c_index(t[S[k][1]], e[S[k][1]], v[k]); fold = lambda v: np.array([c(v, k) for k in cv]).reshape(4, 5); rows = []
    for n, v in cand.items():
        g0, g1 = np.array([c(v3, k) for k in sh]), np.array([c(v, k) for k in sh])
        rows.append({"ranking": n, "folds": fold(v).mean(), **compare({"fold_c": fold(v3)}, {"fold_c": fold(v)}), "held-out groups": g1.mean(), "groups won": f"{(g1 > g0).sum()}/7",
                     "trial-like group": c(v, "shift/trial_like"), "rank corr with v3": np.mean([spearmanr(v[k], v3[k])[0] for k in cv])})
    print(pd.DataFrame(rows).set_index("ranking").round(4).to_string())
