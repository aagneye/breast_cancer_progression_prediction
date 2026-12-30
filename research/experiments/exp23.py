"""Version 5 before it is submitted: the four rankers on every group of columns except visit counts (WIDE, about
340 columns), against what version 3 uses in each half. Folds of exp4 (seeds 21 to 24) and the seven held-out
patient groups. Prints aggregates only.

Nothing is decided here. exp8 already rejected the wide model by our own rule (it lost 0.010 in the folds). It is
submitted anyway as a second final pick that differs clearly from version 3, which is the user's decision; this
script records what our own data says about it."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import MODELS, NAMES, ROOT, ProcessPoolExecutor, c_index, normal_scores, np, pd
from scipy.stats import spearmanr
from pfs99.features import block
from pfs99.models import WIDE
from pfs99.validation import compare

exp4.data = lru_cache(exp4.data)

def one(job):
    m, key = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]
    return job, normal_scores(MODELS[m](blocks=WIDE).fit(F[a], t[a], e[a]).risk(F[b]), np.zeros(b.sum()))

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); cv = [k for k in S if k.startswith("cv")]; sh = [k for k in S if k.startswith("shift")]
    z = np.load(ROOT + "/outputs/members.npz"); print("columns in the wide model:", sum(block(c) in WIDE for c in F))
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 5))) as ex: P = dict(ex.map(one, [(m, k) for m in NAMES for k in cv + sh], chunksize=2))
    wide = {k: np.mean([P[m, k] for m in NAMES], axis=0) for k in cv + sh}; c = lambda v, k: c_index(t[S[k][1]], e[S[k][1]], v)
    fold = lambda v: np.array([c(v[k], k) for k in cv]).reshape(4, 5); rows = []
    for name, cols, keys in (("registry half (version 3: 62 columns)", "core", cv), ("trial half (version 3: 56 columns)", "full", cv + sh)):
        old = {k: np.mean([z[f"{m}|{cols}|{k}"] for m in NAMES], axis=0) for k in keys}
        row = {"compared with": name, "version 3": fold(old).mean(), "wide": fold(wide).mean(), **compare({"fold_c": fold(old)}, {"fold_c": fold(wide)}),
               "rank corr": np.mean([spearmanr(old[k], wide[k])[0] for k in cv])}
        if cols == "full":
            g0, g1 = np.array([c(old[k], k) for k in sh]), np.array([c(wide[k], k) for k in sh])
            row.update({"held-out groups, version 3": g0.mean(), "held-out groups, wide": g1.mean(), "groups won": f"{(g1 > g0).sum()}/7", "trial-like group": f"{c(old['shift/trial_like'], 'shift/trial_like'):.4f} -> {c(wide['shift/trial_like'], 'shift/trial_like'):.4f}"})
        rows.append(row)
    print(pd.DataFrame(rows).set_index("compared with").round(4).T.to_string())
    print("each ranker alone, wide:", {m: round(float(fold({k: P[m, k] for k in cv}).mean()), 4) for m in NAMES})
