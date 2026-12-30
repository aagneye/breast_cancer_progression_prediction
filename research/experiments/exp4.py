"""Trial blends from cached members. Each member is fitted once per fold and per shift group; blends
are then averages of normal scores, so any weighting costs nothing. Prints aggregates only.

Fixed before looking: the default candidate is the equal blend of four on TRIAL_BLOCKS. Another
candidate must beat it by 0.005 to replace it."""
import os, sys
os.environ.setdefault("OMP_NUM_THREADS", "1"); os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path[:0] = [ROOT + "/src", ROOT + "/tests"]
from concurrent.futures import ProcessPoolExecutor
import numpy as np, pandas as pd
from scipy.stats import spearmanr
from pfs99.features import build_features
from pfs99.metric import c_index
from pfs99.models import CORE, MODELS, TRIAL_BLOCKS
from pfs99.pipeline import load_split, normal_scores
from pfs99.validation import compare, make_folds, shift_groups

SEEDS = (21, 22, 23, 24)
COMPACT = tuple(b for b in TRIAL_BLOCKS if b != "codes")
# full and compact are candidates for the trial half; core is what the registry half uses
SETS = {"full": TRIAL_BLOCKS, "compact": COMPACT, "core": CORE}
NAMES = ("cox", "pairs", "rmst", "aft")
BLENDS = {
    "version 2 (cox .7, aft .3)": {("cox", "full"): .7, ("aft", "full"): .3},
    "equal four": {(m, "full"): 1 for m in NAMES},
    "cox .4, others .2": {(m, "full"): .4 if m == "cox" else .2 for m in NAMES},
    "version 2 + 30% rmst": {("cox", "full"): .49, ("aft", "full"): .21, ("rmst", "full"): .3},
    "equal four, compact": {(m, "compact"): 1 for m in NAMES},
    "equal four, half compact": {**{(m, "full"): 1 for m in NAMES}, **{(m, "compact"): 1 for m in NAMES}},
}
REF = "version 2 (cox .7, aft .3)"

def data():
    sp = load_split(ROOT + "/data/raw", "train"); b = sp["base"]
    return build_features(sp), b.PROGRESSDAY.to_numpy(), b.PROGRESS.to_numpy()

def splits(F, t, e):
    """name -> (training mask, scoring mask)"""
    out = {}
    for s in SEEDS:
        fold = make_folds(t, e, 5, s)
        for k in range(5): out[f"cv/{s}/{k}"] = (fold != k, fold == k)
    for g, m in shift_groups(F).items():
        m = m.to_numpy(bool); out[f"shift/{g}"] = (~m, m)
    return out

def member(job):
    name, blocks = job; F, t, e = data()
    return job, {k: normal_scores(MODELS[name](blocks=SETS[blocks]).fit(F[a], t[a], e[a]).risk(F[b]), np.zeros(b.sum()))
                 for k, (a, b) in splits(F, t, e).items()}

def report(P, blends, ref, t, e, S):
    mix = {n: {k: np.average([P[m][k] for m in w], axis=0, weights=list(w.values())) for k in S} for n, w in blends.items()}
    fold = {n: np.array([[c_index(t[S[f"cv/{s}/{k}"][1]], e[S[f"cv/{s}/{k}"][1]], v[f"cv/{s}/{k}"]) for k in range(5)] for s in SEEDS if f"cv/{s}/0" in S]) for n, v in mix.items()}
    shift = {n: {k[6:]: c_index(t[b], e[b], v[k]) for k, (a, b) in S.items() if k.startswith("shift")} for n, v in mix.items()}
    rows = [{"blend": n, "C": fold[n].mean(), **compare({"fold_c": fold[ref]}, {"fold_c": fold[n]}),
             "shift mean": np.mean(list(shift[n].values())) if shift[n] else np.nan,
             "rank corr with ref": np.mean([spearmanr(mix[n][k], mix[ref][k])[0] for k in S if k.startswith("cv")])} for n in blends]
    print(pd.DataFrame(rows).set_index("blend").round(4).to_string())
    if shift[ref]: print(pd.DataFrame(shift).T.round(3).to_string())

if __name__ == "__main__":
    F, t, e = data(); S = splits(F, t, e)
    with ProcessPoolExecutor(8) as ex: P = dict(ex.map(member, [(m, b) for b in SETS for m in ("rmst", "aft", "pairs", "cox")]))
    os.makedirs(ROOT + "/outputs", exist_ok=True)
    np.savez_compressed(ROOT + "/outputs/members.npz", **{f"{m}|{b}|{k}": v for (m, b), d in P.items() for k, v in d.items()})
    single = {f"{m} {b}": {(m, b): 1} for m, b in P if b != "core"}
    report(P, {REF: BLENDS[REF], **single}, REF, t, e, S); print(); report(P, BLENDS, REF, t, e, S)
