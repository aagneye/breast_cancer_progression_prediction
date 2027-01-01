"""Does NVIDIA Kumo Tabular add to our blend? Reads the members cached by exp4.py, the recipe members, and
outputs/member_kumo.npz from exp37.py (run on Kaggle's GPU). Fits a control here: extra trees that are asked the
same three questions on the same columns. Prints aggregates only.

The test and its bar were fixed before any Kumo result on our patients existed (plan of 1 January 2027):
- Base: the compact blend on registry columns (equal four), as in exp34.py.
- Candidate: the base with 25% or 50% Kumo, on the normal-score scale. The share with the higher fold score is the
  one tested (25% on a tie).
- Kumo is kept only if all four hold:
  1. the gain over the 20 folds is at least 0.003;
  2. the gain is at least 2 standard errors (spread over the folds, as in exp34.py);
  3. the mean over the held-out groups is not below the base's (0.001 allowed for rounding);
  4. the gain is at least 0.001 above the control's gain at the same share.
Printed as well, and not part of the bar: a standard error from resampling patients, which is the stricter one;
a split-half check (choose the share on one half of the patients, score it on the other); and the same comparison
on the trial columns and on the halves of versions 12 and 14.
Why the fold spread and not the stricter error: a voter that is as good as the blend and is added by mistake costs
about nothing, while leaving out a real gain of 0.005 costs that gain. The control guards against "any extra voter
helps"."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import exp4
from exp4 import NAMES, ROOT, SETS, c_index, np, pd
from scipy.stats import norm, rankdata
from sklearn.ensemble import ExtraTreesClassifier
from pfs99.features import block
from pfs99.prep import Prep

DAYS, RUNS, SHARES = (365, 730, 1095), 3, (.25, .5)     # the questions and runs of exp37.py
REC = ("recipe_cox", "recipe_boost", "recipe_trees", "recipe_clinical")
ns = lambda v: norm.ppf(rankdata(v) / (len(v) + 1))


def control(F, t, e, S):
    """Extra trees in Kumo's place: same questions, same columns, same number of runs."""
    out = {}
    for blocks in ("core", "full"):
        X = F[[c for c in F if block(c) in SETS[blocks]]]
        for k, (a, b) in S.items():
            p = Prep().fit(X[a]); A, B, answers = p.transform(X[a]), p.transform(X[b]), []
            for day in DAYS:
                known = (t[a] > day) | (e[a] == 1); yes = ((t[a] <= day) & (e[a] == 1))[known]
                answers += [ExtraTreesClassifier(500, min_samples_leaf=5, random_state=seed, n_jobs=6).fit(A[known], yes).predict_proba(B)[:, 1] for seed in range(RUNS)]
            out[f"control|{blocks}|{k}"] = ns(np.mean(answers, axis=0))
    return out


def fold_se(d):
    return d.reshape(4, 5).mean(0).std(ddof=1) / 5 ** .5


if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); cv = [k for k in S if k.startswith("cv")]
    path = ROOT + "/outputs/member_control.npz"
    if not os.path.exists(path): np.savez_compressed(path, **control(F, t, e, S))
    if sys.argv[1:] == ["control"]: sys.exit()   # the control needs no GPU result, so it can be fitted beforehand
    z, zr, zk = (np.load(f"{ROOT}/outputs/{n}.npz") for n in ("members", "member_recipe", "member_kumo"))
    voters = {"Kumo": lambda k, cols: zk[f"kumo|{cols}|{k}"], "control": lambda k, cols, zc=np.load(path): zc[f"control|{cols}|{k}"]}
    compact = lambda k, cols: ns(np.mean([z[f"{m}|{cols}|{k}"] for m in NAMES], axis=0))
    recipe = lambda k: ns(np.mean([zr[f"{m}|{k}"] for m in REC], axis=0))
    bases = {"compact blend, registry columns": (lambda k: compact(k, "core"), "core", False),
             "compact blend, trial columns": (lambda k: compact(k, "full"), "full", False),
             "registry half of version 14 (a quarter recipe)": (lambda k: ns(.75 * compact(k, "core") + .25 * recipe(k)), "core", True),
             "registry half of version 12 (recipe)": (recipe, "core", True),
             "trial half of versions 12 and 14 (half recipe)": (lambda k: ns(.5 * compact(k, "full") + .5 * recipe(k)), "full", True)}
    score = lambda k, v: c_index(t[S[k][1]], e[S[k][1]], v)
    rows, first = [], None
    for name, (base, cols, needs_recipe) in bases.items():
        held = [k for k in S if k.startswith("shift") and (not needs_recipe or f"recipe_cox|{k}" in zr.files)]
        c0, h0 = np.array([score(k, base(k)) for k in cv]), np.array([score(k, base(k)) for k in held])
        for voter, get in voters.items():
            alone = np.mean([score(k, get(k, cols)) for k in cv])
            for share in SHARES:
                mix = lambda k: (1 - share) * base(k) + share * get(k, cols)
                d = np.array([score(k, mix(k)) for k in cv]) - c0; h = np.array([score(k, mix(k)) for k in held])
                rows.append({"base": name, "voter": voter, "share": f"{share:.0%}", "base C": c0.mean(), "voter alone": alone, "gain": d.mean(), "se": fold_se(d),
                             "folds won": f"{(d > 0).sum()}/20", "held-out base": h0.mean(), "held-out gain": (h - h0).mean(), "groups won": f"{(h > h0).sum()}/{len(held)}"})
    R = pd.DataFrame(rows); print(R.set_index(["base", "voter", "share"]).round(4).to_string())

    # the bar, on the first base only
    P = R[R.base == next(iter(bases))]; K = P[P.voter == "Kumo"].reset_index(drop=True); C = P[P.voter == "control"].reset_index(drop=True)
    i = 1 if K.gain[1] > K.gain[0] + 1e-9 else 0; k, c = K.loc[i], C.loc[i]
    checks = {"gain at least 0.003": k.gain >= .003, "gain at least 2 standard errors": k.gain >= 2 * k.se,
              "held-out groups not below the base": k["held-out gain"] >= -.001, "at least 0.001 above the control": k.gain - c.gain >= .001}
    print(f"\nTested share: {k.share}. Gain {k.gain:+.4f}, standard error {k.se:.4f}, held-out groups {k['held-out gain']:+.4f}, control {c.gain:+.4f}")
    for what, ok in checks.items(): print("  ", "yes" if ok else "NO ", what)
    print("RESULT:", "Kumo is kept" if all(checks.values()) else "Kumo is not kept")

    # not part of the bar: the stricter error, from drawing the patients again
    base, share, rng = bases[next(iter(bases))][0], SHARES[i], np.random.default_rng(0)
    parts = [(S[f][1].nonzero()[0], base(f), (1 - share) * base(f) + share * voters["Kumo"](f, "core")) for f in cv]; draws = []
    for _ in range(300):
        n = np.bincount(rng.integers(0, len(t), len(t)), minlength=len(t)); d = []
        for rows_, a, b in parts:
            pick = np.repeat(np.arange(len(rows_)), n[rows_]); d.append(c_index(t[rows_][pick], e[rows_][pick], b[pick]) - c_index(t[rows_][pick], e[rows_][pick], a[pick]))
        draws.append(np.mean(d))
    print(f"Standard error from drawing the patients again (300 draws): {np.std(draws):.4f}; gain above zero in {np.mean(np.array(draws) > 0):.0%} of draws")

    # not part of the bar: choose the share on one half of the patients, score it on the other half
    folds = [(S[f][1].nonzero()[0], base(f), voters["Kumo"](f, "core")) for f in cv]; chosen, other = [], []
    for _ in range(16):
        half = rng.permutation(len(t)) < len(t) // 2; gain = {}
        for label, side in (("a", half), ("b", ~half)):
            for s in SHARES:
                d = [c_index(t[r][side[r]], e[r][side[r]], ((1 - s) * a + s * v)[side[r]]) - c_index(t[r][side[r]], e[r][side[r]], a[side[r]]) for r, a, v in folds]
                gain[label, s] = np.mean(d)
        for x, y in (("a", "b"), ("b", "a")):
            s = max(SHARES, key=lambda s: gain[x, s]); chosen.append(gain[x, s]); other.append(gain[y, s])
    print(f"Split halves (32 choices): gain where the share was chosen {np.mean(chosen):+.4f}, in the other half {np.mean(other):+.4f}")
