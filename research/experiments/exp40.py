"""Is there a single column that still says something once our blend has spoken? Earlier tests added whole groups
of columns and lost; a group can hide one good column among many useless ones. Here every column is screened on
its own, in all groups, used or not.

Method. The compact blend's out-of-fold score (four seeds averaged) goes into a Cox model. Its martingale
residual is "progressed sooner or later than the blend expected". For every column, the rank correlation of that
residual with the column is taken among the patients who have a value; for every column with gaps, also with
"value missing". The chance level for the largest of all these correlations comes from shuffling the residuals
between patients 500 times, so looking at hundreds of columns is paid for. Masked codes stay numbered codes.
Prints aggregates only (column names, counts, correlations)."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import exp4
from exp4 import NAMES, ROOT, SEEDS, np, pd
from lifelines import CoxPHFitter
from scipy.stats import norm, rankdata
from pfs99.features import block

MIN_ROWS, MIN_OTHER, SHUFFLES = 100, 15, 500
ns = lambda v: norm.ppf(rankdata(v) / (len(v) + 1))


def ranks(v):
    r = rankdata(v); return (r - r.mean()) / r.std()


if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); z = np.load(ROOT + "/outputs/members.npz")
    base = np.zeros(len(t))
    for s in SEEDS:
        for k in range(5): base[S[f"cv/{s}/{k}"][1]] += ns(np.mean([z[f"{m}|core|{k_}"] for m in NAMES for k_ in [f"cv/{s}/{k}"]], axis=0)) / len(SEEDS)
    frame = pd.DataFrame({"t": t, "e": e, "base": base}); cox = CoxPHFitter().fit(frame, "t", "e")
    resid = cox.compute_residuals(frame, "martingale")["martingale"].reindex(frame.index).to_numpy()
    print(f"hazard ratio per unit of the blend's score: {float(np.exp(cox.params_['base'])):.2f}; patients {len(t)}, columns {F.shape[1]}")
    tests = {}
    for c in F:
        x = F[c].to_numpy(float); have = np.isfinite(x)
        values, counts = np.unique(x[have], return_counts=True)
        if have.sum() >= MIN_ROWS and len(values) > 1 and have.sum() - counts.max() >= MIN_OTHER: tests[c, "value"] = (have, ranks(x[have]))
        if MIN_OTHER <= (~have).sum() <= len(x) - MIN_OTHER: tests[c, "missing"] = (np.ones(len(x), bool), ranks((~have).astype(float)))
    stat = lambda r: {k: float(np.mean(ranks(r[m]) * v) * np.sqrt(m.sum())) for k, (m, v) in tests.items()}   # about N(0, 1) by chance
    seen = stat(resid); rng = np.random.default_rng(0)
    null = np.array([max(abs(v) for v in stat(rng.permutation(resid)).values()) for _ in range(SHUFFLES)])
    line = float(np.quantile(null, .95))
    rows = [{"column": c, "what": w, "group": block(c), "patients": int(tests[c, w][0].sum()), "z": v, "used in compact blend": block(c) in exp4.CORE} for (c, w), v in seen.items()]
    R = pd.DataFrame(rows).sort_values("z", key=abs, ascending=False)
    print(f"{len(R)} tests. By chance the largest |z| stays under {line:.2f} in 95% of shuffles (median {np.median(null):.2f}). Seen: largest |z| = {R.z.abs().max():.2f}; "
          f"{int((R.z.abs() > line).sum())} tests over the line; share of shuffles with a larger maximum: {(null >= R.z.abs().max()).mean():.1%}")
    print("tests with |z| above 2:", int((R.z.abs() > 2).sum()), "seen;", round(len(R) * 0.0455, 1), "expected by chance")
    print(R.head(25).round(2).to_string(index=False))
    g = R.assign(a=R.z.abs() > 2).groupby("group").agg(tests=("z", "size"), over_2=("a", "sum"), largest=("z", lambda v: v.abs().max())).round(2)
    print("\nby group:\n" + g.to_string())
