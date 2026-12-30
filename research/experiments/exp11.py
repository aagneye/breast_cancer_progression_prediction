"""For explaining the project: what is in the files, what single clues look like, and which groups of clues the
routine-care model relies on (loss in C-index when a group is shuffled between held-out patients).
Prints aggregates only; a curve stops when fewer than 10 patients are left in a group."""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import exp4
from exp4 import CORE, NAMES, ROOT, ProcessPoolExecutor, c_index, np, pd
from pfs99.features import block, build_features
from pfs99.pipeline import Blend, load_split

GROUPS = {"earlier treatments": ("prior_med", "prior_rad", "prior_sur"), "the cancer itself": ("disease",), "masked columns": ("codes",),
          "hormone medicine given with it": ("partner",), "how active the patient is": ("ecog",), "age group and menopause": ("demo",),
          "side effects and dose changes": ("burden", "action")}

def one(k):
    F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[k]; m = Blend().fit(F[a], t[a], e[a]); G = F[b]; base = c_index(t[b], e[b], m.risk(G)); out = {}
    for name, bl in GROUPS.items():
        cols = [c for c in F if block(c) in bl]; d = []
        for r in range(5):
            H = G.copy(); H[cols] = G[cols].to_numpy()[np.random.default_rng(r).permutation(len(G))]; d.append(base - c_index(t[b], e[b], m.risk(H)))
        out[name] = np.mean(d)
    return out

if __name__ == "__main__":
    sp = load_split(ROOT + "/data/raw", "train"); base = sp["base"]; F = build_features(sp); t, e = base.PROGRESSDAY.to_numpy(), base.PROGRESS.to_numpy()
    print("main table:", base.shape, "| got worse:", int(e.sum()), "| not known to have got worse:", int((e == 0).sum()))
    for n, d in sp.items():
        if n != "base": print(f"  {n}: {len(d)} rows, {d.shape[1] - 1} columns, {d.USUBJID.nunique()} patients, {len(d) / d.USUBJID.nunique():.1f} rows each")
    from lifelines import CoxPHFitter, KaplanMeierFitter
    sbp = F["vitals__sbp"]
    clues = {"Treated before for advanced cancer": F["contrast__prior_advanced"], "Cancer came back within a year": F["contrast__early_relapse"],
             "Less active (ECOG 1 or more)": F["contrast__ecog_1_plus"].where(F["ecog__last"].notna()), "Aggressive tumour (grade 3)": F["contrast__grade3"].where(F["disease__grade"].notna()),
             "Higher blood pressure": (sbp > sbp.median()).astype(float).where(sbp.notna())}
    grid, curves = np.arange(3, 37, 3), {}
    for n, x in clues.items():
        ok = x.notna().to_numpy(); d = pd.DataFrame({"x": x[ok].to_numpy(), "t": t[ok], "e": e[ok]}); h = CoxPHFitter().fit(d, "t", "e").summary.loc["x"]; curves[n] = {"n": [int((d.x == v).sum()) for v in (1, 0)]}
        for v, lab in ((1, "yes"), (0, "no")):
            g = d[d.x == v]; s = KaplanMeierFitter().fit(g.t, g.e).survival_function_at_times(grid * 30.4375).to_numpy(); left = np.array([(g.t >= m * 30.4375).sum() for m in grid])
            curves[n][lab] = [round(100 * float(a)) if k >= 10 else None for a, k in zip(s, left)]
        print(f"{n}: {curves[n]['n']} patients with/without | gets worse {h['exp(coef)']:.2f} times as fast ({h['exp(coef) lower 95%']:.2f} to {h['exp(coef) upper 95%']:.2f})\n   yes {curves[n]['yes']}\n   no  {curves[n]['no']}")
    four = pd.DataFrame({k: v.fillna(0).to_numpy() for k, v in list(clues.items())[:4]}).assign(t=t, e=e); print("\nfour clues together:\n", CoxPHFitter().fit(four, "t", "e").summary[["exp(coef)", "exp(coef) lower 95%", "exp(coef) upper 95%"]].round(2).to_string())
    keys = [f"cv/{s}/{k}" for s in (21, 22) for k in range(5)]
    with ProcessPoolExecutor(8) as ex: R = pd.DataFrame(list(ex.map(one, keys)))
    print("\nloss in C-index when shuffled:\n", R.mean().sort_values(ascending=False).round(4).to_string()); json.dump(curves, open(ROOT + "/outputs/lesson_curves.json", "w"))
