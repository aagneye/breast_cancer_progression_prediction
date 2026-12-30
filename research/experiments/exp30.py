"""An offset for patients treated before for advanced disease (PTMEDSET = 3, documented as "other"). The trial is
believed to hold about 32% of them, our training data 2.4% (27 patients), so no model can learn their risk well.

Pseudo-trials: 346 patients drawn from the training patients, 32% of them from the 27. Each ranking comes from
the cached fold predictions, so no patient is ranked by a model that saw her outcome. The offset is added to
the normal score of the 27 (in SD of the score). Two worlds: outcomes as recorded ("registry truth"), and the
time after day 99 of the 27 divided by 1.3 or 1.8, as if earlier treatment mattered more in the trial.
Prints aggregates only; the 27 are never shown one by one."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import exp4
from exp4 import NAMES, ROOT, SEEDS, c_index, np, pd
from scipy.stats import norm, rankdata

F, t, e = exp4.data(); S = exp4.splits(F, t, e); z, zr = np.load(ROOT + "/outputs/members.npz"), np.load(ROOT + "/outputs/member_recipe.npz")
REC = ("recipe_cox", "recipe_boost", "recipe_trees", "recipe_clinical"); adv = (F["prior_med__advanced"] > 0).to_numpy()
def oof(get, names, s):
    v = np.empty(len(t))
    for k in range(5):
        key = f"cv/{s}/{k}"; v[S[key][1]] = np.mean([get(m, key) for m in names], axis=0)
    return v
ns = lambda v: norm.ppf((rankdata(v) - .5) / len(v))
V3 = [oof(lambda m, k: z[f"{m}|full|{k}"], NAMES, s) for s in SEEDS]; RE = [oof(lambda m, k: zr[f"{m}|{k}"], REC, s) for s in SEEDS]
R = {"version 3 trial blend": V3, "recipe blend": RE, "average of both": [(ns(a) + ns(b)) / 2 for a, b in zip(V3, RE)]}
OFFSETS = (0, .25, .5, .75, 1, 1.5, 2, 3); WORLDS = {"registry truth": 1.0, "time after day 99 divided by 1.3": 1.3, "divided by 1.8": 1.8}
rng = np.random.default_rng(0); ia, ib = np.flatnonzero(adv), np.flatnonzero(~adv); n, share, reps = 346, .32, 600
out = {(w, r, o): [] for w in WORLDS for r in R for o in OFFSETS}; pct = {r: [] for r in R}
for i in range(reps):
    j = np.concatenate([rng.choice(ia, int(n * share)), rng.choice(ib, n - int(n * share), replace=False)]); a = adv[j]
    for r, V in R.items():
        v = ns(V[i % 4][j]); pct[r].append(np.mean(rankdata(v)[a]) / n * 100)
        for w, k in WORLDS.items():
            tt = np.where(a, 99 + (t[j] - 99) / k, t[j]) + rng.uniform(0, 1e-6, n)       # jitter: resampled patients would tie
            for o in OFFSETS: out[w, r, o].append(c_index(tt, e[j], v + o * a))
print(f"patients treated before for advanced disease: {int(adv.sum())} with {int(e[adv].sum())} events; pseudo-trials: {reps} of {n} patients, {share:.0%} from them")
print("their average percentile of risk before any offset:", {r: round(float(np.mean(v)), 1) for r, v in pct.items()})
for w in WORLDS:
    rows = []
    for r in R:
        base = np.array(out[w, r, 0]); row = {"ranking": r, "C without offset": base.mean()}
        for o in OFFSETS[1:]: row[f"+{o} SD"] = (np.array(out[w, r, o]) - base).mean()
        rows.append(row)
    print(f"\n{w}: change in C-index of the pseudo-trial by offset"); print(pd.DataFrame(rows).set_index("ranking").round(4).to_string())
