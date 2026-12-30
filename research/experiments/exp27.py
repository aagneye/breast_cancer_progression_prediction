"""Could luck explain that the recipe blend beat version 3 on the public leaderboard while losing in our folds?
And is there any sign that training patients are not a fair stand-in for the hidden registry patients?
Uses cached fold predictions. Prints aggregates only.

Measured on the leaderboard (place method, exp10): version 9 minus version 8 = +0.0073 in the total score, which is
+0.0146 in the C-index of about 201 public registry patients. Version 8 minus version 3 = +0.0044 in the total,
which is +0.0088 in the C-index of about 121 public trial patients."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
import exp4
from exp4 import NAMES, ROOT, SEEDS, c_index, np, pd
from scipy.stats import spearmanr
from pfs99.pipeline import load_split

F, t, e = exp4.data(); S = exp4.splits(F, t, e); z, zr = np.load(ROOT + "/outputs/members.npz"), np.load(ROOT + "/outputs/member_recipe.npz")
REC = ("recipe_cox", "recipe_boost", "recipe_trees", "recipe_clinical")
def oof(get, names, s):
    v = np.empty(len(t))
    for k in range(5):
        key = f"cv/{s}/{k}"; v[S[key][1]] = np.mean([get(m, key) for m in names], axis=0)
    return v
A = {"registry": [oof(lambda m, k: z[f"{m}|core|{k}"], NAMES, s) for s in SEEDS], "trial": [oof(lambda m, k: z[f"{m}|full|{k}"], NAMES, s) for s in SEEDS]}
B = [oof(lambda m, k: zr[f"{m}|{k}"], REC, s) for s in SEEDS]

print("1. LUCK. Draw patients at random from the training patients, score both rankings on them, repeat 4,000 times.")
rng = np.random.default_rng(0)
for half, size, seen in (("registry", 201, .0146), ("trial", 121, .0088)):
    d = []
    for i in range(4000):
        j = rng.choice(len(t), size, replace=False); d.append(c_index(t[j], e[j], B[i % 4][j]) - c_index(t[j], e[j], A[half][i % 4][j]))
    d = np.array(d)
    print(f"   recipe minus version 3 {half} blend on {size} patients: mean {d.mean():+.4f}, SD {d.std():.4f}; seen on the leaderboard {seen:+.4f}"
          f" = {(seen - d.mean()) / d.std():+.1f} SD from what the training patients predict; draws at or above it: {(d >= seen).mean():.4f}")

print("\n2. ORDER. Does the position of a patient in the file, or the ID read as a number, relate to anything?")
base = load_split(ROOT + "/data/raw", "train")["base"]; pos = np.arange(len(base)); idn = base.USUBJID.apply(lambda s: int(s[:12], 16)).to_numpy()
print(f"   file sorted by ID: {bool((np.diff(idn) > 0).all())}")
for name, v in (("file position", pos), ("ID as a number", idn)):
    r = {"event": spearmanr(v, e)[0], "day": spearmanr(v, t)[0], "day (events only)": spearmanr(v[e == 1], t[e == 1])[0], "follow-up (censored only)": spearmanr(v[e == 0], t[e == 0])[0],
         "days since diagnosis": spearmanr(v, base.STAGEINITDAY, nan_policy="omit")[0], "C-index as a risk score": c_index(t, e, v)}
    print(f"   {name}: " + ", ".join(f"{k} {x:+.3f}" for k, x in r.items()) + "   (noise is about +/-0.03)")

print("\n3. TWINS. Training patients that share exact values that should be nearly unique.")
sp = load_split(ROOT + "/data/raw", "train"); first = lambda tb, c, how: getattr(sp[tb].groupby("USUBJID")[c], how)().reindex(base.USUBJID).to_numpy()
fp = pd.DataFrame({"dx": base.STAGEINITDAY.to_numpy(), "med_first": first("PriorMED", "PTMEDSTARTDAY", "min"), "med_last_end": first("PriorMED", "PTMEDENDDAY", "max"),
                   "sur": first("PriorSUR", "SURGERYDAY", "min"), "rad": first("PriorRAD", "RADIOSTARTDAY", "min"), "height": first("VS", "HEIGHT", "median"), "weight0": first("VS", "WEIGHT", "first")})
for cols in (["dx"], ["dx", "sur"], ["dx", "med_first"], ["med_first", "med_last_end"], ["sur", "rad"], ["dx", "height"], ["height", "weight0", "dx"]):
    g = fp.dropna(subset=cols); n = int(g.duplicated(cols, keep=False).sum())
    print(f"   same {' + '.join(cols):28s}: {n:4d} of {len(g)} patients share their values with another patient")
