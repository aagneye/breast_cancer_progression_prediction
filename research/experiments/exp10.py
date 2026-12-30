"""Reads our leaderboard place instead of the printed score. Kaggle ranks by the unrounded score, so the place
inside a tie shows changes that two decimals hide.
1. Estimates our unrounded score from each saved leaderboard in outputs/leaderboards/. To add one:
   kaggle competitions leaderboard novartis-breastcancer -d -p outputs/leaderboards, then unzip it there.
2. Shows how far two trial models can land apart by luck alone, by resampling registry patients.
Usage: exp10.py <kaggle user>"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import glob
from exp4 import BLENDS, REF, ROOT, SEEDS, c_index, data, np, pd, splits
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq

user = sys.argv[1]; D = {f.split("publicleaderboard-")[-1][:16]: pd.read_csv(f) for f in glob.glob(ROOT + "/outputs/leaderboards/*.csv")}
ours = lambda d: d[d.TeamMemberUserNames.fillna("").apply(lambda u: user in [x.strip() for x in u.split(",")])].iloc[0]
for k in sorted(D):
    s, me = D[k].Score.astype(float), ours(D[k]); edges = np.round(np.arange(.605, .755, .01), 3)
    F = PchipInterpolator(edges, [(s >= x).sum() for x in edges])                       # teams at or above each rounding edge
    est = brentq(lambda x: F(x) - (me.Rank - .5), me.Score - .005, me.Score + .005)
    print(f"{k} | place {me.Rank} of {len(s)} | printed {me.Score} | estimated before rounding {est:.4f} | {me.SubmissionCount} submissions")
for a, b in zip(sorted(D), sorted(D)[1:]):                                              # teams without a new submission keep their score
    x, ma, mb = D[a].merge(D[b], on="TeamId", suffixes=("_a", "_b")), ours(D[a]), ours(D[b]); x = x[(x.SubmissionCount_a == x.SubmissionCount_b) & (x.TeamId != ma.TeamId)]
    print(f"{a} -> {b}: we passed {((x.Rank_a < ma.Rank) & (x.Rank_b > mb.Rank)).sum()} of {len(x)} teams without a new submission, {((x.Rank_a > ma.Rank) & (x.Rank_b < mb.Rank)).sum()} passed us")

F, t, e = data(); S = splits(F, t, e); P = {}; z = np.load(ROOT + "/outputs/members.npz")
for key in z.files:
    m, b, k = key.split("|"); P.setdefault((m, b), {})[k] = z[key]
def oof(w, s):
    v = np.empty(len(t))
    for k in range(5): v[S[f"cv/{s}/{k}"][1]] = np.average([P[m][f"cv/{s}/{k}"] for m in w], axis=0, weights=list(w.values()))
    return v
mix = {"version 2": BLENDS[REF], "rmst + trees": {("rmst", "full"): 1, ("aft", "full"): 1}, "trees alone": {("aft", "full"): 1}}
V3 = [oof(BLENDS["equal four"], s) for s in SEEDS]
for n, w in mix.items():
    A = [oof(w, s) for s in SEEDS]
    for size, name in ((121, "public"), (225, "private")):
        rng = np.random.default_rng(0); d = []
        for i in range(800):
            j = rng.choice(len(t), size, replace=False); d.append(c_index(t[j], e[j], A[i % 4][j]) - c_index(t[j], e[j], V3[i % 4][j]))
        print(f"{n} against version 3 on {size} {name} trial patients: luck moves the total score by {np.std(d) / 2:.4f} (one SD)")
