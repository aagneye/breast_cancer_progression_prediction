"""Do outside models help the equal blend of four, for either half? Same splits as exp4. Fixed before
looking: an equal fifth share, and a 35% share as used publicly. Keep a voter only if the blend gains at
least 0.007 in the folds and, for the trial half, also gains on the held-out groups."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from exp4 import NAMES, ROOT, data, np, report, splits
F, t, e = data(); S = splits(F, t, e); P = {}
for f in ("members", "member_spfn", "member_mitra"):
    f = f"{ROOT}/outputs/{f}.npz"
    if os.path.exists(f):
        z = np.load(f)
        for key in z.files:
            m, b, k = key.split("|"); P.setdefault((m, b), {})[k] = z[key]
for half, b in (("TRIAL HALF", "full"), ("REGISTRY HALF", "core")):
    four = {(m, b): 1.0 for m in NAMES}; blends = {"equal four": four}
    voters = [m for m, s in P if s == b and m not in NAMES]
    for v in voters:
        blends |= {v + " alone": {(v, b): 1.0}, f"four + {v} (1/5)": {**four, (v, b): 1.0},
                   f"four + {v} (35%)": {**{m: .65 / 4 for m in four}, (v, b): .35}}
    if len(voters) > 1: blends["four + all outside models"] = {**four, **{(v, b): 1.0 for v in voters}}
    use = {k: s for k, s in S.items() if all(k in P[m] for w in blends.values() for m in w)}
    print("\n" + half, "|", sum(k.startswith("cv") for k in use), "folds"); report(P, blends, "equal four", t, e, use)
