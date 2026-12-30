import json, sys, numpy as np
from collections import defaultdict
which = sys.argv[1]; base = "ph_cox_lp" if which == "nph" else "a_core_only"
rows = defaultdict(list)
for line in open(f"rows_{which}.jsonl"):
    r = json.loads(line); rows[tuple(r["scen"])].append(r)
for sc, R in rows.items():
    keys = [k for k in R[0] if k not in ("scen", "seed")]; M = np.array([[r[k] for k in keys] for r in R]); b = M[:, keys.index(base)]
    print(f"\n=== scenario {sc}, reps={len(R)} ===")
    for j, k in enumerate(keys):
        if k.endswith("lambda") or k.startswith("c_kappa"):
            u, c = np.unique(M[:, j], return_counts=True); print(f"{k:30s} picks {dict(zip(u.astype(int).tolist(), c.tolist()))}")
        elif any(x in k for x in ("share", "frac", "pairs")): print(f"{k:30s} {M[:, j].mean():.4f}")
        else:
            d = M[:, j] - b; print(f"{k:30s} {M[:, j].mean():.4f}  diff {d.mean():+.4f} (SE {d.std(ddof=1)/np.sqrt(len(R)):.4f})  wins {int((d>0).sum())}/{len(R)}")
