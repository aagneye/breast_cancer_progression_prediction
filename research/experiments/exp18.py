"""The nested test of exp17 for the trial half: the trial model's columns, and the seven held-out patient groups
in place of outer folds. For each group the blend is picked by 5-fold cross-validation among the other patients
(same pool and same search as exp17), then scored on the group, which played no part in the picking.
Prints aggregates only.

Decision, fixed before looking: change the trial blend only if the picked blends beat the current four by at
least 0.003 on average over the seven groups and in at least 5 of 7. If so, the new trial blend is the one the
same search picks on all patients with the trial columns (20 folds)."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from collections import Counter
from functools import lru_cache
import exp4, exp14
from exp4 import MODELS, NAMES, ROOT, TRIAL_BLOCKS, ProcessPoolExecutor, c_index, make_folds, normal_scores, np, pd
from exp17 import NEW, search

exp4.data = lru_cache(exp4.data)

def pool():
    return {**{n: (lambda n=n: MODELS[n](blocks=TRIAL_BLOCKS)) for n in NAMES}, **{k: (lambda v=v: v(blocks=TRIAL_BLOCKS)) for k, v in NEW.items()},
            **{f"bagged {n}": (lambda n=n: exp14.Bag(n, TRIAL_BLOCKS)) for n in ("pairs", "rmst", "aft")}}

def keys(S): return [k for k in S if k.startswith("shift")], [k for k in S if k.startswith("cv")]
def inner_folds(key, t, e, idx, S): return make_folds(t[idx], e[idx], 5, 2000 + keys(S)[0].index(key))

def one(job):
    """j = -1 fits on the whole training side of the split and ranks its scoring side; j >= 0 is an inner fold of the training side."""
    name, key, j = job; F, t, e = exp4.data(); S = exp4.splits(F, t, e); a, b = S[key]; idx = np.flatnonzero(a)
    if j < 0: tr, te = idx, np.flatnonzero(b)
    else: fold = inner_folds(key, t, e, idx, S); tr, te = idx[fold != j], idx[fold == j]
    m = pool()[name]().fit(F.iloc[tr], t[tr], e[tr]); ns = lambda v: normal_scores(v, np.zeros(len(te)))
    return (key, j), ({k: ns(v) for k, v in m.curves(F.iloc[te]).items()} if hasattr(m, "curves") else {name: ns(m.risk(F.iloc[te]))})

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); sh, cv = keys(S); z = np.load(ROOT + "/outputs/members.npz"); P = {}
    jobs = [(n, k, j) for n in pool() for k in sh for j in range(-1, 5)] + [(n, k, -1) for n in pool() if n not in NAMES for k in cv]
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 10))) as ex:
        for (key, j), out in ex.map(one, jobs, chunksize=2):
            for name, v in out.items(): P[name, key, j] = v
    for n in NAMES:
        for k in cv: P[n, k, -1] = z[f"{n}|full|{k}"]
    names = sorted({n for n, _, _ in P}); rows, picks = [], []
    for key in sh:
        idx = np.flatnonzero(S[key][0]); fold = inner_folds(key, t, e, idx, S); te = [idx[fold == j] for j in range(5)]; b = S[key][1]
        score = lambda ms: np.mean([c_index(t[te[j]], e[te[j]], np.mean([P[m, key, j] for m in ms], axis=0)) for j in range(5)])
        pick, s = search(score, names); out = lambda ms: c_index(t[b], e[b], np.mean([P[m, key, -1] for m in ms], axis=0)); picks.append(tuple(sorted(pick)))
        rows.append({"held-out group": key[6:], "patients": int(b.sum()), "inner: current four": score(list(NAMES)), "inner: picked": s, "current four": out(NAMES), "picked": out(pick), "members": len(pick)})
    R = pd.DataFrame(rows).set_index("held-out group"); d = R["picked"] - R["current four"]; print(R.round(4).to_string())
    print(f"\nnested gain on held-out groups {d.mean():+.4f} | groups won {(d > 0).sum()}/7 | lost {(d < 0).sum()} | unchanged {(d == 0).sum()}")
    print("how often each ranker was picked (of 7):", dict(Counter(m for p in picks for m in p).most_common()))
    full = lambda ms: np.mean([c_index(t[S[k][1]], e[S[k][1]], np.mean([P[m, k, -1] for m in ms], axis=0)) for k in cv])
    pick, s = search(full, names); print(f"\nsame search on all patients, trial columns (20 folds): {sorted(pick)} at {s:.4f}, current four {full(list(NAMES)):.4f}")
    np.savez_compressed(ROOT + "/outputs/member_trial.npz", **{f"{n}|{k}|{j}": v for (n, k, j), v in P.items()})
