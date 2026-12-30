"""Is the gain from swapping blend members real, or the result of picking the best of many? A nested test.

Outer folds: seeds 21 and 22 of exp4 (10 folds). Inside each outer training set every member and candidate is
cross-validated again (5 folds), a blend is picked there by a fixed search, and only then scored on the outer
test patients, who played no part in the picking. Prints aggregates only.

Pool: the four current members plus every candidate of exp14 that runs on Kaggle's offline image (so the numpy
"one column per step" Cox of exp16 instead of the library version, and no scikit-survival models).

Search, fixed before looking: start from the current four. A move adds a candidate, drops a member or swaps a
member for a candidate. Take the best move while it gains at least 0.001 in the inner test; at most 4 moves; at
least 3 members.

Decision, fixed before looking: change the blend only if the picked blends beat the current four on the outer
test patients by at least 0.003 and in at least 7 of 10 folds. If so, the new blend is the one the same search
picks on all patients."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from collections import Counter
from functools import lru_cache
import exp4, exp14, exp16
from exp4 import CORE, MODELS, NAMES, ROOT, ProcessPoolExecutor, c_index, make_folds, normal_scores, np, pd
from pfs99.validation import compare

exp4.data = lru_cache(exp4.data); OUTER = [f"cv/{s}/{k}" for s in (21, 22) for k in range(5)]
NEW = {"period hazard trees": exp14.Hazard, "horizon classifiers, trees": exp14.Horizon, "horizon classifiers, linear": exp14.HorizonLinear, "xgboost Cox trees": exp14.XgbCox,
       "AFT trees, logistic errors": exp14.Aft, "AFT trees, extreme-value errors": exp14.AftExtreme, "catboost Cox": exp14.CatCox, "catboost AFT": exp14.CatAft,
       "martingale target": exp14.Martingale, "steps numpy": exp16.StepCox}

def pool():
    return {**{n: (lambda n=n: MODELS[n](blocks=CORE)) for n in NAMES}, **{k: (lambda v=v: v(blocks=CORE)) for k, v in NEW.items()},
            **{f"bagged {n}": (lambda n=n: exp14.Bag(n)) for n in ("pairs", "rmst", "aft")}}

def inner_folds(key, t, e, idx): return make_folds(t[idx], e[idx], 5, 1000 + OUTER.index(key))

def one(job):
    name, key, j = job; F, t, e = exp4.data(); idx = np.flatnonzero(exp4.splits(F, t, e)[key][0]); fold = inner_folds(key, t, e, idx); tr, te = idx[fold != j], idx[fold == j]
    m = pool()[name]().fit(F.iloc[tr], t[tr], e[tr]); ns = lambda v: normal_scores(v, np.zeros(len(te)))
    return (key, j), ({k: ns(v) for k, v in m.curves(F.iloc[te]).items()} if hasattr(m, "curves") else {name: ns(m.risk(F.iloc[te]))})

def search(score, names, start=NAMES, gain=0.001, moves=4):
    cur = list(start); best = score(cur); path = []
    for _ in range(moves):
        rest = [c for c in names if c not in cur]
        options = [cur + [c] for c in rest] + [[c if m == d else m for m in cur] for d in cur for c in rest] + ([[m for m in cur if m != d] for d in cur] if len(cur) > 3 else [])
        s = [score(o) for o in options]; i = int(np.argmax(s))
        if s[i] < best + gain: break
        cur, best = options[i], s[i]; path.append(round(best, 4))
    return cur, best

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); Z = [np.load(ROOT + f"/outputs/{f}.npz") for f in ("members", "member_new", "member_new2")]
    def cached(name, key):
        for z, k in ((Z[0], f"{name}|core|{key}"), (Z[1], f"{name}|core|{key}"), (Z[2], f"{name}|core|{key}")):
            if k in z.files: return z[k]
        raise KeyError(name)
    inner = {}
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 10))) as ex:
        for (key, j), out in ex.map(one, [(n, k, j) for n in pool() for k in OUTER for j in range(5)], chunksize=2):
            for name, v in out.items(): inner[name, key, j] = v
    names = sorted({n for n, _, _ in inner}); rows, picks = [], []
    for key in OUTER:
        idx = np.flatnonzero(S[key][0]); fold = inner_folds(key, t, e, idx); te = [idx[fold == j] for j in range(5)]; b = S[key][1]
        score = lambda ms: np.mean([c_index(t[te[j]], e[te[j]], np.mean([inner[m, key, j] for m in ms], axis=0)) for j in range(5)])
        pick, s = search(score, names); out = lambda ms: c_index(t[b], e[b], np.mean([cached(m, key) for m in ms], axis=0)); picks.append(tuple(sorted(pick)))
        rows.append({"inner: current four": score(list(NAMES)), "inner: picked": s, "outer: current four": out(NAMES), "outer: picked": out(pick), "members": len(pick)})
    R = pd.DataFrame(rows); d = R["outer: picked"] - R["outer: current four"]
    print(R.mean().round(4).to_string()); print(f"\nnested gain {d.mean():+.4f} | se {d.std(ddof=1) * np.sqrt(1 / len(d) + 1 / 4):.4f} | folds won {(d > 0).sum()}/{len(d)} | folds lost {(d < 0).sum()} | unchanged {(d == 0).sum()}")
    print("how often each ranker was picked (of 10):", dict(Counter(m for p in picks for m in p).most_common()))
    print("blends picked:", dict(Counter(" + ".join(p) for p in picks).most_common(4)))
    keys = [k for k in S if k.startswith("cv")]; full = lambda ms: np.mean([c_index(t[S[k][1]], e[S[k][1]], np.mean([cached(m, k) for m in ms], axis=0)) for k in keys])
    pick, s = search(full, names); print(f"\nsame search on all patients (20 folds): {sorted(pick)} at {s:.4f}, current four {full(list(NAMES)):.4f}")
