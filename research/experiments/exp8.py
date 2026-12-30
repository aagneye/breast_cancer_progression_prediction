"""Is a wide trial model worth a submission? Public notebooks lean on about 340 columns, which lose in
cross-validation but did better on the leaderboard. A possible reason: trials record more completely, so
detailed columns may carry more there. If so, the wide model should close the gap on registry patients with
complete records. Splits, models and scoring as in exp4; prints aggregates only.

Fixed before looking. Worth a submission only if both hold: on complete records the wide blend loses at most
0.005 to the current trial blend, and it ranks patients differently (rank correlation below 0.95)."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from functools import lru_cache
import exp4
from exp4 import CORE, NAMES, ROOT, SETS, ProcessPoolExecutor, c_index, np, pd, report

SETS["wide"] = CORE + ("sparse", "vitals", "ecg", "qol")      # everything except visit counts
exp4.data = lru_cache(exp4.data)                              # once per worker process

def one(job):
    name, key = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]
    r = exp4.MODELS[name](blocks=SETS["wide"]).fit(F[a], t[a], e[a]).risk(F[b])
    return job, exp4.normal_scores(r, np.zeros(b.sum()))

def by_records(P, blends, ref, F, t, e, S, draws=500):
    """C inside patient groups from pooled out-of-fold scores, averaged over seeds; SE by resampling patients."""
    n = F[[c for c in F if c.startswith("schedule__")]].fillna(0)
    any_all, twice = (n > 0).all(axis=1), (n.drop(columns="schedule__ECG_visits") > 1).all(axis=1) & (n["schedule__ECG_visits"] > 0)
    groups = {"all five tables recorded": any_all, "the same, with follow-up": twice, "at least one table empty": ~any_all}
    oof = {b: np.stack([np.concatenate([np.average([P[m][f"cv/{s}/{k}"] for m in w], axis=0, weights=list(w.values())) for k in range(5)])
                        [np.argsort(np.concatenate([np.flatnonzero(S[f"cv/{s}/{k}"][1]) for k in range(5)]))] for s in exp4.SEEDS]) for b, w in blends.items()}
    rng, rows = np.random.default_rng(0), []
    for g, m in groups.items():
        i = np.flatnonzero(m.to_numpy(bool)); c = lambda b, j: np.mean([c_index(t[j], e[j], v[j]) for v in oof[b]])
        boot = [rng.choice(i, len(i)) for _ in range(draws)]; base = np.array([c(ref, j) for j in boot])
        for b in blends:
            rows.append({"patients": g, "n": len(i), "events": int(e[i].sum()), "blend": b, "C": c(b, i), "delta": c(b, i) - c(ref, i),
                         "se": 0.0 if b == ref else (np.array([c(b, j) for j in boot]) - base).std()})
    print(pd.DataFrame(rows).set_index(["patients", "n", "events", "blend"]).round(4).to_string())

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); P = {}
    z = np.load(ROOT + "/outputs/members.npz")
    for key in z.files:
        m, b, k = key.split("|"); P.setdefault((m, b), {})[k] = z[key]
    with ProcessPoolExecutor(8) as ex:
        for (m, k), r in ex.map(one, [(m, k) for m in ("rmst", "aft", "cox", "pairs") for k in S]): P.setdefault((m, "wide"), {})[k] = r
    np.savez_compressed(ROOT + "/outputs/member_wide.npz", **{f"{m}|wide|{k}": v for m in NAMES for k, v in P[m, "wide"].items()})
    four = lambda *sets: {(m, b): 1 for m in NAMES for b in sets}
    ref = "trial blend now used"
    B = {ref: four("full"), "registry features": four("core"), "wide": four("wide"), "half wide": four("full", "wide")}
    report(P, B, ref, t, e, S); print(); by_records(P, B, ref, F, t, e, S)
