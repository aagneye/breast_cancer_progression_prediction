"""Would a specialist help? For each weak spot found in exp12, the four rankers are trained only on that kind
of patient and scored inside it, against the general blend from the cache of exp4 and against the average of
both. "late" means still progression-free one year after day 99; its clock restarts there.

Fixed before looking: a specialist is worth building in only if general + specialist beats the general blend
inside its group by at least 0.015 and in at least 14 of 20 folds. Prints aggregates only."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from functools import lru_cache
import exp4
from exp4 import CORE, MODELS, NAMES, ROOT, SEEDS, ProcessPoolExecutor, c_index, normal_scores, np, pd
from pfs99.schema import LANDMARK

exp4.data = lru_cache(exp4.data); YEAR1 = LANDMARK + 365

def groups(F, t):
    f = lambda c: F[c].to_numpy()
    return {"late (no progression in year 1)": t > YEAR1, "de novo": f("disease__denovo") == 1, "age groups 1-2": f("demo__age") <= 2,
            "no history record": (f("prior_med__n") == 0) & (f("prior_rad__n") == 0) & (f("prior_sur__n") == 0), "ECOG 1+": f("ecog__last") >= 1,
            "recurrent": f("disease__denovo") == 0}

def one(job):
    g, name, key = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]; m = groups(F, t)[g]; a, b = a & m, b & m
    shift = 365 if g.startswith("late") else 0
    return job, MODELS[name](blocks=CORE).fit(F[a], t[a] - shift, e[a]).risk(F[b])

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); G = groups(F, t); z = np.load(ROOT + "/outputs/members.npz")
    keys = [k for k in S if k.startswith("cv")]
    with ProcessPoolExecutor(12) as ex: out = dict(ex.map(one, [(g, m, k) for g in G for m in NAMES for k in keys], chunksize=4))
    ns = lambda v: normal_scores(v, np.zeros(len(v))); rows = []
    for g, m in G.items():
        c = {"general": [], "specialist": [], "both": []}
        for k in keys:
            b = S[k][1]; i = m[b]; tt, ee = t[b & m], e[b & m]
            gen = ns(np.mean([z[f"{x}|core|{k}"] for x in NAMES], axis=0)[i]); spec = ns(np.mean([ns(out[g, x, k]) for x in NAMES], axis=0))
            for n, v in (("general", gen), ("specialist", spec), ("both", gen + spec)): c[n].append(c_index(tt, ee, v))
        c = {n: np.array(v) for n, v in c.items()}; d = c["both"] - c["general"]
        rows.append({"trained and scored inside": g, "patients": int(m.sum()), "events": int(e[m].sum()), **{n: v.mean() for n, v in c.items()},
                     "both minus general": d.mean(), "se": d.std(ddof=1) * np.sqrt(1 / len(d) + 1 / 4), "folds won": f"{(d > 0).sum()}/{len(d)}"})
    print(pd.DataFrame(rows).set_index("trained and scored inside").round(4).to_string())
