"""If the trial follows patients for a shorter time than the registry, should the trial model learn only from
early events? Each fold's training outcomes are cut at a horizon (later events count as censored there), and the
model is scored on the held-out patients with the same cut. Compared with the cached model that learned from all
follow-up, scored with the same cut. Trial columns, the four rankers of version 3. Prints aggregates only."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import MODELS, NAMES, ROOT, ProcessPoolExecutor, c_index, normal_scores, np, pd
from pfs99.models import TRIAL_BLOCKS

exp4.data = lru_cache(exp4.data)
HORIZONS = {280: "6 months after day 99", 465: "1 year", 830: "2 years"}

def one(job):
    m, key, tau = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]
    tt, ee = np.minimum(t, tau), e * (t <= tau)
    return job, normal_scores(MODELS[m](blocks=TRIAL_BLOCKS).fit(F[a], tt[a], ee[a]).risk(F[b]), np.zeros(b.sum()))

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); cv = [k for k in S if k.startswith("cv")]; z = np.load(ROOT + "/outputs/members.npz")
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 5))) as ex: P = dict(ex.map(one, [(m, k, tau) for tau in HORIZONS for m in NAMES for k in cv], chunksize=2))
    def c(v, k, tau):
        b = S[k][1]; return c_index(np.minimum(t[b], tau), e[b] * (t[b] <= tau), v)
    rows = []
    for tau, label in HORIZONS.items():
        for name, names in (("blend of four", NAMES), *((f"   {m} alone", (m,)) for m in NAMES)):
            full = np.array([c(np.mean([z[f"{m}|full|{k}"] for m in names], axis=0), k, tau) for k in cv])
            cut = np.array([c(np.mean([P[m, k, tau] for m in names], axis=0), k, tau) for k in cv])
            both = np.array([c(np.mean([z[f"{m}|full|{k}"] for m in names] + [P[m, k, tau] for m in names], axis=0), k, tau) for k in cv])
            d = cut - full
            rows.append({"scored up to": label, "ranking": name, "events used": int(((t <= tau) & (e == 1)).sum()), "learned from all follow-up": full.mean(), "learned up to the horizon": cut.mean(),
                         "gain": d.mean(), "se": d.reshape(4, 5).mean(0).std(ddof=1) / 5 ** .5, "folds won": f"{(d > 0).sum()}/20", "average of both": both.mean()})
    print(pd.DataFrame(rows).set_index(["scored up to", "ranking"]).round(4).to_string())
