"""Three columns for de novo patients, from the literature review of 30 December: surgery of the primary tumour
before treatment start (with and without residual disease) and radiotherapy before start. In recurrent patients
the same records only say "had early-stage disease", so the columns are set for de novo patients alone.
Registry blend, 20 folds. Fixed before looking: keep only if the blend gains 0.005 overall.
Prints aggregates only."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import MODELS, NAMES, ROOT, ProcessPoolExecutor, c_index, normal_scores, np, pd
from pfs99.models import CORE

@lru_cache
def data():
    F, t, e = exp4.data(); d = (F["disease__denovo"] == 1).astype(float); sur = (F["prior_sur__n"] > 0).astype(float); res = (F["prior_sur__residual"] > 0).astype(float)
    F = F.assign(disease__denovo_surgery_clean=d * sur * (1 - res), disease__denovo_surgery_residual=d * sur * res, disease__denovo_radiotherapy=d * (F["prior_rad__n"] > 0))
    return F, t, e

def one(job):
    m, key = job; F, t, e = data(); a, b = exp4.splits(F, t, e)[key]
    return job, normal_scores(MODELS[m](blocks=CORE).fit(F[a], t[a], e[a]).risk(F[b]), np.zeros(b.sum()))

if __name__ == "__main__":
    F, t, e = data(); S = exp4.splits(F, t, e); cv = [k for k in S if k.startswith("cv")]; z = np.load(ROOT + "/outputs/members.npz"); dn = (F["disease__denovo"] == 1).to_numpy()
    print("de novo patients with: surgery and no residual disease", int(F.disease__denovo_surgery_clean.sum()), "| surgery and residual disease", int(F.disease__denovo_surgery_residual.sum()), "| radiotherapy", int(F.disease__denovo_radiotherapy.sum()))
    with ProcessPoolExecutor(5) as ex: P = dict(ex.map(one, [(m, k) for m in NAMES for k in cv], chunksize=2))
    def c(get, k, mask=None):
        b = S[k][1]; v = np.mean([get(m, k) for m in NAMES], axis=0); mm = np.ones(b.sum(), bool) if mask is None else mask[b]
        return c_index(t[b][mm], e[b][mm], v[mm])
    for label, mask in (("all patients", None), ("de novo patients only", dn)):
        old = np.array([c(lambda m, k: z[f"{m}|core|{k}"], k, mask) for k in cv]); new = np.array([c(lambda m, k: P[m, k], k, mask) for k in cv]); d = new - old
        print(f"{label}: registry blend {old.mean():.4f} -> with the three columns {new.mean():.4f}, change {d.mean():+.4f} (se {d.reshape(4, 5).mean(0).std(ddof=1) / 5 ** .5:.4f}), better in {(d > 0).sum()} of 20 folds")
