"""How much of the blend's score is luck of the random seed, and does averaging seeds remove it? The RMST model
(random trees) and the boosted trees (row and column sampling) depend on a seed; Cox and the pair ranker do not.
Registry columns, folds of exp4 (seeds 21 to 24). Prints aggregates only.

Fixed before looking: seeds are arbitrary, so nothing is picked here. Averaging five seeds is adopted if the blend
with averaged members is not below the mean single-seed blend; the point is steadier predictions, not a higher score."""
import os, sys, warnings
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")
from functools import lru_cache
import exp4
from exp4 import CORE, MODELS, NAMES, ROOT, ProcessPoolExecutor, c_index, normal_scores, np, pd
from scipy.stats import spearmanr

exp4.data = lru_cache(exp4.data); RUNS = range(5)

def one(job):
    m, seed, key = job; F, t, e = exp4.data(); a, b = exp4.splits(F, t, e)[key]
    return job, normal_scores(MODELS[m](blocks=CORE, seed=seed).fit(F[a], t[a], e[a]).risk(F[b]), np.zeros(b.sum()))

if __name__ == "__main__":
    F, t, e = exp4.data(); S = exp4.splits(F, t, e); keys = [k for k in S if k.startswith("cv")]; z = np.load(ROOT + "/outputs/members.npz")
    with ProcessPoolExecutor(int(os.environ.get("WORKERS", 4))) as ex: P = dict(ex.map(one, [(m, s, k) for m in ("rmst", "aft") for s in RUNS for k in keys], chunksize=2))
    fixed = {k: z[f"cox|core|{k}"] + z[f"pairs|core|{k}"] for k in keys}; C = lambda v: np.mean([c_index(t[S[k][1]], e[S[k][1]], v[k]) for k in keys])
    print("seed 0 reproduces the cache:", all(np.allclose(P[m, 0, k], z[f"{m}|core|{k}"]) for m in ("rmst", "aft") for k in keys))
    single = [C({k: fixed[k] + P["rmst", s, k] + P["aft", s, k] for k in keys}) for s in RUNS]
    avg = lambda m: {k: normal_scores(np.mean([P[m, s, k] for s in RUNS], axis=0), np.zeros(len(fixed[k]))) for k in keys}; R, A = avg("rmst"), avg("aft")
    both = C({k: fixed[k] + R[k] + A[k] for k in keys})
    for m, v in (("rmst", R), ("aft", A)):
        c = [C({k: P[m, s, k] for k in keys}) for s in RUNS]
        print(f"{m} alone: one seed {np.mean(c):.4f} (sd between seeds {np.std(c, ddof=1):.4f}) | five seeds averaged {C(v):.4f} | rank corr between two seeds {np.mean([spearmanr(P[m, 0, k], P[m, 1, k])[0] for k in keys]):.3f}")
    print(f"blend: one seed {np.mean(single):.4f} (sd between seeds {np.std(single, ddof=1):.4f}, range {min(single):.4f} to {max(single):.4f}) | five seeds averaged {both:.4f}")
    r = np.mean([spearmanr(fixed[k] + P["rmst", 0, k] + P["aft", 0, k], fixed[k] + P["rmst", 1, k] + P["aft", 1, k])[0] for k in keys])
    print(f"rank corr of the blend between two seeds {r:.4f} | per-fold sd between seeds {np.mean([np.std([c_index(t[S[k][1]], e[S[k][1]], fixed[k] + P['rmst', s, k] + P['aft', s, k]) for s in RUNS], ddof=1) for k in keys]):.4f}")
