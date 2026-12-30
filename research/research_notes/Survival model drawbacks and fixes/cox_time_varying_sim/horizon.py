"""Oracle check: with TRUE coefficients, how does the horizon of -RMST / cumulative hazard change Harrell's C?"""
import numpy as np, sim
def rep(seed, rho, k):
    rng = np.random.default_rng(seed); b1 = np.zeros(60); b1[:20] = rng.standard_normal(20); b1 *= 0.75 / np.linalg.norm(b1)
    v = np.zeros(60); v[10:40] = rng.standard_normal(30); v -= (v @ b1) / (b1 @ b1) * b1; v *= np.linalg.norm(b1) / np.linalg.norm(v)
    b2 = k * (rho * b1 + np.sqrt(1 - rho ** 2) * v); Xtr, ttr, etr = sim.gen(1146, b1, b2, rng); Xte, tte, ete = sim.gen(2400, b1, b2, rng)
    out = {}
    for hor in (1.0, 1.5, 2.0, 3.0, 4.0, 5.5):
        S = sim.summaries(Xtr, ttr, etr, b1, b2, Xte, hor=hor)
        out[f"neg_rmst_{hor}"] = sim.harrell(tte, ete, S["neg_rmst_hor3"]); out[f"cumhaz_{hor}"] = sim.harrell(tte, ete, S["cumhaz_hor3"])
    out["harrell_wt_beta"] = sim.harrell(tte, ete, S["beta_avg_harrell_wt"]); out["expected_mortality"] = sim.harrell(tte, ete, S["expected_mortality"])
    return out
for rho, k in [(1.0, 0.55), (0.7, 0.55), (0.3, 0.55), (0.0, 0.8)]:
    R = [rep(2000 + s, rho, k) for s in range(16)]; keys = list(R[0]); M = np.array([[r[q] for q in keys] for r in R])
    print(f"rho={rho} k={k}: " + "  ".join(f"{q}={M[:, j].mean():.4f}" for j, q in enumerate(keys)), flush=True)
