import numpy as np, sim
from snippets import cox_fit, late_signal_check
def world(seed, rho, k):
    rng = np.random.default_rng(seed); b1 = np.zeros(60); b1[:20] = rng.standard_normal(20); b1 *= 0.75 / np.linalg.norm(b1)
    v = np.zeros(60); v[10:40] = rng.standard_normal(30); v -= (v @ b1) / (b1 @ b1) * b1; v *= np.linalg.norm(b1) / np.linalg.norm(v)
    b2 = k * (rho * b1 + np.sqrt(1 - rho ** 2) * v); X, t, e = sim.gen(1146, b1, b2, rng)
    folds = rng.permutation(1146) % 5; oof = np.zeros(1146)
    for f in range(5):
        tr = folds != f; oof[~tr] = X[~tr] @ cox_fit(X[tr], t[tr], e[tr], 100.0, time_wt="1")
    return X, t, e, oof
for rho, k in [(1.0, 0.55), (0.7, 0.55), (0.3, 0.55), (0.0, 0.8)]:
    res = []
    for seed in range(6):
        X, t, e, oof = world(seed, rho, k)
        res.append([late_signal_check(X, t, e, oof, 1.0, lam, sim.harrell, seeds=range(3)) for lam in (300.0, 1000.0, 3000.0)])
    R = np.array(res)            # seeds x lam x (a, b)
    d = R[:, :, 1] - R[:, :, 0]
    print(f"rho={rho} k={k}: C(blend alone, late pairs)={R[:, 0, 0].mean():.4f}; gain from late correction at lam 300/1000/3000 = "
          + ", ".join(f"{d[:, j].mean():+.4f} (SE {d[:, j].std(ddof=1)/np.sqrt(len(d)):.4f})" for j in range(3)), flush=True)
