import numpy as np, sim
for rho, k in [(1.0, 1.0), (1.0, 0.55), (0.3, 0.55), (0.0, 0.8)]:
    rng = np.random.default_rng(1)
    b1 = np.zeros(sim.P); b1[:20] = rng.standard_normal(20); b1 *= 0.75 / np.linalg.norm(b1)
    X, t, e = sim.gen(200000, b1, k * b1, rng)
    o = np.argsort(t); nn = len(t) - 1 - np.arange(len(t)); ee = e[o]; tt = t[o]
    print(rho, k, "events %.3f" % e.mean(), "event in yr1 %.3f" % (e * (t <= 1)).mean(),
          "early-pair share %.3f" % ((nn * ee * (tt <= 1)).sum() / (nn * ee).sum()),
          "yr1-2 share %.3f" % ((nn * ee * (tt > 1) * (tt <= 2)).sum() / (nn * ee).sum()))
