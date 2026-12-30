# Per-replicate public (n=121) C-indices for A (incumbent), B (candidate) and the 50/50 blend,
# saved so that accept rules can be compared afterwards. Same model and assumptions as paired_c.py.
import numpy as np, sys, time, importlib.util
spec = importlib.util.spec_from_file_location("pc", "paired_c_lib.py"); pc = importlib.util.module_from_spec(spec); spec.loader.exec_module(pc)
t0 = time.time()
gA = 0.75; beta = 1.524
gains = {0.0: 0.75, 0.01: 0.6708233295967652, 0.02: 0.5916027207440402, 0.03: 0.5118775030742602}
out = {}
for n in (121,):
    for rho in (0.80, 0.90, 0.95):
        for d, gB in gains.items():
            re = pc.re_for(rho, gA, gB)
            cA, cB, cM, ev = pc.run(5000 + int(rho * 100) + int(d * 1000), 20000, n, beta, gA, gB, re, 600)
            out[f"{rho}_{d}"] = np.stack([cA, cB, cM])
            print(rho, d, round(cA.mean(), 4), round(cB.mean(), 4), round(cM.mean(), 4), round(time.time() - t0), flush=True)
np.savez_compressed("lbfr_policy_arrays.npz", **out)
print("done")
